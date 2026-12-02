"""The GPU environment's helper process (ENV-1): the refinement with an ML potential, run with that environment's
PyTorch (``quantabench.gpu_env``).

``pipeline.run_molecule`` hands a molecule's refinement here when its device is "gpuenv:cuda:N": the helper gets the
molecule's state as it is at that step (the ``MoleculeResult`` so far, the ``ConformerSet`` with the force-field
conformers, the ``BuildConfig``), runs the same code the run would run in-process (``refine_here``: batched on the
GPU, ``batch_opt.refine_batched``, or one conformer at a time, ``pipeline._refine``), and sends back the refined
conformers, their positions, the notes and the device it used. Its log lines come back as it goes. One helper per
process (per lane) and device, started at the first such molecule and kept for the ones that follow; it ends with
the run (``close_all``), after ``IDLE_S`` without a request, or with this process (a kill-on-close job on Windows,
the end of its stdin elsewhere).

Protocol: frames of an 8-byte little-endian length and a pickle, on the helper's stdin and stdout (anything a library
prints goes to its stderr, which goes to ``gpu_worker.log`` in the app's log folder). The first frame from the helper
is its hello: {"ok", "python", "rdkit", "torch", "quantabench", "device", "gpu", "pid"} or {"ok": False, "error"}.
Requests: {"op": "ping"}, {"op": "refine", "result", "cs", "cfg"}, and (PR 2b) {"op": "energies", "method",
"numbers", "charge", "multiplicity", "positions", "cfg"} (the rank step's AIMNet2 single points, ``energies_here``)
and {"op": "frequencies", "atoms", "method", "charge", "multiplicity", "options", "cfg"} (``vibrations.analyze``,
``frequencies_here``); replies {"log": line} (any number), then {"ok": True, ...} or {"ok": False, "error",
"traceback"}. Pickles cross between this checkout's two environments
only: the helper runs this same code (its PYTHONPATH starts with this process's ``quantabench`` folder) and refuses
to start when its Python, RDKit or QuantaBench version differs from the caller's.

``python -m quantabench.chem.gpu_worker THREADS PRIORITY DEVICE`` starts one (DEVICE "cuda:0", "mps", or "cpu" for
tests). No torch import on the caller's side.
"""

from __future__ import annotations

import atexit
import contextlib
import os
import pickle
import queue
import struct
import subprocess
import sys
import threading
import time
import traceback

import numpy as np

HEADER = struct.Struct("<Q")
IDLE_S = 900.0                 # the helper ends after this long without a request (a GPU context left open costs
                               # memory an MD run may want)
START_TIMEOUT_S = 240.0        # PyTorch, ROCm and the first CUDA context on Windows take tens of seconds
POLL_S = 0.25


class HelperUnavailable(RuntimeError):
    """The helper could not be started or refused (no GPU there, a version that differs): run the step here."""


class HelperCrashed(RuntimeError):
    """The helper ended in the middle of a step."""


# ------------------------------------------------------------------------------------------- frames
def write_frame(stream, obj) -> None:
    data = pickle.dumps(obj, protocol=pickle.HIGHEST_PROTOCOL)
    stream.write(HEADER.pack(len(data)))
    stream.write(data)
    stream.flush()


def read_frame(stream):
    """The next object, or None at the end of the stream."""
    head = _read_exact(stream, HEADER.size)
    if head is None:
        return None
    (n,) = HEADER.unpack(head)
    body = _read_exact(stream, n)
    if body is None:
        return None
    return pickle.loads(body)  # noqa: S301 - frames from our own helper / caller only


def _read_exact(stream, n: int) -> bytes | None:
    buf = bytearray()
    while len(buf) < n:
        chunk = stream.read(n - len(buf))
        if not chunk:
            return None
        buf += chunk
    return bytes(buf)


def versions() -> dict:
    """What both sides must share for pickles to cross: Python (major.minor), RDKit, QuantaBench."""
    from rdkit import rdBase

    from .. import __version__

    return {"python": f"{sys.version_info[0]}.{sys.version_info[1]}", "rdkit": rdBase.rdkitVersion,
            "quantabench": __version__}


# ------------------------------------------------------------------------------------------- the helper's side
def refine_here(result, cs, cfg, device: str, log) -> list:
    """The refinement of one molecule on ``device``, as ``pipeline.run_molecule`` runs it in-process: the device
    the engine and dxtb's rule allow, batched on a GPU (``pipeline.use_batched``), else conformer by conformer.
    Writes the refined coordinates into ``cs.mol`` and notes into ``result.notes``, like the in-process step."""
    from . import batch_opt, engines, pipeline, torch_compat

    if device != "cpu":
        torch_compat.apply_settings(cfg)
    result.device = device if engines.ENGINES[result.method].gpu_capable else "cpu"
    if result.method in pipeline.DXTB_METHODS and result.device != "cpu":
        run_on, why = torch_compat.dxtb_device(result.device)
        if why:
            result.device = run_on
            if why not in result.notes:
                result.notes.append(why)
                log(f"  {why}")
    batched = pipeline.use_batched(cfg, result.method, result.device)
    if batched:
        log(f"  batched refinement of {len(cs.refine_ids(cfg.refine_top))} conformers on {result.device}")
    refine = batch_opt.refine_batched if batched else pipeline._refine
    return refine(result, cs, cfg, result.device, lambda: False, log)


def energies_here(req: dict, device: str, log) -> dict:
    """Single points of one molecule at several geometries on ``device`` (PR 2b: the rank step's AIMNet2 energies,
    ``rank.compute``): {"energies": [eV or None], "errors": {index: text}, "device", "version"}. One calculator for
    all the geometries, as ``rank.compute`` uses in-process."""
    from ase import Atoms

    from . import engines, torch_compat

    method = str(req.get("method") or "aimnet2")
    if device != "cpu" and req.get("cfg") is not None:
        torch_compat.apply_settings(req["cfg"])
    dev = device if engines.ENGINES[method].gpu_capable else "cpu"
    numbers = [int(z) for z in req["numbers"]]
    calc = engines.make_calculator(method, numbers, int(req.get("charge", 0)), int(req.get("multiplicity", 1)), dev)
    energies: list = []
    errors: dict[int, str] = {}
    for i, pos in enumerate(req.get("positions") or []):
        try:
            atoms = Atoms(numbers=numbers, positions=pos)
            atoms.calc = calc
            energies.append(float(atoms.get_potential_energy()))
        except Exception as exc:  # noqa: BLE001 - one geometry's single point: noted by the caller, the others go on
            first = str(exc).splitlines()[0][:200] if str(exc) else ""
            energies.append(None)
            errors[i] = f"{type(exc).__name__}: {first}"
    return {"energies": energies, "errors": errors, "device": dev, "version": _package_version(method)}


def frequencies_here(req: dict, device: str, log):
    """The vibrational analysis of one geometry on ``device`` (PR 2b: ``pipeline._frequencies`` for an engine without a
    plugin, AIMNet2): ``vibrations.analyze`` with the caller's options; returns its ``VibrationalResult``."""
    from . import pipeline, torch_compat, vibrations

    if device != "cpu" and req.get("cfg") is not None:
        torch_compat.apply_settings(req["cfg"])
    if req["method"] in pipeline.DXTB_METHODS and device != "cpu":
        device = torch_compat.dxtb_device(device)[0]     # as the refinement here: dxtb where it is not slower
    return vibrations.analyze(req["atoms"], req["method"], int(req.get("charge", 0)), int(req.get("multiplicity", 1)),
                              device=device, log=log, **dict(req.get("options") or {}))


def _package_version(method: str) -> str:
    """'aimnet 0.1.2' for AIMNet2 (the rank step's engine record: the helper's package, not the caller's)."""
    name = {"aimnet2": "aimnet"}.get(method, "")
    if not name:
        return ""
    try:
        from importlib import metadata

        return f"{name} {metadata.version(name)}"
    except Exception:  # noqa: BLE001
        return ""


def _gpu_name(device: str) -> str:
    try:
        import torch

        if device.startswith("cuda"):
            return str(torch.cuda.get_device_name(torch.device(device)))
        if device == "mps":
            return "Apple GPU"
    except Exception:  # noqa: BLE001, S110 - only a label
        pass
    return ""


def _torch_version() -> str:
    try:
        import torch

        return str(torch.__version__)
    except Exception:  # noqa: BLE001 - a CPU test helper without PyTorch
        return ""


def serve(inp, out, device_arg: str) -> None:
    """Answer requests from ``inp`` (binary) on ``out`` (binary) until the input ends. The hello first."""
    from .. import resources

    try:
        if device_arg == "cpu":
            device = "cpu"
        else:
            index = int(device_arg.partition(":")[2] or 0) if device_arg.startswith("cuda") else 0
            device = resources.select_device("on", index)
        hello = {"ok": True, **versions(), "torch": _torch_version(), "device": device, "gpu": _gpu_name(device),
                 "pid": os.getpid()}
    except Exception as exc:  # noqa: BLE001 - no GPU there, PyTorch broken: the caller runs the step itself
        write_frame(out, {"ok": False, "error": f"{type(exc).__name__}: {exc}", **_safe_versions()})
        return
    write_frame(out, hello)
    last = [time.time()]

    def idle_watch() -> None:
        while True:
            time.sleep(30.0)
            if time.time() - last[0] > IDLE_S:
                os._exit(0)                # also spares the ROCm teardown that can hang (resources.needs_hard_exit)

    threading.Thread(target=idle_watch, daemon=True, name="gpu-worker-idle").start()
    while True:
        req = read_frame(inp)
        if req is None:
            return
        last[0] = time.time()
        op = req.get("op") if isinstance(req, dict) else None
        if op == "ping":
            write_frame(out, {"ok": True, "pid": os.getpid()})
            continue

        def log(line: str, _out=out) -> None:
            write_frame(_out, {"log": str(line)})

        if op in ("energies", "frequencies"):           # PR 2b: the rank step's single points, the frequencies
            try:
                if op == "energies":
                    reply = {"ok": True, **energies_here(req, device, log)}
                else:
                    vr = frequencies_here(req, device, log)
                    reply = {"ok": True, "result": vr, "device": str(getattr(vr, "device", "") or device)}
                write_frame(out, reply)
            except Exception as exc:  # noqa: BLE001 - the caller runs the step on its CPU instead
                write_frame(out, {"ok": False, "error": f"{type(exc).__name__}: {exc}", "type": type(exc).__name__,
                                  "traceback": traceback.format_exc(limit=8)})
            last[0] = time.time()
            continue
        if op != "refine":
            write_frame(out, {"ok": False, "error": f"unknown request {op!r}"})
            continue
        result, cs, cfg = req["result"], req["cs"], req["cfg"]

        try:
            refined = refine_here(result, cs, cfg, device, log)
            positions = {int(c.conf_id): cs.mol.GetConformer(int(c.conf_id)).GetPositions() for c in refined}
            write_frame(out, {"ok": True, "refined": refined, "positions": positions, "notes": list(result.notes),
                              "device": result.device})
        except Exception as exc:  # noqa: BLE001 - the caller decides (another engine, the CPU, a failed molecule)
            write_frame(out, {"ok": False, "error": f"{type(exc).__name__}: {exc}", "type": type(exc).__name__,
                              "traceback": traceback.format_exc(limit=8), "notes": list(result.notes)})
        last[0] = time.time()


def _safe_versions() -> dict:
    try:
        return versions()
    except Exception:  # noqa: BLE001
        return {}


def main(argv: list[str] | None = None) -> int:
    """``python -m quantabench.chem.gpu_worker THREADS PRIORITY DEVICE``: the helper process."""
    argv = list(sys.argv[1:] if argv is None else argv)
    threads = int(argv[0]) if argv else 1
    level = argv[1] if len(argv) > 1 else "normal"
    device = argv[2] if len(argv) > 2 else "cuda:0"
    from .. import priority, resources

    resources.apply_thread_limits(max(1, threads))
    with contextlib.suppress(Exception):
        priority.apply_to_process(level)
    # frames go to the original stdout; anything a library prints goes to stderr instead of into the protocol
    out = os.fdopen(os.dup(sys.stdout.fileno()), "wb")
    with contextlib.suppress(OSError):
        os.dup2(sys.stderr.fileno(), sys.stdout.fileno())
    serve(sys.stdin.buffer, out, device)
    with contextlib.suppress(Exception):
        out.close()
    resources.hard_exit_if_needed(0)       # AMD's Windows ROCm runtime can hang at shutdown once it used the GPU
    return 0


# ------------------------------------------------------------------------------------------- the caller's side
def _src_dir() -> str:
    """The folder that holds this process's ``quantabench`` package (the helper puts it first on its path)."""
    import quantabench

    return os.path.dirname(os.path.dirname(os.path.abspath(quantabench.__file__)))


def _log_path():
    try:
        from .. import app_log

        d = app_log.log_dir()
        d.mkdir(parents=True, exist_ok=True)
        return d / "gpu_worker.log"
    except Exception:  # noqa: BLE001
        return None


class GpuHelper:
    """One helper process in the GPU environment ``env`` for ``device`` (started on demand, again after a crash)."""

    def __init__(self, env, device: str, threads: int = 1, level: str = ""):
        self.env, self.device = env, str(device)
        self.threads = max(1, int(threads))
        self.level = level
        self.proc: subprocess.Popen | None = None
        self.frames: queue.Queue | None = None
        self.hello: dict = {}
        self.lock = threading.Lock()
        self.failed = ""             # why it could not start: not tried again in this process
        self.crashes = 0

    # ---- process
    def _spawn(self) -> subprocess.Popen:
        from .. import priority, proctree
        from . import external

        env = dict(os.environ)
        for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            env[k] = str(self.threads)
        env["PYTHONPATH"] = os.pathsep.join(p for p in (_src_dir(), env.get("PYTHONPATH", "")) if p)
        env["PYTHONIOENCODING"] = "utf-8"
        env.pop("PYTHONHOME", None)
        level = self.level or priority.lower_of(priority.in_force(), priority.current_level())
        log_path = _log_path()
        err = open(log_path, "ab") if log_path is not None else subprocess.DEVNULL  # noqa: SIM115 - the child's
        try:
            # Windows: in a kill-on-close job, so a crash of this process cannot leave the helper holding the GPU
            # (ENG-3); elsewhere it ends at the end of its stdin
            return proctree.start([self.env.python, "-m", "quantabench.chem.gpu_worker", str(self.threads), level,
                                   self.device], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=err, env=env,
                                  creationflags=external._NO_WINDOW)
        finally:
            if err is not subprocess.DEVNULL:
                err.close()

    def _reader(self, proc, frames: queue.Queue) -> None:
        try:
            while True:
                obj = read_frame(proc.stdout)
                frames.put(obj)
                if obj is None:
                    return
        except Exception as exc:  # noqa: BLE001 - a broken pipe: the caller sees the end
            frames.put(None)
            frames.put(exc)

    def _start(self) -> None:
        if self.failed:
            raise HelperUnavailable(self.failed)
        try:
            proc = self._spawn()
        except OSError as exc:
            self.failed = f"{self.env.name}'s Python could not be started ({exc})"
            raise HelperUnavailable(self.failed) from exc
        frames: queue.Queue = queue.Queue()
        threading.Thread(target=self._reader, args=(proc, frames), daemon=True, name="gpu-worker-reader").start()
        try:
            hello = frames.get(timeout=START_TIMEOUT_S)
        except queue.Empty:
            hello = None
        why = ""
        if not isinstance(hello, dict):
            why = f"{self.env.name}'s helper did not start (no answer in {START_TIMEOUT_S:.0f} s; see gpu_worker.log)"
        elif not hello.get("ok"):
            why = f"{self.env.name} has no usable GPU: {hello.get('error') or '?'}"
        else:
            mine = versions()
            differ = [f"{k} {hello.get(k)} there, {v} here" for k, v in mine.items() if hello.get(k) != v]
            if differ:
                why = f"{self.env.name} differs from this environment ({'; '.join(differ)})"
        if why:
            self._stop(proc)
            self.failed = why
            raise HelperUnavailable(why)
        self.proc, self.frames, self.hello = proc, frames, dict(hello)

    def _stop(self, proc) -> None:
        with contextlib.suppress(Exception):
            proc.stdin.close()
        try:
            proc.wait(timeout=5)
        except Exception:  # noqa: BLE001
            with contextlib.suppress(Exception):
                proc.kill()
            with contextlib.suppress(Exception):
                proc.wait(timeout=5)
        from .. import proctree

        with contextlib.suppress(Exception):
            proctree.release(proc)

    def _ensure(self) -> None:
        if self.proc is None or self.proc.poll() is not None:
            self.proc = None
            self._start()

    # ---- requests
    def _request(self, req: dict, should_stop=lambda: False, log=None) -> dict:
        """Send ``req`` and wait for its reply, passing log frames to ``log``. ``should_stop()``: the helper is
        stopped and ``pipeline.Cancelled`` raised. ``HelperCrashed`` when it ends without a reply."""
        from .optimize import Cancelled

        with self.lock:
            self._ensure()
            proc, frames = self.proc, self.frames
            try:
                write_frame(proc.stdin, req)
            except (OSError, ValueError) as exc:
                self._lost(proc)
                raise HelperCrashed(f"{self.env.name}'s helper stopped ({exc})") from exc
            while True:
                if should_stop():
                    self._lost(proc, kill=True)
                    raise Cancelled()
                try:
                    obj = frames.get(timeout=POLL_S)
                except queue.Empty:
                    if proc.poll() is not None and frames.empty():
                        obj = None
                    else:
                        continue
                if obj is None:
                    code = proc.poll()
                    self._lost(proc)
                    raise HelperCrashed(f"{self.env.name}'s helper ended in the middle of the step (exit code {code})")
                if isinstance(obj, dict) and "log" in obj and len(obj) == 1:
                    if log is not None:
                        log(obj["log"])
                    continue
                return obj

    def _lost(self, proc, kill: bool = False) -> None:
        if kill:
            with contextlib.suppress(Exception):
                proc.kill()
        self._stop(proc)
        self.proc = None
        self.crashes += 0 if kill else 1

    def ping(self) -> dict:
        return self._request({"op": "ping"})

    def refine(self, result, cs, cfg, should_stop, log) -> list:
        """The refinement of ``result``'s molecule in the helper (``refine_here``). Writes the refined positions into
        ``cs.mol`` and the helper's notes into ``result.notes``; ``result.device`` becomes the device it used."""
        reply = self._request({"op": "refine", "result": result, "cs": cs, "cfg": cfg}, should_stop, log)
        if not reply.get("ok"):
            notes = reply.get("notes")
            if isinstance(notes, list):
                result.notes[:] = notes
            raise RuntimeError(reply.get("error") or "the refinement failed in the GPU environment")
        for cid, pos in (reply.get("positions") or {}).items():
            conf = cs.mol.GetConformer(int(cid))
            for j, p in enumerate(pos):
                conf.SetAtomPosition(j, [float(x) for x in p])
        result.notes[:] = list(reply.get("notes") or result.notes)
        result.device = str(reply.get("device") or self.hello.get("device") or self.device)
        return list(reply.get("refined") or [])

    def energies(self, method: str, numbers, charge: int, multiplicity: int, positions, cfg, should_stop,
                 log) -> dict:
        """Single points at ``positions`` (a list of (N, 3) arrays, Å) in the helper (``energies_here``):
        {"energies": [eV or None], "errors": {index: text}, "device", "version"}. RuntimeError when the helper could
        not run them at all (the caller runs them here)."""
        reply = self._request({"op": "energies", "method": method, "numbers": [int(z) for z in numbers],
                               "charge": int(charge), "multiplicity": int(multiplicity),
                               "positions": [np.asarray(p, float) for p in positions], "cfg": cfg}, should_stop, log)
        if not reply.get("ok"):
            raise RuntimeError(reply.get("error") or "the single points failed in the GPU environment")
        return reply

    def frequencies(self, atoms, method: str, charge: int, multiplicity: int, options: dict, cfg, should_stop,
                    log):
        """``vibrations.analyze`` of ``atoms`` in the helper (``frequencies_here``) with ``options``; its
        ``VibrationalResult``. RuntimeError when it failed there (the caller runs it here)."""
        reply = self._request({"op": "frequencies", "atoms": atoms, "method": method, "charge": int(charge),
                               "multiplicity": int(multiplicity), "options": dict(options), "cfg": cfg},
                              should_stop, log)
        if not reply.get("ok"):
            raise RuntimeError(reply.get("error") or "the frequencies failed in the GPU environment")
        return reply["result"]

    def close(self) -> None:
        with self.lock:
            proc, self.proc = self.proc, None
        if proc is not None:
            self._stop(proc)


_helpers: dict[tuple, GpuHelper] = {}
_helpers_lock = threading.Lock()


def helper(env, device: str, threads: int = 1) -> GpuHelper:
    """This process's helper in ``env`` for ``device`` (one per environment and device)."""
    key = (env.python, str(device))
    with _helpers_lock:
        h = _helpers.get(key)
        if h is None:
            h = _helpers[key] = GpuHelper(env, device, threads)
        return h


@atexit.register
def close_all() -> None:
    """End every helper of this process (the end of a run, the end of the process): a GPU context left open keeps
    memory an MD run may want."""
    with _helpers_lock:
        hs = list(_helpers.values())
        _helpers.clear()
    for h in hs:
        h.close()


def probe(env, device: str = "cuda:0") -> dict:
    """Start a helper in ``env``, take its hello and stop it (``doctor``): {"ok", "device", "gpu", "torch", ...,
    "start_s"} or {"ok": False, "error"}. Opens a GPU context there for a moment."""
    h = GpuHelper(env, device)
    t0 = time.monotonic()
    try:
        with h.lock:
            h._ensure()
        return {"ok": True, **h.hello, "start_s": round(time.monotonic() - t0, 1)}
    except HelperUnavailable as exc:
        return {"ok": False, "error": str(exc)}
    finally:
        h.close()


def running() -> list[int]:
    """The pids of this process's live helpers (tests; ``dist.lanes``' child-process checks)."""
    with _helpers_lock:
        hs = list(_helpers.values())
    return [h.proc.pid for h in hs if h.proc is not None and h.proc.poll() is None]


if __name__ == "__main__":
    raise SystemExit(main())
