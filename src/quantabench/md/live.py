"""What an MD run has measured so far, for the plots of the Simulate dock's Runs step (SIM-4): the surface tension of a slab,
the density of its bulk part or of a bulk liquid, the viscosity of a driven one, the free energy of a molecule through the surface of water, and the force of a steered pull, each read from the run's own output files
while it is still writing them.

    r = Reader(folder)
    r.read() -> {"sigma": Live, "density": Live, "viscosity": Live, "pull": Live}     # what the folder has something for

``Reader`` keeps what it has read and takes only the new lines the next time (a slab's ``sigma_kb.txt`` grows to half a
million rows), and leaves a half-written last line for later. A file that got shorter (a resumed run cuts its outputs back
to the checkpoint) is read again from its start.

These are quick looks: blocks and a running mean with its standard error. The numbers to report come from ``md
surface-tension``, ``md bulk-properties``, ``md transport-properties`` and ``md parse``, which also check them.
"""

from __future__ import annotations

import contextlib
import io
import math
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import sim

#: σ's block length, ns: a block is one point of the plot
BLOCK_NS = 0.25
FLOW_BLOCK_NS = 0.1                  # a viscosity's
MIN_BLOCKS = 4                       # no error bar on fewer blocks
MAX_POINTS = 600                     # a pull's raw samples are averaged down to this many points

LABELS = {"sigma": "Surface tension so far (mN/m)", "density": "Bulk density so far (g/cm³)",
          "viscosity": "Viscosity so far (mPa·s)", "profile": "Free energy so far (kcal/mol)", "pull": "Pull force (kcal/mol/Å)"}
X_LABELS = {"sigma": "slab time (ns)", "density": "bulk NPT time (ns)", "viscosity": "flow time (ns)", "profile": "height over the surface of the water (Å)",
            "pull": "distance pulled (Å)"}
DIGITS = {"sigma": 2, "density": 4, "viscosity": 3, "profile": 2, "pull": 2}


@dataclass
class Live:
    """One quantity: ``x``/``y`` its blocks or samples; ``mean_x``/``mean``/``error`` the running mean and its standard
    error (NaN before ``MIN_BLOCKS``); ``start`` where the averaging starts; ``reference`` the value to compare with and
    ``reference_word`` what it is: "measured" when it was looked up, "given" when it was typed in at set-up."""

    key: str
    x: np.ndarray
    y: np.ndarray
    mean_x: np.ndarray = field(default_factory=lambda: np.empty(0))
    mean: np.ndarray = field(default_factory=lambda: np.empty(0))
    error: np.ndarray = field(default_factory=lambda: np.empty(0))
    start: float | None = None
    reference: float | None = None
    text: str = ""
    reference_word: str = "given"

    @property
    def label(self) -> str:
        return LABELS[self.key]

    @property
    def x_label(self) -> str:
        return X_LABELS[self.key]


class Table:
    """The numeric rows of a growing text file (comments with ``#``), read incrementally."""

    def __init__(self, path: Path, columns: int):
        self.path, self.columns = path, columns
        self._at = 0
        self._rows: list[np.ndarray] = []

    def read(self) -> np.ndarray:
        try:
            size = self.path.stat().st_size
        except OSError:
            size = 0
        if size < self._at:                              # cut back by a resume, or another run's file
            self._at, self._rows = 0, []
        if size > self._at:
            with contextlib.suppress(OSError), self.path.open("rb") as fh:
                fh.seek(self._at)
                chunk = fh.read()
                end = chunk.rfind(b"\n") + 1             # the last line may be half written
                self._at += end
                new = self._parse(chunk[:end])
                if len(new):
                    self._rows.append(new)
        if not self._rows:
            return np.empty((0, self.columns))
        if len(self._rows) > 1:
            self._rows = [np.concatenate(self._rows)]
        return self._rows[0]

    def _parse(self, data: bytes) -> np.ndarray:
        with contextlib.suppress(ValueError), warnings.catch_warnings():      # the usual case, 30x faster than the loop
            warnings.simplefilter("ignore", UserWarning)                      # only comments so far
            return np.loadtxt(io.BytesIO(data), comments="#", usecols=range(self.columns), ndmin=2)
        rows = []                                        # a damaged line somewhere: skip it
        for line in data.splitlines():
            t = line.split()
            if len(t) >= self.columns and not t[0].startswith(b"#"):
                with contextlib.suppress(ValueError):
                    rows.append([float(v) for v in t[:self.columns]])
        return np.array(rows, dtype=float) if rows else np.empty((0, self.columns))


def running(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(x, mean of y so far, its standard error)`` at every block (NaN before ``MIN_BLOCKS``)."""
    n = np.arange(1, len(y) + 1, dtype=float)
    mean = np.cumsum(y) / n
    var = np.cumsum(y * y) / n - mean * mean
    with np.errstate(divide="ignore", invalid="ignore"):
        se = np.sqrt(np.maximum(var, 0.0) / (n - 1))
    se[n < MIN_BLOCKS] = np.nan
    return x, mean, se


def _blocks(t: np.ndarray, y: np.ndarray, width: float) -> tuple[np.ndarray, np.ndarray]:
    """Means of ``y`` over full blocks of ``width`` along ``t`` (a sample at a block's end belongs to it): ``(block
    centres, means)``."""
    i = np.maximum(np.ceil(t / width - 1e-9).astype(int) - 1, 0)
    if len(i) and t[-1] < (i[-1] + 1) * width - 0.5 * (t[-1] - t[0]) / max(1, len(t) - 1):
        keep = i < i[-1]                                 # the last block is not full yet
        i, y = i[keep], y[keep]
    if not len(i):
        return np.empty(0), np.empty(0)
    n = np.bincount(i)
    total = np.bincount(i, weights=y)
    k = np.nonzero(n)[0]
    return (k + 0.5) * width, total[k] / n[k]


def _pm(key: str, value: float, error: float) -> str:
    d = DIGITS[key]
    return f"{value:.{d}f}" + (f" ± {error:.{d}f}" if math.isfinite(error) else "")


class Reader:
    """The live quantities of one run folder."""

    def __init__(self, folder: str | Path):
        self.folder = Path(folder)
        self.setup: Mapping = sim.read_json(self.folder / "liquid_setup.json") or {}
        self._sigma = Table(self.folder / "sigma_kb.txt", 2)
        self._tensor = Table(self.folder / "pressure_tensor.txt", 4)
        self._area = Table(self.folder / "test_area.txt", 4)
        self._density = Table(self.folder / "bulk_density.txt", 2)
        self._flow = Table(self.folder / "flow.txt", 2)
        self._pull = Table(self.folder / "pull_force.txt", 5)
        self._heights = Table(self.folder / "surface.txt", 2 + 2 * int((self.setup.get("windows") or {}).get("per_side") or 1))

    def read(self) -> dict[str, Live]:
        out = {}
        for key, fn in (("sigma", self.sigma), ("viscosity", self.viscosity), ("density", self.density),
                        ("profile", self.profile), ("pull", self.pull)):
            with contextlib.suppress(OSError, ValueError, KeyError, IndexError):
                r = fn()
                if r is not None:
                    out[key] = r
        return out

    # ------------------------------------------------------------------ a slab
    def _config(self, key: str, default: float) -> float:
        v = (self.setup.get("config") or {}).get(key)
        return default if v is None else float(v)

    def _reference(self, key: str) -> float | None:
        refs = self.setup.get("references") or {}
        v = refs.get({"density": "density_g_cm3", "viscosity": "viscosity_mPa_s"}.get(key, key)) or self._config(f"reference_{key}", 0.0)
        return float(v) if v else None

    def _reference_word(self, key: str) -> str:
        from ..chem import measured as MS

        note = str((self.setup.get("references") or {}).get("note") or (self.setup.get("config") or {}).get("reference_note") or "")
        return "measured" if MS.looked_up(note, {"sigma": "surface_tension"}.get(key, key)) else "given"

    def sigma(self) -> Live | None:
        """Blocks of ``BLOCK_NS`` of the run's own σ samples (OpenMM), its pressure tensor (LAMMPS) or its test-area samples (a
        water slab: their central difference), and the running mean from the end of the settling time on."""
        from . import surface_tension as ST

        box_file = self.folder / "slab_box.txt"
        if not box_file.is_file():
            return None
        box = ST.read_slab_box(box_file)
        rows = self._sigma.read()
        if len(rows):
            steps, sigma = rows[:, 0], rows[:, 1]
        elif self.setup.get("kind") == "water-slab":
            from .openmm_run import KCAL_MOL_A2_TO_MN_M

            rows = self._area.read()
            if not len(rows):
                return None
            strain = self._config("ta_strain", 2e-4)                       # dA of both surfaces: 2 A strain, up and down
            steps, sigma = rows[:, 0], (rows[:, 1] - rows[:, 2]) / (4.0 * strain * rows[:, 3]) * KCAL_MOL_A2_TO_MN_M
        else:
            rows = self._tensor.read()
            if not len(rows):
                return None
            steps, sigma = rows[:, 0], ST.sigma_series(rows, box["lz"])
        dt = box.get("dt", self._config("timestep", 1.0))
        settle = box.get("settle_steps", self._config("settle_ns", 2.0) * 1e6 / dt) * dt * 1e-6
        x, y = _blocks(steps * dt * 1e-6, sigma, BLOCK_NS)
        if not len(x):
            return None
        live = Live("sigma", x, y, start=settle, reference=self._reference("sigma"), reference_word=self._reference_word("sigma"))
        keep = x > settle
        if keep.any():
            live.mean_x, live.mean, live.error = running(x[keep], y[keep])
            live.text = f"σ so far {_pm('sigma', live.mean[-1], live.error[-1])} mN/m from {keep.sum() * BLOCK_NS:g} ns"
        else:
            live.text = f"settling until {settle:g} ns: no σ yet"
        return live

    # ------------------------------------------------------------------ the bulk
    def density(self) -> Live | None:
        """The NPT's density (1-ps averages), and its running mean after the equilibration of a bulk liquid's folder, or
        after half the time so far for a slab's bulk part."""
        rows = self._density.read()
        if len(rows) < 2:
            return None
        dt = self._config("timestep", 1.0)
        start = 0.0
        run = sim.read_json(self.folder / sim.RUN_FILE) or {}
        for part in (run.get("protocol") or {}).get("parts") or []:
            for stage in part.get("stages") or []:
                if part.get("name") == "bulk" and stage.get("kind") == "npt":
                    start = float(stage.get("start") or 0)
        rows = rows[rows[:, 0] > start]
        if len(rows) < 2:
            return None
        t, rho = (rows[:, 0] - start) * dt * 1e-6, rows[:, 1]
        live = Live("density", t, rho, reference=self._reference("density"), reference_word=self._reference_word("density"))
        live.start = float(self.setup.get("equil_ns") or t[-1] / 2)
        keep = t > live.start
        blocks = min(20, int(keep.sum() // 5))
        if blocks >= MIN_BLOCKS:
            n = int(keep.sum()) // blocks
            xs, ys = t[keep][:n * blocks].reshape(blocks, n), rho[keep][:n * blocks].reshape(blocks, n)
            live.mean_x, live.mean, live.error = running(xs[:, -1], ys.mean(axis=1))
            live.text = f"density so far {_pm('density', live.mean[-1], live.error[-1])} g/cm³"
        if len(t) > MAX_POINTS:
            n = -(-len(t) // MAX_POINTS)
            m = len(t) // n * n
            live.x, live.y = t[:m].reshape(-1, n).mean(axis=1), rho[:m].reshape(-1, n).mean(axis=1)
        return live

    # ------------------------------------------------------------------ a driven flow
    def viscosity(self) -> Live | None:
        """Blocks of ``FLOW_BLOCK_NS`` of the viscosity from the flow's amplitude at each acceleration, the settling times
        left out, and the running mean over all of them."""
        from . import transport as TR
        from .transport_analysis import viscosity

        box = sim.read_json(self.folder / TR.BOX_JSON)
        rows = self._flow.read()
        if not box or not len(rows):
            return None
        dt = self._config("timestep", 1.0) * 1e-6
        xs, ys = [], []
        for s in self.setup["flow"]["stages"]:
            r = rows[(rows[:, 0] > s["settled"]) & (rows[:, 0] <= s["end"])]
            if len(r):
                x, v = _blocks((r[:, 0] - s["settled"]) * dt, r[:, 1], FLOW_BLOCK_NS)
                ok = v > 0
                xs.append(x[ok] + s["settled"] * dt)
                ys.append(np.array([viscosity(s["acceleration_nm_ps2"], u, box["density_g_cm3"], box["box_A"][2])
                                    for u in v[ok]]))
        x, y = (np.concatenate(v) if xs else np.empty(0) for v in (xs, ys))
        if not len(x):
            return None
        live = Live("viscosity", x, y, reference=self._reference("viscosity"), reference_word=self._reference_word("viscosity"))
        live.mean_x, live.mean, live.error = running(x, y)
        live.text = f"viscosity so far {_pm('viscosity', live.mean[-1], live.error[-1])} mPa·s"
        return live

    # ------------------------------------------------------------------ a molecule through the surface of water
    def profile(self) -> Live | None:
        """The free energy at every height, once a copy has been at each."""
        from . import water_surface_analysis as A

        rows = self._heights.read()
        if self.setup.get("kind") != "water-surface" or not len(rows):
            return None
        total = len(self.setup["windows"]["stages"])
        got = A.so_far(self.setup, rows)
        if isinstance(got, int):
            return Live("profile", np.empty(0), np.empty(0), text=f"{got} of {total} windows done; the free energy shows after {math.ceil(total / 2)}")
        z, w, done = got
        ok = np.isfinite(w)
        z, w = z[ok], w[ok]
        return Live("profile", z, w, z, w, np.full(len(z), np.nan),
                    text=f"lowest free energy so far {w.min():.1f} kcal/mol at {z[int(w.argmin())]:+.1f} Å, from {done} of {total} windows")

    # ------------------------------------------------------------------ a pull
    def pull(self) -> Live | None:
        """The spring's force against the distance pulled, averaged down to ``MAX_POINTS``; the running mean is its smooth
        curve (11 points)."""
        from .lammps_log import running_mean

        rows = self._pull.read()
        if len(rows) < 3:
            return None
        x, f, work = rows[:, 2], rows[:, 3], rows[:, 4]
        if len(x) > MAX_POINTS:
            n = -(-len(x) // MAX_POINTS)
            m = len(x) // n * n
            x, f = x[:m].reshape(-1, n).mean(axis=1), f[:m].reshape(-1, n).mean(axis=1)
        live = Live("pull", x, f)
        smooth = np.asarray(running_mean(f, 11), float)
        live.mean_x, live.mean, live.error = x, smooth, np.full(len(x), np.nan)
        live.text = (f"peak force {smooth.max():.2f} kcal/mol/Å at {x[int(smooth.argmax())]:.1f} Å; work so far "
                     f"{work[-1]:.1f} kcal/mol over {rows[-1, 2]:.1f} Å")
        return live
