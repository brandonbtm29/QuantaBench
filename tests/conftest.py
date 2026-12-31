import gc
import os
import sys

import pytest

_EXIT_STATUS = [0]

#: Qt can open windows: always on Windows and macOS (Cocoa; a Mac never sets $DISPLAY, which used to skip every
#: GUI test there, on the CI runner and on the MacBook alike), on Linux with an X display (xvfb-run in CI).
HAS_DISPLAY = os.name == "nt" or sys.platform == "darwin" or bool(os.environ.get("DISPLAY"))


#: Session-wide stand-ins for the user's folders. The per-test ``isolated_settings`` fixture points these at the
#: test's tmp_path through ``monkeypatch``; a test that calls ``monkeypatch.undo()`` (or code that runs after the
#: test, such as a window closed later) then falls back to these, never to the real settings folder that
#: ``settings_location.json`` points at. That fallback once let a test overwrite the shared settings.json
#: (2026-11-07: output_dir set to a pytest folder, the per-machine engine paths dropped).
_SESSION_DIRS = {"QUANTABENCH_SETTINGS_DIR": "settings", "QUANTABENCH_WINDOW_STATE": "window_state.ini",
                 "QUANTABENCH_CACHE_DIR": "cache", "QUANTABENCH_WORKER_STATE": "worker_state",
                 "QUANTABENCH_SCRATCH_DIR": "scratch"}
_SESSION_ROOT: list[str] = []
#: the CI hang watchdog process (tests/hang_watchdog.py, QB_HANG_WATCHDOG=1): told when each test starts and ends
_WATCHDOG: list = []


def window_size(w, width: int, height: int) -> None:
    """Give the main window this size, also where the screen is smaller. The screens of GitHub's Mac and Windows have 1024 x 768 points, and both
    systems cut a window down to that, but never below its least size (which was larger than those screens itself until UI-14)."""
    free = w.screen().availableGeometry()
    if w.property("least_size_for_the_test"):
        w.setMinimumSize(0, 0)
    if sys.platform != "linux" and (width > free.width() or height > free.height() - 40):        # 40: its title bar
        w.setProperty("least_size_for_the_test", True)
        w.setMinimumSize(width, height)
    w.resize(width, height)


def _start_watchdog() -> None:
    """Start tests/hang_watchdog.py for this pytest process (CI only: QB_HANG_WATCHDOG=1). It dumps the native stacks
    of a test that runs longer than QB_HANG_DUMP_S (default 200 s) and kills the process after QB_HANG_KILL_S (420 s):
    a hang inside Qt that holds the GIL is out of reach of pytest-timeout and shows only Python frames in faulthandler's
    dump."""
    if os.environ.get("QB_HANG_WATCHDOG") != "1" or os.environ.get("QB_TEST_SKETCHER_CHILD") == "1":
        return
    import subprocess

    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "hang_watchdog.py")
    args = [sys.executable, script, str(os.getpid()), os.environ.get("QB_HANG_DUMP_S", "200"),
            os.environ.get("QB_HANG_KILL_S", "420")]
    try:
        _WATCHDOG.append(subprocess.Popen(args, stdin=subprocess.PIPE, text=True, bufsize=1))
    except OSError as exc:
        sys.stderr.write(f"hang watchdog not started: {exc}\n")


def _tell_watchdog(line: str) -> None:
    for proc in _WATCHDOG:
        try:
            proc.stdin.write(line + "\n")
            proc.stdin.flush()
        except (OSError, ValueError):
            pass


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_protocol(item, nextitem):
    _tell_watchdog(f"start {item.nodeid}")
    try:
        yield
    finally:
        _tell_watchdog("end")
        gc.collect(1)                   # this test's young cycles, here in the main thread (_collect_in_main_thread_only)


def _collect_in_main_thread_only() -> None:
    """Python's cyclic garbage collector runs in whichever thread allocates when a threshold is passed. In the GUI
    tests that is often a sensors or worker thread, and garbage that holds a Qt object (a window and its panels refer to
    each other) is then destroyed there, outside the GUI thread, possibly while the GUI thread deletes the same object
    (a posted DeferredDelete): the process aborts or the heap is corrupted (Windows CI, 2026-11-16: a pure virtual call
    in ``~QObject`` during ``sendPostedEvents``, and a 0xc0000374, while a sensors thread loaded certificates; FIX-5). As in the app (gui/app.py),
    automatic collection is off: the young generations are collected after every test, everything at the end of each
    module (``_collect_in_main_thread``), always in the main thread."""
    gc.disable()


def pytest_configure(config):
    """Point the settings, window state and cache at a session folder before any test runs (see _SESSION_DIRS).

    The real-sketcher test (tests/test_gui_sketcher.py, QB_TEST_SKETCHER=1) runs in a child pytest with
    QB_TEST_SKETCHER_CHILD=1: Qt WebEngine accepts the sketcher's URL scheme only before the first QApplication,
    and its Chromium helper processes live as long as the process (the lane tests check that no child processes
    are left). Every other run never loads Qt WebEngine."""
    import tempfile

    # TEST-WIN-1: under Qt's offscreen platform pyvistaqt's on-screen QtInteractor crashes the process on Windows (an
    # access violation in its initialize); with PYVISTA_OFF_SCREEN the viewer shows "3D view unavailable" instead and
    # the tests that need a drawn view skip (the workstation runs the suite this way: docs/dev/RUNBOOK.md)
    if os.environ.get("QT_QPA_PLATFORM", "").lower() == "offscreen":
        os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
    root = tempfile.mkdtemp(prefix="quantabench-tests-")
    _SESSION_ROOT.append(root)
    for var, name in _SESSION_DIRS.items():
        os.environ[var] = os.path.join(root, name)
    # ENV-1: no GPU environment, so no test starts a helper on a real GPU (in a checkout with a .venv-rocm beside the
    # .venv, an AIMNet2 test or a GPU lane would otherwise use it); tests of it set a stand-in (tests/test_gpu_*.py)
    os.environ["QUANTABENCH_GPU_ENV_PYTHON"] = "off"
    if os.environ.get("QB_TEST_SKETCHER_CHILD") == "1" and HAS_DISPLAY:
        from quantabench.gui import sketcher_web

        sketcher_web.prepare_before_app()
    _start_watchdog()
    _collect_in_main_thread_only()


def pytest_sessionfinish(session, exitstatus):
    _EXIT_STATUS[0] = int(exitstatus)


def pytest_unconfigure(config):
    """AMD's Windows ROCm runtime can hang at interpreter shutdown after GPU tests (the Windows workstation): leave at once
    once pytest has reported, keeping its exit status (``resources.hard_exit_if_needed``)."""
    import shutil

    from quantabench import resources

    for root in _SESSION_ROOT:
        shutil.rmtree(root, ignore_errors=True)
    for proc in _WATCHDOG:              # end of input ends it
        try:
            proc.stdin.close()
            proc.wait(timeout=5)
        except Exception:  # noqa: BLE001 - never worth failing the session
            proc.kill()
    resources.hard_exit_if_needed(_EXIT_STATUS[0])


@pytest.fixture(autouse=True, scope="module")
def _collect_in_main_thread():
    """Collect each test module's reference cycles here, in the main thread. Left to chance, a cycle that
    holds a Qt window (a panel and its window refer to each other) may be collected by a worker thread of a
    later module (the HTTP worker tests), and Qt aborts the process when a widget is destroyed outside the
    GUI thread. The app itself collects in its GUI thread on a timer (gui/app.py). Automatic collection is off
    for the session (``_collect_in_main_thread_only``)."""
    yield
    gc.collect()


@pytest.fixture(autouse=True)
def isolated_settings(tmp_path, monkeypatch):
    """Never touch the real settings folder (or the GUI's saved window layout) from tests."""
    monkeypatch.setenv("QUANTABENCH_SETTINGS_DIR", str(tmp_path / "settings"))
    monkeypatch.setenv("QUANTABENCH_WINDOW_STATE", str(tmp_path / "window_state.ini"))
    monkeypatch.setenv("QUANTABENCH_CACHE_DIR", str(tmp_path / "cache"))      # program version cache
    # this machine's worker state (its pause file, DIST-7): a grid's local share and the GUI read it
    monkeypatch.setenv("QUANTABENCH_WORKER_STATE", str(tmp_path / "worker_state"))
    # the scratch root (chem.external.scratch_root): every run sweeps what ended processes left there, which must
    # never be the real one (Psi4 integrals and kept logs of the user's own runs)
    monkeypatch.setenv("QUANTABENCH_SCRATCH_DIR", str(tmp_path / "scratch_root"))
    # the app's log folder (quantabench.app_log: the job log file), never the real one
    monkeypatch.setenv("QUANTABENCH_LOG_DIR", str(tmp_path / "logs"))
    # no GPU environment (ENV-1, quantabench.gpu_env.find): never a helper on a real GPU; see pytest_configure
    monkeypatch.setenv("QUANTABENCH_GPU_ENV_PYTHON", "off")
    yield tmp_path
    app_log = sys.modules.get("quantabench.app_log")
    if app_log is not None:
        app_log.close()


@pytest.fixture(autouse=True)
def _keep_the_test_process_priority(monkeypatch):
    """``build``, ``grid build`` and ``worker`` lower their own process (``priority.apply_to_process``); in a test that
    process is pytest's, and a lowered nice value cannot be raised again. Here it only records the level (which
    ``run_program`` then uses for its programs) and forgets it after the test. Lanes are child processes and still
    lower themselves for real; tests/test_priority.py checks the real thing in a child process."""
    from quantabench import priority

    monkeypatch.setattr(priority, "_process_level", None)

    def record_only(level) -> str:
        priority._process_level = priority.lower_of(priority.normalize(level), priority.current_level())
        return f"{priority._process_level} (not applied to the test process)"

    monkeypatch.setattr(priority, "apply_to_process", record_only)
    yield


#: The available memory the memory guard's auto budget sees in tests (``_memory_guard_sees_a_fixed_machine``), GB
TEST_AVAILABLE_GB = 64.0


@pytest.fixture(autouse=True)
def _memory_guard_sees_a_fixed_machine(monkeypatch):
    """The memory guard's auto budget (``chem.memory_guard.resolve_budget_gb``) is the machine's available memory when a
    step starts, divided by the lanes, and its check adds this process's resident memory. Late in a full run on a busy
    workstation the pytest process holds 3-4 GB while 1.5-3.3 GB are available, so tests that only use a dxtb step (the
    frequencies, the GFN1 pipeline, the solvated properties) were stopped by the guard; alone they pass (TEST-WIN-1).
    Here the auto budget always sees ``TEST_AVAILABLE_GB``: the guard's logic still runs, but whether a test passes no
    longer depends on what else the machine is doing. The guard's own tests set a budget, ``available=`` or
    ``current_mb=`` (tests/test_memory_guard.py); a test that wants another reading patches ``available_gb`` itself.
    Lanes take the share their parent (this process) resolved; a CLI run in a subprocess reads the real memory, but
    starts with a small footprint."""
    from quantabench.chem import memory_guard

    monkeypatch.setattr(memory_guard, "available_gb", lambda: TEST_AVAILABLE_GB)
    yield


PFOA = "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
K_PFOS = "[K+].[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
FBSA = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)S(=O)(=O)N"


@pytest.fixture(autouse=True)
def pubchem_is_out_of_reach(monkeypatch):
    """No test asks PubChem or fetches IUPAC's pKa table by itself: the client that code makes on its own (``pubchem.default_client``)
    finds no network. A test that wants answers gives a client with its own transport."""
    from quantabench.chem import iupac_pka, pubchem

    def closed(*_args):
        raise OSError("the tests have no network")

    monkeypatch.setattr(pubchem, "_DEFAULT", pubchem.PubChemClient(cache=False, max_retries=0, transport=closed, sleep=lambda _s: None))
    monkeypatch.setattr(iupac_pka, "urllib_transport", closed)
    monkeypatch.setattr(iupac_pka, "_TABLE", None)


@pytest.fixture(scope="session")
def opls_table():
    """foyer's OPLS-AA table for ``oplsaa-any``, which QuantaBench fetches on first use (``md.ff_table``). Read once for the whole session; without
    internet the tests that need it are skipped."""
    from quantabench.md import ff_any, ff_table

    try:
        ff_any.general()
    except ff_table.TableError as exc:
        pytest.skip(str(exc))
    return ff_any.general()
