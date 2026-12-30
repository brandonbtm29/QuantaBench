"""Temporary (see ci.yml, window-time): how long QuantaBench's main window takes to open, and where the time goes."""
import cProfile
import os
import pstats
import sys
import tempfile
import time

d = tempfile.mkdtemp()
for k in ("SETTINGS_DIR", "CACHE_DIR", "WORKER_STATE", "SCRATCH_DIR", "LOG_DIR"):
    os.environ["QUANTABENCH_" + k] = f"{d}/{k}"
os.environ["QUANTABENCH_WINDOW_STATE"] = d + "/w.ini"
os.environ["QUANTABENCH_GPU_ENV_PYTHON"] = "off"

from PySide6.QtWidgets import QApplication, QWidget  # noqa: E402

app = QApplication([])
import quantabench  # noqa: E402
from quantabench import settings as sm  # noqa: E402
from quantabench.gui.main_window import MainWindow  # noqa: E402


def one(prof=None):
    t = time.perf_counter()
    if prof:
        prof.enable()
    w = MainWindow(sm.Settings(output_dir=d + "/runs"))
    a = time.perf_counter() - t
    w.resize(1400, 900)
    w.show()
    b = time.perf_counter() - t
    app.processEvents()
    c = time.perf_counter() - t
    if prof:
        prof.disable()
    n = len(w.findChildren(QWidget))
    t = time.perf_counter()
    w.close()
    while not w.closed:
        app.processEvents()
    return a, b, c, time.perf_counter() - t, n, w


kept = [one() for _ in range(10)]                       # kept in memory, as the tests do
print(sys.argv[1], quantabench.__file__.split("/src/")[0][-12:], "widgets", kept[-1][4])
for i, what in enumerate(("made", "shown", "drawn", "closed")):
    print(f"  {what:7s}", " ".join(f"{k[i]:5.2f}" for k in kept), flush=True)
if len(sys.argv) > 2:
    p = cProfile.Profile()
    for _ in range(3):
        kept.append(one(p))
    pstats.Stats(p).sort_stats("tottime").print_stats(35)
    pstats.Stats(p).sort_stats("cumulative").print_stats("gui", 40)
sys.stdout.flush()
os._exit(0)
