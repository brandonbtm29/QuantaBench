"""FIX-3: a worker started with gui.workers.start runs in its own thread and is destroyed in the GUI thread. Destroyed
in its own thread at the thread's end, its ~QObject held a Qt signal-slot lock while PySide waited for the GIL, and the
GUI thread (holding the GIL inside a layout's QObject::connect) waited for that lock: the CI hang of Nov 13-16."""

import threading
import time

import pytest
from conftest import HAS_DISPLAY

pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(app, cond, timeout=10.0):
    from PySide6.QtCore import QEvent

    t = time.time()
    while not cond() and time.time() - t < timeout:
        app.processEvents()
        app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        time.sleep(0.01)
    return cond()


def test_a_worker_runs_in_its_thread_and_is_destroyed_in_the_gui_thread():
    from PySide6.QtCore import QObject

    from quantabench.gui import workers

    app = _app()
    owner = QObject()
    gui = threading.get_ident()
    ran_in, lives_in, done, destroyed_in = [], [], [], []

    def job():
        ran_in.append(threading.get_ident())
        lives_in.append(w.thread() is app.thread())
        return 42

    w = workers.FunctionWorker(job)
    w.destroyed.connect(lambda *_a: destroyed_in.append(threading.get_ident()))
    thread = workers.start(w, owner, on_done=lambda v: done.append((v, w.thread() is app.thread())))
    assert _wait(app, lambda: bool(destroyed_in))
    assert ran_in and ran_in[0] != gui                              # the work ran off the GUI thread
    assert lives_in == [True] and done == [(42, True)]              # and the worker never left it: nothing to move back (FIX-15)
    assert destroyed_in == [gui]                                    # destroyed in the GUI thread
    assert not owner.__dict__.get("_live_workers")                  # let go of, in the GUI thread too
    assert _wait(app, lambda: not _alive(thread))


def test_no_code_moves_objects_between_threads():
    """FIX-15: PySide keeps the GIL while ``moveToThread`` waits for one of Qt's locks, and a thread that holds the lock may wait for the
    GIL. ``workers.start`` does without it, and so must everything else in the window."""
    from pathlib import Path

    import quantabench

    gui = Path(quantabench.__file__).parent / "gui"
    assert [p.name for p in gui.glob("*.py") if ".moveToThread(" in p.read_text(encoding="utf-8")] == []


def test_a_worker_that_fails_reports_in_the_gui_thread():
    from PySide6.QtCore import QObject

    from quantabench.gui import workers

    app, owner, seen = _app(), QObject(), []

    def broken():
        raise ValueError("no such file")

    thread = workers.start(workers.FunctionWorker(broken), owner, on_failed=lambda msg: seen.append((msg, threading.get_ident())))
    assert _wait(app, lambda: bool(seen)) and seen == [("ValueError: no such file", threading.get_ident())]
    assert _wait(app, lambda: not _alive(thread) and not owner.__dict__.get("_live_workers"))


def _alive(thread) -> bool:
    try:
        return thread.isRunning()
    except RuntimeError:                                            # deleted (deleteLater): it ended
        return False


def test_many_workers_while_the_gui_thread_lays_out_widgets():
    """The shape of the hang, many times over: workers ending while the GUI thread shows and hides widgets in a
    layout (each show runs QLayout::activate, which connects signals). Before the fix this could deadlock."""
    from PySide6.QtWidgets import QLabel, QVBoxLayout, QWidget

    from quantabench.gui import workers

    app = _app()
    win = QWidget()
    lay = QVBoxLayout(win)
    labels = [QLabel(f"note {i}") for i in range(20)]
    for lab in labels:
        lab.setWordWrap(True)
        lay.addWidget(lab)
    win.show()
    finished = []
    for i in range(60):
        w = workers.FunctionWorker(lambda i=i: i)
        workers.start(w, win, on_done=finished.append)
        for lab in labels[i % 5::5]:
            lab.setVisible(not lab.isVisible())
        app.processEvents()
    assert _wait(app, lambda: len(finished) == 60, 30)
    assert sorted(finished) == list(range(60))
    assert _wait(app, lambda: not win.__dict__.get("_live_workers"), 10)
    win.close()


LATE = """
import gc, time
from PySide6.QtWidgets import QApplication, QDialog
from quantabench.gui import workers

app = QApplication([])

class Late(workers.FunctionWorker):
    def run(self):
        super().run()
        time.sleep(0.5)

def look_up():
    d, got = QDialog(), []
    workers.start(Late(lambda: 1), d, got.append)
    while not got:
        app.processEvents()
        time.sleep(0.005)

look_up()
gc.collect()
print("alive")
"""


def test_a_dialog_may_go_while_its_thread_is_ending():
    """The result is there and the thread has not ended yet: Qt aborts the process when a running QThread is destroyed with its owner."""
    import subprocess
    import sys

    r = subprocess.run([sys.executable, "-c", LATE], capture_output=True, text=True, timeout=120)
    assert r.returncode == 0 and "alive" in r.stdout, r.stderr[-2000:]
