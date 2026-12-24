"""gui.error_box: unexpected errors are written down and shown once."""

import errno
import sys
import threading

import pytest
from test_gui_table import _app, needs_display

from quantabench import app_log
from quantabench.gui import error_box as E


def raised(exc):
    try:
        raise exc
    except type(exc):
        return sys.exc_info()


@pytest.fixture
def shown(monkeypatch):
    got = []
    monkeypatch.setattr(E, "_shown", {})
    monkeypatch.setattr(E, "show", lambda exc, text: got.append((exc, text)))
    return got


def log() -> str:
    return (app_log.log_dir() / app_log.ERROR_LOG).read_text(encoding="utf-8")


def test_without_a_terminal_the_error_is_still_shown(shown, monkeypatch):
    monkeypatch.setattr(sys, "__stderr__", None)                          # as on Windows from the Start menu
    E.hook(*raised(ValueError("no such thing")))
    assert len(shown) == 1 and "ValueError: no such thing" in shown[0][1] and "ValueError: no such thing" in log()


def test_the_same_error_is_shown_once_and_written_each_time(shown, monkeypatch):
    for _ in range(3):
        E.hook(*raised(ValueError("again")))
    assert len(shown) == 1 and log().count("ValueError: again") == 3
    E.hook(*raised(KeyError("another")))
    assert len(shown) == 2
    monkeypatch.setattr(E, "_open", True)                                 # a box is on the screen
    E.hook(*raised(TypeError("meanwhile")))
    assert len(shown) == 2 and "meanwhile" in log()


def test_an_error_on_another_thread_is_only_written_down(shown, monkeypatch):
    before = sys.excepthook, threading.excepthook
    try:
        E.install()

        def work():
            raise RuntimeError("in a thread")

        t = threading.Thread(target=work)
        t.start()
        t.join()
        assert sys.excepthook is E.hook and not shown and "RuntimeError: in a thread" in log()
        t = threading.Thread(target=lambda: E.hook(*raised(RuntimeError("a slot in a thread"))))
        t.start()
        t.join()
        assert not shown and "a slot in a thread" in log()
    finally:
        sys.excepthook, threading.excepthook = before


def test_files_that_cannot_be_written():
    assert "Excel" in E.file_trouble(PermissionError(errno.EACCES, "Permission denied", "/a/table.csv"))
    assert E.file_trouble(FileNotFoundError(errno.ENOENT, "No such file", "/a/x.csv")).startswith("x.csv is not there")
    assert "disk is full" in E.file_trouble(OSError(errno.ENOSPC, "No space left", "/a/x.csv"))
    assert E.file_trouble(OSError("odd")) == E.file_trouble(ValueError("x")) == ""


def test_the_log_moves_when_it_is_large_and_never_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(app_log, "MAX_ERRORS", 50)
    assert app_log.error("a" * 60) and app_log.error("b")
    assert "b" in log() and "a" * 60 in (app_log.log_dir() / (app_log.ERROR_LOG + ".1")).read_text(encoding="utf-8")
    blocker = tmp_path / "file"
    blocker.write_text("x", encoding="utf-8")
    monkeypatch.setenv(app_log.ENV, str(blocker / "logs"))
    assert app_log.error("lost") is False


@needs_display
def test_the_box():
    _app()
    text = "Traceback (most recent call last):\n  ...\nValueError: no such thing\n"
    box = E.make_box(ValueError("no such thing"), text)
    assert box.text() == "Something went wrong in QuantaBench." and "ValueError: no such thing" in box.informativeText()
    assert box.detailedText() == text and box.copy_button.text() == "Copy details"
    box = E.make_box(PermissionError(errno.EACCES, "Permission denied", "/a/table.csv"), text)
    assert "table.csv" in box.text() and not box.informativeText()
