"""What happens when something in the window fails unexpectedly: the error goes to ``errors.log`` in the app's log folder
(``app_log``), to the terminal when there is one, and to one message box that says it in a sentence with the details a click away.

``install()`` puts it in ``sys.excepthook`` and ``threading.excepthook``. Three things the plain hook got wrong:

- Started from the Start menu, the app has no terminal and ``sys.__stderr__`` is None, so writing there failed and the error stayed
  invisible.
- An error in something that repeats (a timer, a redraw) opened a box on top of the box, without end. Here one box is open at a time, and the
  same error opens a box again only after ``QUIET_S`` seconds.
- A table that is open in Excel cannot be written, which is no bug of the app: ``file_trouble`` says what to do instead of a traceback.

An error on another thread is only written down: a message box may be made by the GUI thread alone.
"""

from __future__ import annotations

import errno
import sys
import threading
import time
import traceback
from pathlib import Path

from .. import app_log

QUIET_S = 60.0
_open = False
_shown: dict[str, float] = {}


def file_trouble(exc: BaseException) -> str:
    """A sentence for a file that cannot be read or written, "" for every other error."""
    if not isinstance(exc, OSError) or not isinstance(exc.filename, str | bytes | Path) or not exc.filename:
        return ""
    name = Path(exc.filename.decode(errors="replace") if isinstance(exc.filename, bytes) else exc.filename).name or str(exc.filename)
    if isinstance(exc, PermissionError):
        return f"{name} cannot be opened or written. If another program has it open, such as Excel, close it there and try again."
    if isinstance(exc, FileNotFoundError):
        return f"{name} is not there, or its folder is not."
    if exc.errno == errno.ENOSPC:
        return f"{name} cannot be written: the disk is full."
    return f"{name}: {exc.strerror or type(exc).__name__}."


def _where(exc: BaseException) -> str:
    """The kind of error and the line it came from, by which the same error is known again."""
    last = traceback.extract_tb(exc.__traceback__)[-1:]
    return f"{type(exc).__name__} {last[0].filename}:{last[0].lineno}" if last else type(exc).__name__


def write_down(text: str) -> None:
    app_log.error(text)
    if sys.__stderr__ is not None:
        try:
            sys.__stderr__.write(text)
        except (OSError, ValueError):                        # a terminal that is gone
            pass


def hook(exc_type, exc, tb) -> None:
    global _open
    if exc is None:
        exc = exc_type()
    if issubclass(exc_type, KeyboardInterrupt):
        sys.__excepthook__(exc_type, exc, tb)
        return
    text = "".join(traceback.format_exception(exc_type, exc, tb))
    write_down(text)
    now, key = time.monotonic(), _where(exc)
    if _open or threading.current_thread() is not threading.main_thread() or now - _shown.get(key, -QUIET_S) < QUIET_S:
        return
    _open = True
    try:
        show(exc, text)
    finally:
        _open = False
        _shown[key] = time.monotonic()


def show(exc: BaseException, text: str) -> None:
    box = make_box(exc, text)
    box.exec()
    if box.clickedButton() is box.copy_button:
        from PySide6.QtWidgets import QApplication

        QApplication.clipboard().setText(text)


def make_box(exc: BaseException, text: str):
    from PySide6.QtWidgets import QApplication, QMessageBox

    plain = file_trouble(exc)
    box = QMessageBox(QApplication.activeWindow())
    box.setObjectName("errorBox")
    box.setWindowTitle("QuantaBench")
    box.setIcon(QMessageBox.Icon.Warning if plain else QMessageBox.Icon.Critical)
    last = text.strip().splitlines()[-1]
    box.setText(plain or "Something went wrong in QuantaBench.")
    if not plain:
        box.setInformativeText(f"{last[:400]}\n\nThe details are in {app_log.ERROR_LOG} in the app's log folder. If it happens again, please "
                               "send them with a line on what you did.")
    box.setDetailedText(text[-20000:])
    box.copy_button = box.addButton("Copy details", QMessageBox.ButtonRole.ActionRole)
    box.setDefaultButton(box.addButton(QMessageBox.StandardButton.Close))
    return box


def install() -> None:
    sys.excepthook = hook
    threading.excepthook = lambda a: None if a.exc_type is SystemExit else write_down(
        "".join(traceback.format_exception(a.exc_type, a.exc_value, a.exc_traceback)))
