"""The app's log folder and its job log file (2026-11-30).

The Jobs dock shows each job's log, the last 2,000 lines (``gui.job_queue.LOG_LINES``), and before this module
nothing kept it once the window closed. Every line a job logs in the app now also goes to ``jobs.log`` in the app's
log folder, with the time and the job's number and name, in a rotating file: at ``MAX_BYTES`` it moves to
``jobs.log.1`` (and so on, ``BACKUPS`` of them), so the folder stays small however long the app runs.

The log folder (``log_dir``): ``QUANTABENCH_LOG_DIR`` if set (the tests set it), else the platform's per-user log
folder for QuantaBench (``platformdirs.user_log_dir``: ``%LOCALAPPDATA%\\QuantaBench\\Logs`` on Windows,
``~/Library/Logs/QuantaBench`` on macOS, ``~/.local/state/QuantaBench/log`` on Linux). It is this computer's own,
never the synced settings folder. ``quantabench-cli doctor`` prints it, and the User guide's Troubleshooting chapter
points to it.

Unexpected errors in the window go to ``errors.log`` there (``error``; ``gui.error_box``).

Writing never raises: a log folder that cannot be made or written is reported once, through ``problem``, and the
app goes on without the file.
"""

from __future__ import annotations

import logging
import logging.handlers
import os
import threading
from datetime import datetime
from pathlib import Path

APP_NAME = "QuantaBench"
JOB_LOG = "jobs.log"
ERROR_LOG = "errors.log"
MAX_ERRORS = 1_000_000
MAX_BYTES = 5_000_000
BACKUPS = 3
ENV = "QUANTABENCH_LOG_DIR"

_lock = threading.Lock()
_handler: logging.Handler | None = None
_handler_path: Path | None = None
_failed: str = ""


def log_dir() -> Path:
    """The app's log folder on this computer (module docstring); not created here."""
    env = os.environ.get(ENV, "").strip()
    if env:
        return Path(env).expanduser()
    from platformdirs import user_log_dir

    return Path(user_log_dir(APP_NAME, appauthor=False))


def job_log_path() -> Path:
    return log_dir() / JOB_LOG


def _get_handler() -> logging.Handler | None:
    """The rotating handler of ``jobs.log`` (made again when the log folder changed, e.g. between tests)."""
    global _handler, _handler_path, _failed
    path = job_log_path()
    if _handler is not None and _handler_path == path:
        return _handler
    if _handler is not None:
        _handler.close()
        _handler = None
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        _handler = logging.handlers.RotatingFileHandler(path, maxBytes=MAX_BYTES, backupCount=BACKUPS,
                                                        encoding="utf-8", delay=True)
        _handler.setFormatter(logging.Formatter("%(message)s"))
        _handler_path, _failed = path, ""
    except OSError as exc:
        _handler_path, _failed = path, f"{type(exc).__name__}: {exc}"
        return None
    return _handler


def problem() -> str:
    """Why the last write could not go to the file ("" when it did)."""
    return _failed


def job_line(job: str, line: str, when: datetime | None = None) -> bool:
    """Append ``line`` of ``job`` ("#3 Build 12 molecules") to ``jobs.log``: one file line per line of text, each
    with the time and the job. False when the file could not be written (``problem`` says why)."""
    global _failed
    stamp = (when or datetime.now()).strftime("%Y-%m-%d %H:%M:%S")
    text = str(line).replace("\r\n", "\n").replace("\r", "\n")
    with _lock:
        h = _get_handler()
        if h is None:
            return False
        try:
            for part in text.split("\n") or [""]:
                h.emit(logging.LogRecord("quantabench.jobs", logging.INFO, "", 0, f"{stamp} {job}: {part}", None,
                                         None))
            h.flush()
        except Exception as exc:  # noqa: BLE001 - the log file must never stop a job
            _failed = f"{type(exc).__name__}: {exc}"
            return False
    return not _failed


def error(text: str, when: datetime | None = None) -> bool:
    """Append an unexpected error's traceback to ``errors.log``; past ``MAX_ERRORS`` the file moves to ``errors.log.1``. Never raises."""
    stamp = (when or datetime.now()).strftime("%Y-%m-%d %H:%M:%S")
    path = log_dir() / ERROR_LOG
    with _lock:
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            if path.is_file() and path.stat().st_size > MAX_ERRORS:
                os.replace(path, path.with_name(path.name + ".1"))
            with open(path, "a", encoding="utf-8", errors="replace") as fh:
                fh.write(f"{stamp}\n{text.rstrip()}\n\n")
        except OSError:
            return False
    return True


def close() -> None:
    """Close the file (the app's exit; tests)."""
    global _handler, _handler_path
    with _lock:
        if _handler is not None:
            _handler.close()
        _handler, _handler_path = None, None
