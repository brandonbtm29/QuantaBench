"""The pause of this computer and of every computer in the window (PAUSE-1, ``dist.pause``).

``ComputerPause`` (``win.computer_pause``) looks at the two files every few seconds, so that the window also shows a pause that was set in
a terminal or on another computer. While one holds, the status bar has a button that says so and lifts it. Tools > Pause work, that button
and the Machines dock all go through ``set``. The docks redraw on ``changed``.

It also makes the Jobs dock's own MD runs follow: the queued ones wait (``JobQueue.start_next_md`` asks before it starts one), and with
"now" the run that goes on stops at its next pause point and is resumed when the computer goes on. The window's batches follow through
``control.pause_gate``. After the window is closed nothing resumes that MD run by itself; it has its checkpoint.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping

from PySide6.QtCore import QObject, Qt, QTimer, Signal
from PySide6.QtWidgets import QLabel, QMenu, QToolButton

from ..dist import pause as P
from . import workers

POLL_MS = 5000
PAUSED_COLOUR = "#b7950b"


def _key(st: Mapping) -> tuple:
    return st["paused"], st["mode"], st["scope"], bool(st["computer"]), tuple(sorted(st["at"].items()))


class ComputerPause(QObject):
    changed = Signal(object)            # the new ``pause.state`` of this computer; also after a change to another computer
    said = Signal(str)                  # what a button did, in a sentence or two

    def __init__(self, win):
        super().__init__(win)
        self.win = win
        self.state = P.state()
        self._stopped: list[int] = []   # MD jobs that stopped for the pause (their numbers in the Jobs dock)
        self.button = QToolButton()
        self.button.setObjectName("computer_paused")
        self.button.setStyleSheet(f"color: {PAUSED_COLOUR}; font-weight: bold;")
        self.button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.button.setMenu(QMenu(self.button))
        self.button.menu().aboutToShow.connect(self._fill_button_menu)
        win.statusBar().insertPermanentWidget(0, self.button)
        self.menu = QMenu("Pause work", win)
        self.menu.setObjectName("pause_work")
        self.menu.setToolTipsVisible(True)
        act = win.keymap.action
        self.a_computer = act("tools.pause_computer", "Pause this computer", lambda _c=False: self.set(not self.state["computer"]))
        self.a_computer_now = self.menu.addAction("Pause this computer now", lambda: self.set(True, mode="now"))
        self.a_every = act("tools.pause_every_computer", "Pause every computer", lambda _c=False: self.set(not self.state["every"], every=True))
        self.a_every_now = self.menu.addAction("Pause every computer now", lambda: self.set(True, every=True, mode="now"))
        self.menu.insertAction(self.a_computer_now, self.a_computer)
        self.menu.insertAction(self.a_every_now, self.a_every)
        self.menu.insertSeparator(self.a_every)
        self.menu.addSeparator()
        self.menu.addAction("Show the computers", self.show_machines)
        self._show()
        self.timer = QTimer(self)
        self.timer.setInterval(POLL_MS)
        self.timer.timeout.connect(self.check)
        self.timer.start()

    # ------------------------------------------------------------------ what holds
    def check(self) -> None:
        """Read the pause again."""
        if getattr(self.win, "closed", False):
            self.timer.stop()
            return
        old, self.state = self.state, P.state()
        self._follow_md()
        if _key(old) != _key(self.state):
            self._show()
            self.changed.emit(self.state)

    def _show(self) -> None:
        st = self.state
        self.button.setVisible(st["paused"])
        self.button.setText("Every computer is paused" if st["every"] else "This computer is paused")
        self.button.setToolTip(f"{st['why'][:1].upper()}{st['why'][1:]}: {P.MODE_TEXT[st['mode']]}, and nothing new starts (its worker, its MD "
                               "queue, its campaigns, this window's jobs). Click to go on.")
        finish = "The molecules in progress and the current MD run finish; nothing new starts"
        now = "The molecules in progress and the current MD run stop at their next checkpoint, and go on from there after Resume"
        what = "Its worker, its MD run queue, its campaigns and this window's jobs. "
        self.a_computer.setText("Resume this computer" if st["computer"] else "Pause this computer")
        self.a_computer.setToolTip(what + ("They go on" + (" once every computer may" if st["every"] else "") if st["computer"] else finish))
        self.a_computer_now.setVisible(not (st["computer"] and st["computer"]["mode"] == "now"))
        self.a_computer_now.setToolTip(what + now)
        self.a_every.setText("Resume every computer" if st["every"] else "Pause every computer")
        self.a_every.setToolTip("Every computer that shares this settings folder. " + ("One that is paused by itself stays paused" if st["every"] else
                                finish + ". One that is off or offline follows when it is back"))
        self.a_every_now.setVisible(not (st["every"] and st["every"]["mode"] == "now"))
        self.a_every_now.setToolTip("Every computer that shares this settings folder. " + now)

    def _fill_button_menu(self) -> None:
        m = self.button.menu()
        m.clear()
        if self.state["every"]:
            m.addAction("Resume every computer", lambda: self.set(False, every=True))
        if self.state["computer"]:
            m.addAction("Resume this computer", lambda: self.set(False))
        if self.state["mode"] != "now":
            m.addAction("Stop what is still running, too", lambda: self.set(True, every=bool(self.state["every"]), mode="now"))
        m.addSeparator()
        m.addAction("Show the computers", self.show_machines)

    def show_machines(self) -> None:
        dock = getattr(self.win, "machines_dock", None)
        if dock is not None:
            dock.show()
            dock.raise_()

    # ------------------------------------------------------------------ the buttons
    def set(self, paused: bool, *, every: bool = False, machine: str | None = None, mode: str = "drain", wait: bool = False) -> bool:
        """Pause or resume this computer, ``machine``, or every computer; says what still runs (read off the GUI thread)."""
        whose = "every computer" if every else "this computer" if machine in (None, P.key()) else machine
        try:
            if every:
                P.set_every(paused, mode)
            else:
                P.set_computer(machine, paused, mode)
        except (P.PauseError, OSError) as exc:
            self.say(f"Could not {'pause' if paused else 'resume'} {whose}: {exc}")
            return False
        head = (f"Paused {whose}: {P.MODE_TEXT[mode]}, nothing new starts." if paused else f"Resumed {whose}.")
        st = P.state(machine)
        if not paused and st["paused"]:
            head += (" It stays paused, because every computer is." if st["every"] else
                     " " + ("This computer" if machine in (None, P.key()) else machine) + " stays paused by itself.")
        if paused and (every or machine not in (None, P.key())):
            head += " Other computers follow when the settings folder has synced; one that is off, when it is back."
        self.check()
        self.changed.emit(self.state)               # another computer's pause changes no state here, but its row in Machines
        names = None if every else [machine]

        def done(ov) -> None:
            self.say(" ".join([head, *P.notes_of(ov)]) if paused else head)

        if wait:
            done(P.overview(names))
        else:
            self.said.emit(head)
            workers.start(workers.FunctionWorker(P.overview, names), self.win, done, lambda _msg: self.say(head))
        return True

    def say(self, text: str) -> None:
        self.said.emit(text)
        self.win.log(text)
        self.win.statusBar().showMessage(text, 15000)

    # ------------------------------------------------------------------ the Jobs dock's MD runs
    def _follow_md(self) -> None:
        q = getattr(self.win, "job_queue", None)
        if q is None:
            return
        st, job = self.state, q.md_running
        if st["paused"]:
            if st["mode"] == "now" and job is not None and job.status == "running" and not _others_run(job) and q.pause_md(job.number):
                job.log.append(f"Asked to stop: {st['why']}. It goes on with the computer.")
                self._stopped.append(job.number)
            return
        for n in list(self._stopped):
            job = q.job(n)
            if job is not None and job.active:
                continue                            # it has not reached its pause point yet
            self._stopped.remove(n)
            if job is not None and job.status == "paused":
                q.resume_md(n)
        if q.md_running is None:
            q.start_next_md()


def _others_run(job) -> bool:
    """Whether the run of this MD job belongs to the MD queue or to a campaign, which stop and resume it themselves; the window follows it."""
    from ..dist.campaign import SPEC_FILE
    from ..md import run_queue as Q

    folder = job.output_dir
    if job.md_proc is not None or folder is None:
        return False
    if folder.parent.name == "runs" and (folder.parent.parent / SPEC_FILE).is_file():
        return True
    try:
        state = Q.load_state()
        return any(e.path == folder and Q.is_running(e, state) for e in Q.load().runs)
    except Exception:  # noqa: BLE001 - a queue that cannot be read runs nothing
        return False


class PauseNotice(QLabel):
    """A line at the top of a dock while the computer it shows is paused, with the link that lifts that pause. ``act(fn)``: runs ``fn`` and
    shows the text it returns (a dock's own way to do things off the GUI thread)."""

    def __init__(self, act: Callable[[Callable[[], str]], None], parent=None):
        super().__init__("", parent)
        self._act, self.machine, self.pause = act, None, {}
        self.setObjectName("pause_notice")
        self.setWordWrap(True)
        self.setTextFormat(Qt.TextFormat.RichText)
        self.setStyleSheet(f"color: {PAUSED_COLOUR};")
        self.setVisible(False)
        self.linkActivated.connect(lambda _href: self.lift())

    def show_pause(self, machine: str | None, st: Mapping | None) -> None:
        self.machine, self.pause = machine, dict(st or {})
        on = bool(self.pause.get("paused"))
        if on:
            every = bool(self.pause.get("every"))
            whose = "Every computer" if every else "This computer" if machine in (None, P.key()) else machine
            self.setText(f"{whose} is paused with all its work: molecule jobs, MD queue and campaigns. "
                         f"<a href='resume'>Resume {'every computer' if every else 'it'}</a>")
            self.setToolTip(self.pause["why"])
        self.setVisible(on)

    def lift(self) -> None:
        self._act(lambda: P.lift(self.machine, self.pause))


def install(win) -> None:
    ctl = ComputerPause(win)
    for action in win.menuBar().actions():
        if action.menu() is not None and action.text().replace("&", "") == "Tools":
            action.menu().addSeparator()
            action.menu().addMenu(ctl.menu)
            break
    win.computer_pause = ctl
