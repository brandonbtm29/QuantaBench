"""Settings > Machines (SETTINGS-1; Spartan's Preferences > Available Servers and Embedded Server).

The page holds the ``dist`` settings that were only in settings.json: worker addresses typed by hand
(``dist.workers``), where and on which port a worker listens (``dist.worker_bind``, ``worker_port``), the workers'
shared token (``dist.worker_token``, hidden until *Show the token*) and when a grid run treats a silent computer as
away (``dist.away_after_s``, ``away_running_after_s``, ``rejoin_wait_s``). Every computer that uses the same
settings.json shares them, and none is a science setting.

Above them, **Known computers** lists this computer and every other one the settings folder knows: the machine
registry's profiles (``dist.profile``), each worker's status file (``dist.control``) and the addresses typed here. It
shows what is stored (system and devices from the last profile, lanes, run priority, grid split, the last pause a
worker reported, its address, how old the record is) and never asks a worker or probes the hardware. The Machines dock
checks the workers, pauses them and sets each computer's split and budget; Compute sets this computer's lanes and run
priority, and this computer's row follows Compute's fields before OK.
"""

from __future__ import annotations

import secrets
import time
from collections.abc import Callable
from datetime import datetime

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import settings as settings_mod

COLUMNS = ("Computer", "System and devices", "Lanes", "Run priority", "Grid split", "Paused", "Worker address",
           "Last seen")
COL = {name: k for k, name in enumerate(COLUMNS)}
#: (value, label) of Workers > Listen on (``dist.worker_bind``, ``dist.worker.resolve_bind``)
BIND_CHOICES = (("tailscale", "Its Tailscale address (recommended)"),
                ("localhost", "Its own computer only (127.0.0.1)"))
SPLIT_TEXT = {"auto": "Auto (measured speed)", "manual": "Manual weight", "off": "Off (left out of grids)"}


def address_problem(name: str, url: str) -> str:
    """Why a Worker addresses row cannot be saved ("" when it can): a computer name a worker accepts (one folder name)
    and an address ``dist.client.normalize_url`` reads (``100.64.0.10``, ``bench-pc:8765``, ``http://host:8765``)."""
    from ..dist import client

    name, url = name.strip(), url.strip()
    if not name:
        return "no computer name"
    if not client._safe_name(name):                    # noqa: SLF001 - the rule the grid applies to names
        return "a computer name is letters, digits, '.', '_', '+' and '-'"
    if not url:
        return "no address"
    try:
        client.normalize_url(url)
    except ValueError as exc:
        return str(exc)
    return ""


def _age_of(iso: str) -> float | None:
    try:
        when = datetime.fromisoformat(str(iso).replace("Z", "+00:00"))
    except (TypeError, ValueError):
        return None
    if when.tzinfo is None:
        return None
    return max(0.0, time.time() - when.timestamp())


def known_computers(s: settings_mod.Settings, here: str, live: tuple[str, str] | None = None,
                    addresses: dict[str, str] | None = None) -> list[dict[str, str]]:
    """One row per computer the settings folder knows, this one (``here``) first, then by name: the registry's
    profiles, the workers' status files and the typed addresses (``addresses``, default ``s.dist.workers``). Each row
    is {column: text}, with "key", "here" and "tip_<column>" entries. ``live``: this computer's (lane spec, run
    priority) as Compute shows them. Reads files only: no worker is asked, no hardware probed."""
    from ..dist import control, profile
    from ..dist import pause as pause_mod
    from .machines_panel import _hardware

    mk = settings_mod.machine_key
    try:
        profiles = profile.load_profiles()            # newest first
    except Exception:  # noqa: BLE001 - an unreadable registry leaves the rows it can
        profiles = []
    try:
        statuses = control.load_statuses()
    except Exception:  # noqa: BLE001
        statuses = {}
    other = pause_mod.aliases(statuses)              # a worker with a name of its own: the computer it runs on
    by_key: dict = {}
    for p in profiles:
        by_key.setdefault(mk(p.name), p)
    typed = {mk(n): (n, str(u)) for n, u in (s.dist.workers if addresses is None else addresses).items()}
    keys = sorted(set(by_key) | set(statuses) | set(typed) | {here}, key=lambda k: (k != here, k))
    rows = []
    for key in keys:
        p, st, mine = by_key.get(key), statuses.get(key) or {}, key == here
        row: dict[str, str] = {"key": key, "here": "1" if mine else ""}
        name = p.name if p is not None else (typed[key][0] if key in typed else str(st.get("name") or key))
        row["Computer"] = name + ("  (this computer)" if mine else "")
        if p is not None:
            try:
                text, tip = _hardware(p, mine)
                row["System and devices"], row["tip_System and devices"] = text, "\n".join(x for x in (text, tip) if x)
            except Exception as exc:  # noqa: BLE001 - one bad profile never empties the table
                row["System and devices"], row["tip_System and devices"] = "", f"Profile unreadable: {exc}"
        else:
            row["System and devices"] = "no profile yet"
            row["tip_System and devices"] = ("No profile in the machine registry: the Machines dock's Benchmark this "
                                             "computer, or the computer's first worker start, writes one.")
        lanes, level = live if (mine and live) else (s.lanes_for(key), s.priority_for(key))
        row["Lanes"], row["Run priority"] = lanes, level
        mc = s.machine_control_for(key)
        row["Grid split"] = (f"Manual weight {mc['weight']:g}" if mc["split"] == "manual"
                             else SPLIT_TEXT.get(mc["split"], mc["split"]))
        over = pause_mod.state(None if other.get(key, key) == here else other.get(key, key), key)
        if over["paused"]:
            row["Paused"] = f"yes ({over['mode']}), " + ("every computer" if over["every"] else "all its work")
            row["tip_Paused"] = over["why"]
        elif mine:
            pause = control.read_pause()
            row["Paused"] = (f"yes ({pause['mode']})" + (", on battery" if pause["reason"] == "battery" else "")
                             if pause["paused"] else "no")
            row["tip_Paused"] = "This computer's pause file (its worker, a grid's local share and the window follow it)"
        elif st:
            row["Paused"] = "yes (last said)" if st.get("own_paused", st.get("paused")) else "no (last said)"      # no computer's pause holds now
            row["tip_Paused"] = f"What its worker last wrote in its status file ({str(st.get('updated', ''))[:19]})"
        else:
            row["Paused"] = ""
            row["tip_Paused"] = "No status file: its worker has not run since status files came in (DIST-7)"
        if key in typed:
            row["Worker address"] = f"{typed[key][1]} (typed below)"
        else:
            row["Worker address"] = (p.address if p is not None and p.address else "none")
        row["tip_Worker address"] = ("An address typed under Worker addresses wins over the one its worker wrote "
                                     "into the registry." if key in typed else
                                     "Written into the registry by its worker when it starts; none: no worker has run "
                                     "there.")
        ages = [a for a in (profile.profile_age_s(p) if p is not None else None, _age_of(st.get("updated", "")))
                if a is not None]
        row["Last seen"] = profile.format_age(min(ages)) if ages else ""
        row["tip_Last seen"] = "The newer of its profile and its status file" + (
            f" (profile {p.updated[:19]})" if p is not None and p.updated else "")
        rows.append(row)
    return rows


class MachinesPage(QWidget):
    """The Machines page of the Settings dialog (module docstring). ``live`` returns this computer's (lane spec, run
    priority) as the Compute page shows them."""

    def __init__(self, s: settings_mod.Settings, live: Callable[[], tuple[str, str]] | None = None, parent=None):
        super().__init__(parent)
        self.s = s
        self._live = live
        d = s.dist
        lay = QVBoxLayout(self)

        box = QGroupBox("Known computers")
        bl = QVBoxLayout(box)
        note = QLabel("From the machine registry and each worker's status file in the settings folder; nothing here "
                      "asks a worker. View > Machines checks the workers, pauses them and sets each computer's split "
                      "and budget, and Compute sets this computer's lanes and run priority.")
        note.setWordWrap(True)
        note.setStyleSheet("color: gray;")
        bl.addWidget(note)
        self.computers = QTableWidget(0, len(COLUMNS))
        self.computers.setObjectName("machines_known")
        self.computers.setHorizontalHeaderLabels(COLUMNS)
        self.computers.verticalHeader().setVisible(False)
        self.computers.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.computers.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.computers.setToolTip("Every computer the settings folder knows, this one first, as last stored: its "
                                  "profile's system and devices, lanes, run priority, grid split, the last pause it "
                                  "reported, its worker's address and how old its record is. Read only.")
        head = self.computers.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(COL["System and devices"], QHeaderView.ResizeMode.Interactive)
        self.computers.setColumnWidth(COL["System and devices"], 300)       # the whole text in its tooltip
        self.computers.setWordWrap(False)
        head.setStretchLastSection(True)
        bl.addWidget(self.computers, 1)
        lay.addWidget(box, 1)

        abox = QGroupBox("Worker addresses")
        al = QVBoxLayout(abox)
        self.addresses = QTableWidget(0, 2)
        self.addresses.setObjectName("machines_addresses")
        self.addresses.setHorizontalHeaderLabels(["Computer", "Address"])
        self.addresses.verticalHeader().setVisible(False)
        self.addresses.horizontalHeader().setStretchLastSection(True)
        self.addresses.setColumnWidth(0, 170)
        self.addresses.setMaximumHeight(130)
        self.addresses.setToolTip("Addresses for computers the machine registry has none for, or to reach one at "
                                  "another address: a computer name and an address such as 100.64.0.10, "
                                  "bench-pc:8765 or http://bench-pc:8765 (the port defaults to 8765). A worker writes "
                                  "its own address into the registry when it starts, so most computers need none. A "
                                  "row that is not a name and an address turns red and is not saved.")
        self._fill_addresses(d.workers)
        self.addresses.itemChanged.connect(self._address_edited)
        al.addWidget(self.addresses)
        row = QHBoxLayout()
        row.addStretch(1)
        for text, fn in (("Add", self._add_address), ("Remove", self._remove_address)):
            btn = QPushButton(text)
            btn.clicked.connect(fn)
            row.addWidget(btn)
        al.addLayout(row)
        lay.addWidget(abox)
        self._addresses_at_start = self._address_rows()

        wbox = QGroupBox("Workers")
        wf = QFormLayout(wbox)
        self.bind = QComboBox()
        self.bind.setObjectName("worker_bind")
        for value, label in BIND_CHOICES:
            self.bind.addItem(label, value)
        bind = (d.worker_bind or "tailscale").strip()
        if self.bind.findData(bind) < 0:          # an address typed into settings.json (or `worker --bind`) stays
            self.bind.addItem(f"The address {bind}", bind)
        self.bind.setCurrentIndex(max(0, self.bind.findData(bind)))
        self.bind.setToolTip("Where a worker listens. Its Tailscale address: only the computers of your tailnet "
                             "reach it, and Tailscale encrypts the traffic. Its own computer only: nothing else "
                             "reaches it. One worker elsewhere: quantabench-cli worker --bind ADDRESS. A worker reads "
                             "this when it starts.")
        wf.addRow("Listen on", self.bind)
        self.port = QSpinBox()
        self.port.setObjectName("worker_port")
        self.port.setRange(1, 65535)
        self.port.setValue(int(d.worker_port or 8765))
        self.port.setMaximumWidth(140)
        self.port.setToolTip("The port a worker listens on; it writes its address with this port into the registry. "
                             "A worker reads it when it starts. Windows' firewall rule for the worker names the port "
                             "(8765 in the setup steps): change the rule with it.")
        wf.addRow("Port", self.port)
        self._token_at_start = d.worker_token or ""
        self.token = QLineEdit(self._token_at_start)
        self.token.setObjectName("worker_token")
        self.token.setReadOnly(True)
        self.token.setEchoMode(QLineEdit.EchoMode.Password)
        self.token.setPlaceholderText("none yet: the first worker start makes one")
        self.token.setToolTip("The workers' shared secret: every request to a worker carries it, and a worker refuses "
                              "any other. Hidden until Show the token. Keep it to yourself: not in an issue, a chat "
                              "or a screenshot.")
        self.show_token = QCheckBox("Show the token")
        self.show_token.setToolTip("Shows the token in the box beside it while this dialog is open")
        self.show_token.toggled.connect(self._show_token)
        new = QPushButton("New token...")
        new.setToolTip("Makes a new random token (asks first). Every worker must be restarted once settings.json has "
                       "synced to its computer; until then they refuse this computer's requests.")
        new.clicked.connect(lambda: self.new_token())
        self.new_token_btn = new
        trow = QHBoxLayout()
        trow.addWidget(self.token, 1)
        trow.addWidget(self.show_token)
        trow.addWidget(new)
        wf.addRow("Shared token", trow)
        lay.addWidget(wbox)

        gbox = QGroupBox("When a computer stops answering (grid runs)")
        gf = QFormLayout(gbox)
        self.away_after = self._seconds(d.away_after_s, 10, "A computer whose worker has not answered for this long is "
                                        "away: its molecules that have not started go to the other computers.")
        gf.addRow("Away after", self.away_after)
        self.away_running = self._seconds(d.away_running_after_s, 10, "After this long away, the molecules it was "
                                          "running go to the other computers too. Never shorter than Away after.")
        gf.addRow("Its running molecules move after", self.away_running)
        self.rejoin_wait = self._seconds(d.rejoin_wait_s, 0, "A worker that wakes up holds its next molecules for up "
                                         "to this long, until its grid run has said which of them are still its own.")
        gf.addRow("A waking worker waits up to", self.rejoin_wait)
        self.away_after.valueChanged.connect(lambda v: self.away_running.setMinimum(v))
        self.away_running.setMinimum(self.away_after.value())
        lay.addWidget(gbox)
        self.refresh()

    @staticmethod
    def _seconds(value: float, low: float, tip: str) -> QDoubleSpinBox:
        spin = QDoubleSpinBox()
        spin.setRange(low, 86400.0)
        spin.setDecimals(0)
        spin.setSingleStep(30.0)
        spin.setSuffix(" s")
        spin.setValue(float(value))
        spin.setMaximumWidth(140)
        spin.setToolTip(tip)
        return spin

    # ------------------------------------------------------------------ known computers
    def refresh(self) -> None:
        """Re-read the registry and the status files (a few small JSON files) into Known computers."""
        here = settings_mod.this_machine()
        live = None
        if self._live is not None:
            try:
                live = self._live()
            except Exception:  # noqa: BLE001 - only a label: the stored values instead
                live = None
        rows = known_computers(self.s, here, live, self.worker_addresses())
        self.computers.setRowCount(len(rows))
        for r, row in enumerate(rows):
            for c, name in enumerate(COLUMNS):
                item = QTableWidgetItem(row.get(name, ""))
                tip = row.get(f"tip_{name}", "")
                if tip:
                    item.setToolTip(tip)
                if row["here"] and name == "Computer":
                    font = item.font()
                    font.setBold(True)
                    item.setFont(font)
                self.computers.setItem(r, c, item)

    def computer_rows(self) -> list[dict[str, str]]:
        """Known computers as shown: one {column: text} per row."""
        return [{name: (self.computers.item(r, c).text() if self.computers.item(r, c) else "")
                 for c, name in enumerate(COLUMNS)} for r in range(self.computers.rowCount())]

    # ------------------------------------------------------------------ worker addresses
    def _fill_addresses(self, table: dict) -> None:
        self.addresses.blockSignals(True)
        try:
            self.addresses.setRowCount(0)
            for name, url in (table or {}).items():
                self._append_address(str(name), str(url))
        finally:
            self.addresses.blockSignals(False)
        for r in range(self.addresses.rowCount()):
            self._mark_address(r)

    def _append_address(self, name: str, url: str) -> int:
        r = self.addresses.rowCount()
        self.addresses.insertRow(r)
        self.addresses.setItem(r, 0, QTableWidgetItem(name))
        self.addresses.setItem(r, 1, QTableWidgetItem(url))
        return r

    def _address_rows(self) -> list[tuple[str, str]]:
        return [tuple(self.addresses.item(r, c).text().strip() if self.addresses.item(r, c) else "" for c in (0, 1))
                for r in range(self.addresses.rowCount())]

    def _row_problem(self, r: int) -> str:
        rows = self._address_rows()
        name, url = rows[r]
        if not name and not url:
            return ""
        why = address_problem(name, url)
        if not why:
            key = settings_mod.machine_key(name)
            first = next(i for i, (n, u) in enumerate(rows) if settings_mod.machine_key(n) == key
                         and not address_problem(n, u))     # the first row of that computer that can be saved
            if first != r:
                why = f"the same computer as row {first + 1}"
        return why

    def _mark_address(self, r: int) -> None:
        """A row that is not a computer name and an address is red, with the reason: it is not saved."""
        why = self._row_problem(r)
        color = Qt.GlobalColor.red if why else self.addresses.palette().text().color()
        self.addresses.blockSignals(True)
        try:
            for c in (0, 1):
                item = self.addresses.item(r, c)
                if item is not None:
                    item.setForeground(color)
                    item.setToolTip(f"{why}: not saved" if why else item.text())
        finally:
            self.addresses.blockSignals(False)

    def _address_edited(self, _item) -> None:
        for r in range(self.addresses.rowCount()):     # a name typed in one row can make another a duplicate
            self._mark_address(r)

    def _add_address(self) -> None:
        self.addresses.blockSignals(True)
        try:
            r = self._append_address("", "")
        finally:
            self.addresses.blockSignals(False)
        self.addresses.setCurrentCell(r, 0)
        self.addresses.editItem(self.addresses.item(r, 0))

    def _remove_address(self) -> None:
        for r in sorted({i.row() for i in self.addresses.selectedIndexes()}, reverse=True):
            self.addresses.removeRow(r)
        self._address_edited(None)

    def worker_addresses(self) -> dict[str, str]:
        """The table's addresses as ``settings.dist.workers`` keeps them: {computer name: address} of the rows that
        can be saved, as typed."""
        out: dict[str, str] = {}
        for r, (name, url) in enumerate(self._address_rows()):
            if name and url and not self._row_problem(r):
                out[name] = url
        return out

    # ------------------------------------------------------------------ the token
    def _show_token(self, on: bool) -> None:
        self.token.setEchoMode(QLineEdit.EchoMode.Normal if on else QLineEdit.EchoMode.Password)

    def new_token(self, ask: bool = True) -> bool:
        """Put a new random token in the box (saved on OK); ``ask``: confirm first. True when it did."""
        if ask:
            answer = QMessageBox.question(
                self, "New worker token",
                "Make a new worker token?\n\nEach worker reads the token when it starts: restart every worker once "
                "settings.json has synced to its computer. Until then they refuse this computer's requests, and a "
                "grid run that follows them loses them.\n\nThe new token is saved when you press OK.")
            if answer != QMessageBox.StandardButton.Yes:
                return False
        self.token.setText(secrets.token_urlsafe(32))
        return True

    # ------------------------------------------------------------------ result
    def bind_value(self) -> str:
        return str(self.bind.currentData() or "tailscale")

    def apply_to(self, s: settings_mod.Settings) -> None:
        """Write the page's values into ``s.dist`` (shared values: no per-computer entry, nothing stamped). The worker
        addresses and the token are written only when they changed here, so a value another computer saved meanwhile
        stands (``settings.save`` merges key by key)."""
        d = s.dist
        if self._address_rows() != self._addresses_at_start:
            d.workers = self.worker_addresses()
        d.worker_bind = self.bind_value()
        d.worker_port = int(self.port.value())
        token = self.token.text().strip()
        if token != self._token_at_start:
            d.worker_token = token
        d.away_after_s = float(self.away_after.value())
        d.away_running_after_s = float(max(self.away_running.value(), self.away_after.value()))
        d.rejoin_wait_s = float(self.rejoin_wait.value())
