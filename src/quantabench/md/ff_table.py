"""The general OPLS-AA table of ``oplsaa-any`` (FF-PIPE): foyer's ``oplsaa.xml``, fetched on first use.

The file is not part of QuantaBench. foyer publishes it under the MIT licence, but its atom types and numbers match GROMACS' OPLS-AA files, which
are LGPL, so QuantaBench leaves the distribution to foyer: ``load`` downloads the file once (0.4 MB, the pinned commit ``md.oplsaa.FOYER_COMMIT``),
checks its SHA-256 and keeps it on this computer (``path``). A computer without internet gets it with ``quantabench-cli ff table --file oplsaa.xml``.

``read`` keeps the atom types that have a bond class (name, class, element, mass, description, the DOI foyer gives, charge, σ in nm, ε in kJ/mol)
and every bond, angle and Ryckaert-Bellemans torsion, by class, in the file's own units (nm, kJ/mol, rad). Nothing is converted or rounded.
"""

from __future__ import annotations

import hashlib
import threading
import xml.etree.ElementTree as ET
from collections.abc import Callable
from pathlib import Path

from ..chem.pubchem import USER_AGENT, Transport, default_cache_path, urllib_transport
from . import oplsaa as O

URL = f"https://raw.githubusercontent.com/mosdef-hub/foyer/{O.FOYER_COMMIT}/foyer/forcefields/xml/oplsaa.xml"
SITE = "https://github.com/mosdef-hub/foyer"
LICENSE = "MIT, Copyright (c) 2015 Vanderbilt University"
SOURCE = f"foyer foyer/forcefields/xml/oplsaa.xml, commit {O.FOYER_COMMIT}"
_LOCK = threading.Lock()


class TableError(ValueError):
    """The table is not on this computer and cannot be had, or a file is not the one."""


def path() -> Path:
    """Where this computer keeps the file."""
    return default_cache_path().parent.parent / "foyer" / f"{O.FOYER_COMMIT[:8]}-oplsaa.xml"


def check(raw: bytes, what: str) -> bytes:
    sha = hashlib.sha256(raw).hexdigest()
    if sha != O.FOYER_SHA256:
        raise TableError(f"{what} is not foyer's oplsaa.xml of commit {O.FOYER_COMMIT[:10]} (SHA-256 {sha[:12]}..., expected {O.FOYER_SHA256[:12]}...)")
    return raw


def put(raw: bytes) -> Path:
    """Keep the file's bytes, checked, on this computer."""
    to = path()
    check(raw, "this file")
    to.parent.mkdir(parents=True, exist_ok=True)
    part = to.with_suffix(".part")
    part.write_bytes(raw)
    part.replace(to)
    return to


def _fetch(transport: Transport) -> bytes:
    by_hand = f"Get {URL} on another computer and give it to QuantaBench with: quantabench-cli ff table --file oplsaa.xml"
    try:
        resp = transport("GET", URL, None, {"User-Agent": USER_AGENT}, 60.0)
    except OSError as exc:
        raise TableError(f"oplsaa-any needs foyer's OPLS-AA table once, and it cannot be reached ({exc}). {by_hand}") from exc
    if resp.status != 200 or not resp.body:
        raise TableError(f"oplsaa-any needs foyer's OPLS-AA table once, and it cannot be fetched (HTTP {resp.status}). {by_hand}")
    return check(resp.body, "the file from GitHub")


def load(*, offline: bool = False, transport: Transport | None = None, log: Callable[[str], None] | None = None) -> bytes:
    """The file, from this computer or, the first time, from GitHub. ``TableError`` when it is not here and cannot be had."""
    with _LOCK:
        p = path()
        if p.is_file():
            try:
                return check(p.read_bytes(), str(p))
            except TableError:
                if offline:
                    raise
        elif offline:
            raise TableError("foyer's OPLS-AA table has not been fetched to this computer yet (quantabench-cli ff table)")
        if log is not None:
            log(f"Fetching foyer's OPLS-AA table from {SITE} (0.4 MB, once; {LICENSE})")
        raw = _fetch(transport or urllib_transport)
        put(raw)
        return raw


def read(raw: bytes) -> dict:
    """``types`` (name -> class, element, mass, charge, sigma, epsilon, description, DOI), ``bonds``, ``angles`` and ``propers`` of the file."""
    root = ET.fromstring(raw)  # noqa: S314 - a pinned file, checked by its hash
    nb = {a.get("type"): a for a in root.find("NonbondedForce")}
    types = {}
    for t in root.find("AtomTypes"):
        name, cls = t.get("name"), t.get("class")
        if cls == name or not t.get("element"):                  # no bond class: no bonded terms could be looked up
            continue
        a = nb[name]
        types[name] = [cls, t.get("element"), float(t.get("mass")), float(a.get("charge")), float(a.get("sigma")),
                       float(a.get("epsilon")), t.get("desc") or "", t.get("doi") or ""]
    bonds = [[b.get("class1"), b.get("class2"), float(b.get("length")), float(b.get("k"))] for b in root.find("HarmonicBondForce")]
    angles = [[a.get("class1"), a.get("class2"), a.get("class3"), float(a.get("angle")), float(a.get("k"))]
              for a in root.find("HarmonicAngleForce")]
    propers = [[p.get("class1"), p.get("class2"), p.get("class3"), p.get("class4"), *(float(p.get(f"c{i}")) for i in range(6))]
               for p in root.find("RBTorsionForce")]
    return {"source": SOURCE, "types": types, "bonds": bonds, "angles": angles, "propers": propers}
