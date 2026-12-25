"""Links to papers by their DOI. A DOI may hold any printable character: Wiley's older ones have brackets, angle brackets, colons and
semicolons (``10.1002/(SICI)1096-987X(199905)20:7<720::AID-JCC7>3.0.CO;2-X``). Put into a link as it is, such a DOI is cut at the first
bracket by whatever turns the text into a link. So the link gets the DOI percent-encoded, and the reader the DOI as it is printed."""

from __future__ import annotations

import re
import urllib.parse

RESOLVER = "https://doi.org/"


def url(doi: str) -> str:
    """The address that resolves ``doi``, with everything but letters, digits, ``-._~`` and ``/`` percent-encoded."""
    return RESOLVER + urllib.parse.quote(doi.strip(), safe="/")


def is_plain(doi: str) -> bool:
    """Whether the DOI can stand in an address as it is."""
    return url(doi) == RESOLVER + doi.strip()


def text(doi: str) -> str:
    """For plain text: the address alone when it shows the DOI as it is, else the DOI and the address that works."""
    return url(doi) if is_plain(doi) else f"doi:{doi.strip()} ({url(doi)})"


def markdown(doi: str) -> str:
    """A Markdown link that shows the DOI as it is printed and leads to the encoded address."""
    shown = re.sub(r"([\\*_<>\[\]`])", r"\\\1", doi.strip())
    return f"[doi:{shown}]({url(doi)})"
