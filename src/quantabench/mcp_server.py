"""The Model Context Protocol over stdin and stdout (MCP-1): what lets Claude and other assistants use QuantaBench's tools.

A client starts ``quantabench-cli mcp`` and writes one JSON-RPC message per line to its stdin; the answers go to stdout, one
per line, and everything else to stderr. No package is needed for it. Both kinds of client are served
(https://modelcontextprotocol.io/specification/versioning):

* protocol 2026-07-28: every request names its version in ``_meta``; ``server/discover`` says what the server can do;
* 2024-11-05, 2025-06-18 and 2025-11-25: an ``initialize`` handshake first.

``Server(tools).serve()`` runs until stdin closes. Tools (``mcp_tools``) are called on threads of their own, at most
``MAX_AT_ONCE`` together, so a client can ping or cancel while one works.
"""

from __future__ import annotations

import json
import os
import sys
import threading
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import IO, Any

from . import __version__

MODERN = ("2026-07-28",)
LEGACY = ("2025-11-25", "2025-06-18", "2024-11-05")
META = "io.modelcontextprotocol/"
MAX_AT_ONCE = 3
GRACE_S = 2.0                               # for running calls when stdin closes
LIST_TTL_MS = 3_600_000                     # the tools do not change while the server runs

PARSE_ERROR, INVALID_REQUEST, NO_METHOD, INVALID_PARAMS, INTERNAL = -32700, -32600, -32601, -32602, -32603
UNSUPPORTED_VERSION = -32022


class RpcError(Exception):
    def __init__(self, code: int, message: str, data: Any = None):
        super().__init__(message)
        self.code, self.data = code, data


class ToolError(Exception):
    """What went wrong in a tool, in words the assistant can act on (sent as a result with ``isError``)."""


class ToolCancelled(Exception):
    pass


@dataclass
class ToolResult:
    text: str = ""
    data: Any = None                        # structured content
    png: bytes | None = None


@dataclass
class Call:
    """One running ``tools/call``: a tool checks ``cancelled`` or registers what to stop in ``stop``."""

    cancelled: threading.Event = field(default_factory=threading.Event)
    stop: list = field(default_factory=list)

    def cancel(self) -> None:
        self.cancelled.set()
        for fn in list(self.stop):
            fn()


@dataclass(frozen=True)
class Tool:
    name: str
    title: str
    description: str
    run: Any                                # run(arguments, call) -> ToolResult | str
    properties: Mapping[str, dict] = field(default_factory=dict)
    required: Sequence[str] = ()
    writes: bool = False                    # it starts or changes something
    network: bool = False

    def listing(self) -> dict:
        return {"name": self.name, "title": self.title, "description": self.description,
                "inputSchema": {"type": "object", "properties": dict(self.properties), "additionalProperties": False,
                                **({"required": list(self.required)} if self.required else {})},
                "annotations": {"title": self.title, "readOnlyHint": not self.writes, "destructiveHint": False,
                                "idempotentHint": not self.writes, "openWorldHint": self.network}}


# ------------------------------------------------------------------------------------------------- the arguments
_TYPES = {"string": str, "boolean": bool, "object": dict, "array": (list, tuple)}


def check(value: Any, schema: Mapping, where: str = "") -> list[str]:
    """What is wrong with ``value`` for the few JSON Schema words the tools use; [] when it fits."""
    kind = schema.get("type")
    name = where or "the arguments"
    if kind in ("number", "integer"):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or value != value or abs(value) == float("inf"):
            return [f"{name} must be a number"]
        if kind == "integer" and int(value) != value:
            return [f"{name} must be a whole number"]
        if "minimum" in schema and value < schema["minimum"] or "maximum" in schema and value > schema["maximum"]:
            lo, hi = schema.get("minimum"), schema.get("maximum")
            return [f"{name} must be {f'from {lo} to {hi}' if None not in (lo, hi) else f'at least {lo}' if hi is None else f'at most {hi}'}"]
    elif kind and not isinstance(value, _TYPES[kind]):
        return [f"{name} must be a{'n' if kind in ('object', 'array') else ''} {kind}"]
    if "enum" in schema and value not in schema["enum"]:
        return [f"{name} must be one of {', '.join(map(str, schema['enum']))}"]
    if kind == "string":
        if len(value) > schema.get("maxLength", 4000):
            return [f"{name} is too long"]
        if any(ord(c) < 32 and c not in "\t" for c in value):
            return [f"{name} has a line break or a control character"]
    if kind == "array":
        if len(value) > schema.get("maxItems", 1000) or len(value) < schema.get("minItems", 0):
            return [f"{name} must have {schema.get('minItems', 0)} to {schema.get('maxItems', 1000)} entries"]
        return [e for i, v in enumerate(value) for e in check(v, schema.get("items", {}), f"{name}[{i}]")]
    if kind == "object":
        props = schema.get("properties", {})
        out = [f"{k} is missing" for k in schema.get("required", ()) if k not in value]
        if schema.get("additionalProperties") is False:
            out += [f"{k} is not an argument (there are: {', '.join(props) or 'none'})" for k in value if k not in props]
        return out + [e for k, v in value.items() if k in props for e in check(v, props[k], k)]
    return []


# ------------------------------------------------------------------------------------------------- the server
class Server:
    def __init__(self, tools: Sequence[Tool], *, instructions: str = "", name: str = "quantabench"):
        self.tools = {t.name: t for t in tools}
        self.instructions = instructions
        self.info = {"name": name, "title": "QuantaBench", "version": __version__}
        self.legacy = ""                    # the version an initialize agreed on
        self._out: IO[bytes] | None = None
        self._write = threading.Lock()
        self._calls: dict[Any, Call] = {}
        self._slots = threading.Semaphore(MAX_AT_ONCE)
        self._threads: list[threading.Thread] = []

    # ------------------------------------------------------------------ in and out
    def serve(self, stdin: IO[bytes] | None = None, stdout: IO[bytes] | None = None) -> int:
        if stdout is None:                  # a stray print must not reach the client: stdout becomes stderr
            sys.stdout.flush()
            stdout = os.fdopen(os.dup(1), "wb", buffering=0)
            os.dup2(2, 1)
        self._out = stdout
        try:
            for line in stdin or sys.stdin.buffer:
                if line.strip():
                    self.receive(line)
        except KeyboardInterrupt:
            pass
        finally:                            # stdin is closed: what is nearly done still answers, the rest is stopped
            late = time.monotonic() + GRACE_S
            for t in self._threads:
                t.join(max(0.0, late - time.monotonic()))
            for c in list(self._calls.values()):
                c.cancel()
            for t in self._threads:
                t.join(5.0)
        return 0

    def send(self, message: dict) -> None:
        data = json.dumps(message, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode("utf-8") + b"\n"
        with self._write:
            try:
                self._out.write(data)
                self._out.flush()
            except (OSError, ValueError):   # the client is gone
                pass

    def receive(self, line: bytes) -> None:
        try:
            m = json.loads(line)
        except (ValueError, UnicodeDecodeError):
            self.send(_error(None, RpcError(PARSE_ERROR, "not JSON")))
            return
        if not isinstance(m, dict) or m.get("jsonrpc") != "2.0" or not isinstance(m.get("method"), str):
            self.send(_error(m.get("id") if isinstance(m, dict) else None, RpcError(INVALID_REQUEST, "not a JSON-RPC 2.0 request")))
            return
        params = m.get("params") if isinstance(m.get("params"), dict) else {}
        if "id" not in m:
            if m["method"] == "notifications/cancelled":
                c = self._calls.get(params.get("requestId"))
                if c:
                    c.cancel()
            return
        if m["method"] == "tools/call":
            call = self._calls[m["id"]] = Call()
            t = threading.Thread(target=self._answer, args=(m["id"], m["method"], params, call), daemon=True)
            self._threads = [x for x in self._threads if x.is_alive()] + [t]
            t.start()
        else:
            self._answer(m["id"], m["method"], params, None)

    def _answer(self, ident: Any, method: str, params: dict, call: Call | None) -> None:
        try:
            result = self.handle(method, params, call)
            message = {"jsonrpc": "2.0", "id": ident, "result": result}
        except ToolCancelled:
            message = None
        except RpcError as exc:
            message = _error(ident, exc)
        except Exception as exc:  # noqa: BLE001 - the client gets an answer whatever happens
            print(f"{method}: {type(exc).__name__}: {exc}", file=sys.stderr)
            message = _error(ident, RpcError(INTERNAL, f"{type(exc).__name__}: {exc}"))
        finally:
            if call is not None:
                self._calls.pop(ident, None)
        if message is not None and not (call is not None and call.cancelled.is_set()):
            self.send(message)

    # ------------------------------------------------------------------ the methods
    def handle(self, method: str, params: dict, call: Call | None = None) -> dict:
        if method == "initialize":
            asked = params.get("protocolVersion")
            self.legacy = asked if asked in LEGACY else LEGACY[0]
            return {"protocolVersion": self.legacy, "capabilities": {"tools": {"listChanged": False}}, "serverInfo": self.info,
                    **({"instructions": self.instructions} if self.instructions else {})}
        if method == "ping" and self.legacy:
            return {}
        meta = params.get("_meta") if isinstance(params.get("_meta"), dict) else {}
        version = meta.get(META + "protocolVersion")
        if version is not None and version not in MODERN:
            raise RpcError(UNSUPPORTED_VERSION, "Unsupported protocol version",
                           {"supported": [*MODERN, *LEGACY], "requested": version})
        if version is None and not self.legacy:
            raise RpcError(INVALID_PARAMS, f"name the protocol version in _meta ({', '.join(MODERN)}), or send initialize "
                                           f"first ({', '.join(LEGACY)})")
        modern = version is not None
        if method == "server/discover" and modern:
            out = {"supportedVersions": [*MODERN, *LEGACY], "capabilities": {"tools": {}}, "ttlMs": LIST_TTL_MS,
                   "cacheScope": "private", **({"instructions": self.instructions} if self.instructions else {})}
        elif method == "tools/list":
            out = {"tools": [t.listing() for t in self.tools.values()]}
            if modern:
                out.update(ttlMs=LIST_TTL_MS, cacheScope="private")
        elif method == "tools/call":
            out = self.call(params, call or Call())
        else:
            raise RpcError(NO_METHOD, f"Method not found: {method}")
        if modern:
            out = {"resultType": "complete", **out, "_meta": {META + "serverInfo": self.info}}
        return out

    def call(self, params: dict, call: Call) -> dict:
        tool = self.tools.get(params.get("name"))
        if tool is None:
            raise RpcError(INVALID_PARAMS, f"Unknown tool: {params.get('name')}")
        args = params.get("arguments")
        args = {} if args is None else args
        wrong = check(args, tool.listing()["inputSchema"])
        if wrong:
            return _failed("; ".join(wrong) + ".")
        with self._slots:
            if call.cancelled.is_set():
                raise ToolCancelled
            try:
                r = tool.run(args, call)
            except ToolError as exc:
                return _failed(str(exc))
        r = r if isinstance(r, ToolResult) else ToolResult(str(r))
        content: list[dict] = []
        text = r.text or ("" if r.data is None else json.dumps(r.data, ensure_ascii=False, indent=1))
        if text:
            content.append({"type": "text", "text": text})
        if r.png:
            import base64

            content.append({"type": "image", "data": base64.b64encode(r.png).decode("ascii"), "mimeType": "image/png"})
        out: dict = {"content": content or [{"type": "text", "text": "Done."}], "isError": False}
        if isinstance(r.data, dict):        # the older protocol versions take an object only
            out["structuredContent"] = r.data
        return out


def _failed(text: str) -> dict:
    return {"content": [{"type": "text", "text": text}], "isError": True}


def _error(ident: Any, exc: RpcError) -> dict:
    e: dict = {"code": exc.code, "message": str(exc)}
    if exc.data is not None:
        e["data"] = exc.data
    return {"jsonrpc": "2.0", "id": ident, "error": e}
