"""``quantabench-cli mcp``: QuantaBench's tools for Claude and other assistants that speak the Model Context Protocol (MCP-1).

    quantabench-cli mcp --config                 # what to put in the assistant's settings
    quantabench-cli mcp                          # what the assistant starts: it talks over stdin and stdout
    quantabench-cli mcp --read-only              # without the tools that start or write something
"""

from __future__ import annotations

import json
import sys


def register(sub) -> None:
    p = sub.add_parser("mcp", help="let Claude or another assistant use QuantaBench (a Model Context Protocol server)",
                       description="A server of the Model Context Protocol over stdin and stdout. The assistant starts it; --config "
                                   "prints what to put in its settings. Its tools read the guides, measured values and the runs in "
                                   "the output folder, and start builds and MD runs there; they reach no other folder unless "
                                   "--folder names it, and delete nothing.")
    p.add_argument("--config", action="store_true", help="print the settings for Claude Desktop and Claude Code, and stop")
    p.add_argument("--read-only", action="store_true", help="leave out the tools that start or write something")
    p.add_argument("--folder", action="append", default=[], metavar="DIR",
                   help="another folder with runs the tools may use, beside the output folder; may be repeated")
    p.add_argument("--list", action="store_true", help="list the tools, and stop")
    p.set_defaults(func=run)


def command(args) -> list[str]:
    argv = [sys.executable, "-m", "quantabench.cli", "mcp"]
    if args.read_only:
        argv.append("--read-only")
    return argv + [f"--folder={f}" for f in args.folder]


def run(args) -> int:
    import shlex
    import subprocess

    from . import mcp_server, mcp_tools
    from . import settings as settings_mod

    if args.config:
        cmd = command(args)
        print("Claude Desktop: Settings > Developer > Edit Config, then add to claude_desktop_config.json and restart it:\n")
        print(json.dumps({"mcpServers": {"quantabench": {"command": cmd[0], "args": cmd[1:]}}}, indent=2, ensure_ascii=False))
        line = subprocess.list2cmdline(cmd) if sys.platform == "win32" else shlex.join(cmd)
        print(f"\nClaude Code:\n\nclaude mcp add quantabench -- {line}")
        return 0
    desk = mcp_tools.Desk(settings_mod.load().output_path(), args.folder)
    tools = mcp_tools.tools(desk, args.read_only)
    if args.list:
        for t in tools:
            print(f"{t.name:<24} {'starts or writes  ' if t.writes else ''}{t.description}")
        return 0
    return mcp_server.Server(tools, instructions=mcp_tools.INSTRUCTIONS).serve()
