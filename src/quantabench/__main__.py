"""``python -m quantabench`` opens the GUI; ``python -m quantabench <command>`` runs the CLI."""

import sys


def main() -> int:
    if len(sys.argv) > 1:
        from .cli import main as cli_main
        from .cli import run_quietly, safe_console_streams

        safe_console_streams()          # as quantabench-cli: σ or Å never fails on a cp1252 stdout (md run's log lines)
        return run_quietly(cli_main)
    from .gui.app import main as gui_main

    return gui_main()


if __name__ == "__main__":
    code = main()
    from .resources import hard_exit_if_needed

    hard_exit_if_needed(code)          # AMD's Windows ROCm runtime can hang at shutdown
    raise SystemExit(code)
