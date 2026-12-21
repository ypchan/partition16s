"""Console bootstrap that prevents the .py command alias shadowing the package."""

import sys
from importlib import import_module
from pathlib import Path


def main():
    # Both console scripts live in bin/. Python otherwise finds bin/partition16s.py
    # before the installed partition16s package when importing from either script.
    script_dir = Path(sys.argv[0]).resolve().parent
    original = sys.path[:]
    sys.path[:] = [p for p in original if Path(p or ".").resolve() != script_dir]
    try:
        cli_main = import_module("partition16s.cli").main
    finally:
        sys.path[:] = original
    name = Path(sys.argv[0]).name
    prog = name if name in ("extract16s", "extractv4", "extract-v4") else "partition16s"
    return cli_main(prog=prog)
