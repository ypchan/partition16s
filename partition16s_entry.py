"""Console bootstrap that prevents the .py command alias shadowing the package."""

import sys
from importlib import import_module
from pathlib import Path


def _run(module):
    # Both console scripts live in bin/. Python otherwise finds bin/partition16s.py
    # before the installed partition16s package when importing from either script.
    script_dir = Path(sys.argv[0]).resolve().parent
    original = sys.path[:]
    sys.path[:] = [p for p in original if Path(p or ".").resolve() != script_dir]
    try:
        cli_main = import_module(module).main
    finally:
        sys.path[:] = original
    return cli_main()


def main():
    return _run("partition16s.cli")


def extract_v4():
    return _run("partition16s.extract_v4")
