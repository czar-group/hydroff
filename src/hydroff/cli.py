"""Command line: hydroff CONFIG.toml [-o OUTPUT.json] [--workers N]."""

from __future__ import annotations

import argparse

from . import __version__
from .config import run_file


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="hydroff", description=__doc__)
    parser.add_argument("config", help="TOML configuration file")
    parser.add_argument("-o", "--output", help="JSON output path (default: [run] output or CONFIG.json)")
    parser.add_argument("--workers", type=int, help="worker processes (overrides [run] workers)")
    parser.add_argument("--version", action="version", version=f"hydroff {__version__}")
    args = parser.parse_args(argv)
    out = run_file(args.config, args.output, args.workers)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
