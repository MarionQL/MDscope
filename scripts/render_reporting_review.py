#!/usr/bin/env python3
"""Render an isolated saved-data reporting review from one saved statistics generation."""

import argparse
from pathlib import Path

from mdscope.config import load_config
from mdscope.reporting.catalog import COMPOSITIONS, publish_catalog


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("statistics", type=Path, help="Path to project_summary/statistics")
    parser.add_argument("destination", type=Path)
    parser.add_argument("systems", nargs=2, help="System keys; the figure subtracts the first from the second")
    parser.add_argument("--synthetic", action="store_true", help="Mark pages as synthetic fixtures")
    parser.add_argument("--figure", action="append", choices=COMPOSITIONS, required=True,
                        help="Exact composition ID; repeat to select several")
    args = parser.parse_args()
    cfg = load_config(args.config, check_paths=False)
    print(publish_catalog(cfg, args.statistics, args.destination, args.systems, args.figure,
                          synthetic=args.synthetic))


if __name__ == "__main__":
    main()
