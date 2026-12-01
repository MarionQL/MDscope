#!/usr/bin/env python3
"""Render the isolated #321 review from one saved statistics generation."""

import argparse
from pathlib import Path

from mdscope.config import load_config
from mdscope.reporting.prototype_review import publish_review


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("statistics", type=Path, help="Path to project_summary/statistics")
    parser.add_argument("destination", type=Path)
    parser.add_argument("systems", nargs=2, help="System keys; the figure subtracts the first from the second")
    parser.add_argument("--synthetic", action="store_true", help="Mark pages as synthetic fixtures")
    parser.add_argument("--replicas", action="store_true", help="Include saved replica views")
    args = parser.parse_args()
    cfg = load_config(args.config, check_paths=False)
    print(publish_review(cfg, args.statistics, args.destination, args.systems,
                         synthetic=args.synthetic, replica_views=args.replicas))


if __name__ == "__main__":
    main()
