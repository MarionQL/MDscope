#!/usr/bin/env python3
"""Render an isolated saved-data reporting review from one saved statistics generation."""

import argparse
from pathlib import Path

from mdscope.config import load_config
from mdscope.reporting.prototype_review import publish_lipid_review, publish_review


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("statistics", type=Path, help="Path to project_summary/statistics")
    parser.add_argument("destination", type=Path)
    parser.add_argument("systems", nargs=2, help="System keys; the figure subtracts the first from the second")
    parser.add_argument("--synthetic", action="store_true", help="Mark pages as synthetic fixtures")
    parser.add_argument("--replicas", action="store_true", help="Include saved replica views")
    compositions = parser.add_mutually_exclusive_group()
    compositions.add_argument("--lipid-atlases", action="store_true", help="Render the saved lipid-contact atlases")
    compositions.add_argument("--dssp-diversity", action="store_true", help="Render saved DSSP diversity and regions")
    compositions.add_argument("--density-profiles", action="store_true", help="Render the density profile composition")
    args = parser.parse_args()
    cfg = load_config(args.config, check_paths=False)
    if args.dssp_diversity:
        if args.replicas:
            parser.error("--replicas is only supported for the three reference prototypes")
        from mdscope.reporting.dssp_diversity_review import publish_diversity_review

        print(publish_diversity_review(cfg, args.statistics, args.destination, args.systems,
                                        synthetic=args.synthetic))
        return
    if args.lipid_atlases:
        if args.replicas:
            parser.error("--replicas is only supported for the three reference prototypes")
        print(publish_lipid_review(cfg, args.statistics, args.destination, args.systems,
                                   synthetic=args.synthetic))
        return
    if args.density_profiles:
        if args.replicas:
            parser.error("--replicas is only supported for the three reference prototypes")
        from mdscope.reporting.density_review import publish_density_review

        print(publish_density_review(cfg, args.statistics, args.destination, args.systems,
                                     synthetic=args.synthetic))
        return
    print(publish_review(cfg, args.statistics, args.destination, args.systems,
                         synthetic=args.synthetic, replica_views=args.replicas))


if __name__ == "__main__":
    main()
