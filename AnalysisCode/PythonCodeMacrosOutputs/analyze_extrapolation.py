#!/usr/bin/env python3
#----------------------------------------------------------------------------------
# Master postprocessing driver. Validates the three extrapolation programs, then writes each
# program's reports with its own script. Uses subprocess argument lists: input
# filenames are never interpreted as shell commands. Original ROOT data stay read-only.
#----------------------------------------------------------------------------------
import argparse
import json
from pathlib import Path
import subprocess
import sys
from check_extrapolation_output import check, program
from extrapolation_plots import write_pdfs, format_foil_terminal


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("Outputs"))
    plot_options = parser.add_mutually_exclusive_group()
    plot_options.add_argument("--plots", action="store_true", help="Create PDFs (default; retained for command compatibility)")
    plot_options.add_argument("--no-plots", action="store_true", help="Write tables/checks only")
    args = parser.parse_args()
    if args.output_dir.exists() and any(args.output_dir.iterdir()):
        parser.error("Choose an empty report directory; existing results are preserved")
    check(str(args.input))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    def run(relative, *options):
        subprocess.run([sys.executable, str(program(relative)), str(args.input), *map(str, options)], check=True)
    run("ProductionFoilTruthRecoMatch/analyze_production_foil_match.py",
        "--json", args.output_dir / "foil.json", "--tracks-csv", args.output_dir / "foil_tracks.csv")
    length_options = ["--json", args.output_dir / "length.json", "--csv", args.output_dir / "length_regions.csv"]
    run("TrajectoryLengthCompare/analyze_trajectory_length.py", *length_options)
    if not args.no_plots:
        foil_terminal = format_foil_terminal(json.loads((args.output_dir / "foil.json").read_text()))
        print(foil_terminal, end="")
        write_pdfs(args.input, args.output_dir, foil_terminal=foil_terminal)
    print(f"Reports saved in {args.output_dir}; timing report is printed by its standalone checker.")


if __name__ == "__main__": main()

