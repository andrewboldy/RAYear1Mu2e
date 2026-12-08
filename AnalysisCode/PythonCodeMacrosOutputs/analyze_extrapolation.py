#!/usr/bin/env python3
#----------------------------------------------------------------------------------
# Master postprocessing driver. Validates all four programs, then writes each
# program's reports with its own script. Uses subprocess argument lists: input
# filenames are never interpreted as shell commands. Original ROOT data stay read-only.
#----------------------------------------------------------------------------------
import argparse
from pathlib import Path
import subprocess
import sys
from check_extrapolation_output import check, program


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--plots", action="store_true", help="Also create length and broad-comparison PDFs")
    args = parser.parse_args()
    if args.output_dir.exists(): parser.error("Choose a new report directory; existing results are preserved")
    check(str(args.input))
    args.output_dir.mkdir(parents=True)
    def run(relative, *options):
        subprocess.run([sys.executable, str(program(relative)), str(args.input), *map(str, options)], check=True)
    run("ProductionFoilTruthRecoMatch/analyze_production_foil_match.py",
        "--json", args.output_dir / "foil.json", "--tracks-csv", args.output_dir / "foil_tracks.csv")
    length_options = ["--json", args.output_dir / "length.json", "--csv", args.output_dir / "length_regions.csv"]
    if args.plots: length_options += ["--pdf", args.output_dir / "length.pdf"]
    run("TrajectoryLengthCompare/analyze_trajectory_length.py", *length_options)
    run("Vertexing/TrajectoryTruthRecoCompare/Offline/Analyses/scripts/TrjectoryTruthRecoCompareCheck.py",
        "--output", args.output_dir / "broad_check.json")
    if args.plots:
        run("Vertexing/TrajectoryTruthRecoCompare/Offline/Analyses/scripts/TrjectoryTruthRecoComparePlot.py",
            "--output", args.output_dir / "broad.pdf", "--summary", args.output_dir / "broad_summary.json")
    print(f"Reports saved in {args.output_dir}; timing report is printed by its standalone checker.")


if __name__ == "__main__": main()

