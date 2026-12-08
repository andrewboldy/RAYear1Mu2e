#!/usr/bin/env python3
"""Validate the three extrapolation analyzer folders in one unmerged master-job ROOT output.

Each owning directory retains its own standalone reader/checker. This master
checks the exact event identities across programs, then runs those readers.
A structural PASS does not establish physics accuracy or sufficient truth saving.
"""
import argparse
from pathlib import Path
import subprocess
import sys

LABELS = ("ProductionFoilTruthRecoMatch", "TrackerEntranceTimeCompare",
          "TrajectoryLengthCompare")


def program(relative):
    """Resolve source-tree layout, or the flattened Offline/Analyses/scripts install."""
    here = Path(__file__).resolve().parent
    candidates = [here.parent / relative, here / Path(relative).name]
    for path in candidates:
        if path.is_file(): return path
    raise FileNotFoundError(f"Missing companion script: {relative}")


def check(path):
    import uproot
    expected = None
    with uproot.open(path) as source:
        for label in LABELS:
            arrays = source[f"{label}/events"].arrays(["run", "subrun", "event"], library="np")
            keys = list(zip(arrays["run"].tolist(), arrays["subrun"].tolist(), arrays["event"].tolist()))
            if len(keys) != len(set(keys)):
                raise ValueError(f"Duplicate event IDs in {label}; check input overlap")
            if expected is None: expected = set(keys)
            if set(keys) != expected:
                raise ValueError(f"Event identity mismatch in {label}")
    commands = [
        [program("ProductionFoilTruthRecoMatch/analyze_production_foil_match.py"), path],
        [program("TrackerEntranceTimeCompare/check_tracker_entrance_output.py"), path],
        [program("TrajectoryLengthCompare/analyze_trajectory_length.py"), path],
    ]
    for command in commands:
        subprocess.run([sys.executable, *map(str, command)], check=True)
    print(f"Checked {len(LABELS)} analyzer folders: {len(expected)} identical event identities.")
    return len(expected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    check(parser.parse_args().input)
