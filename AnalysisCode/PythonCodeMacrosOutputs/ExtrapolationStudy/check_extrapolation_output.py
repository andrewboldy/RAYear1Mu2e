#!/usr/bin/env python3
"""Validate all four analyzer folders in one unmerged master-job ROOT output.

Each owning directory retains its own standalone reader/checker. This master
checks the exact event identities across programs, then runs those readers.
A structural PASS does not establish physics accuracy or sufficient truth saving.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys

LABELS = ("ProductionFoilTruthRecoMatch", "TrackerEntranceTimeCompare",
          "TrajectoryLengthCompare", "TrjectoryTruthRecoCompare")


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
    # The older broad checker returns a structured result. Importing its own IO
    # preserves its established vector/schema handling rather than duplicating it.
    broad = program("Vertexing/TrajectoryTruthRecoCompare/Offline/Analyses/scripts/TrjectoryTruthRecoCompareCheck.py")
    sys.path.insert(0, str(broad.parent))
    from TrjectoryTruthRecoCompareCheck import check_output
    from TrjectoryTruthRecoCompareIO import read_output
    result = check_output(read_output(path, "TrjectoryTruthRecoCompare"))
    if not result["passed"]: raise ValueError(json.dumps(result, indent=2))
    print(f"Checked all four analyzer folders: {len(expected)} identical event identities.")
    return len(expected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    check(parser.parse_args().input)

