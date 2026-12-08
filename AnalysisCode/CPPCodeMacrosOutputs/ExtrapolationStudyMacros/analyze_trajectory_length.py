#!/usr/bin/env python3
#----------------------------------------------------------------------------------
# analyze_trajectory_length.py
#
# Purpose:
#   Read TrajectoryLengthCompare's TFileService trees from a standalone OR master
#   output. Check event/track/region accounting, then report each region's native
#   length and segment-count differences. Failed rows stay in the denominators.
#
# Usage:
#   python3 analyze_trajectory_length.py ext.sample.art --json summary.json
#   python3 analyze_trajectory_length.py ext.sample.art --pdf lengths.pdf --csv rows.csv
#
# The suffix does not determine the file format. This reads ordinary ROOT objects
# with uproot, not ART event input. Synthetic record tests use only Python's stdlib.
#----------------------------------------------------------------------------------
import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

REGIONS = ("Detector", "Extrapolation", "Total")
EVENT_KEY = ("run", "subrun", "event")
TRACK_KEY = EVENT_KEY + ("reco_product", "reco_key")


def key(row, fields=TRACK_KEY):
    return tuple(row[name] for name in fields)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def near(a, b):
    return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-6)


def check_records(events, tracks, regions):
    """Validate actual output invariants; never infer physics success from a PASS."""
    event_map = {key(row, EVENT_KEY): row for row in events}
    track_map = {key(row): row for row in tracks}
    require(len(event_map) == len(events), "Duplicate event IDs; use one unmerged job")
    require(len(track_map) == len(tracks), "Duplicate reconstructed ProductID/key")
    grouped = defaultdict(dict)
    by_event = defaultdict(list)
    for row in tracks:
        require(row["schema_version"] == 1, "Unsupported schema")
        require(key(row, EVENT_KEY) in event_map, "Track has no event row")
        by_event[key(row, EVENT_KEY)].append(row)
    for row in regions:
        identity, code = key(row), row["region"]
        require(identity in track_map, "Region has no parent track")
        require(code in range(3), "Unknown region code")
        require(code not in grouped[identity], "Duplicate regional row")
        grouped[identity][code] = row
        require(bool(row["valid"]) == (row["status"] == 0), "Regional status/valid disagree")
        if not row["valid"]:
            continue
        for name in ("mc_length_mm", "reco_length_mm", "delta_length_mm", "fractional_length"):
            require(math.isfinite(row[name]), f"Nonfinite successful {name}")
        require(row["mc_length_mm"] > 0 and row["reco_length_mm"] > 0, "Nonpositive successful length")
        require(row["mc_segment_count"] > 0 and row["reco_segment_count"] > 0, "Invalid native counts")
        require(near(row["delta_length_mm"], row["reco_length_mm"] - row["mc_length_mm"]), "Wrong length difference")
        require(near(row["fractional_length"], row["delta_length_mm"] / row["mc_length_mm"]), "Wrong fractional difference")
        require(row["delta_segment_count"] == row["reco_segment_count"] - row["mc_segment_count"], "Wrong count difference")
        require(row["mc_end_ns"] > row["mc_begin_ns"] and row["reco_end_ns"] > row["reco_begin_ns"], "Reversed interval")
    for identity, track in track_map.items():
        group = grouped[identity]
        require(set(group) == {0, 1, 2}, "Each track needs three regions, including failures")
        union = 0
        for row in group.values():
            union |= row["status"]
        require(union == track["status"], "Track/region status mismatch")
        if all(row["valid"] for row in group.values()):
            for name in ("mc_length_mm", "reco_length_mm", "delta_length_mm"):
                require(near(group[2][name], group[0][name] + group[1][name]), f"Nonadditive total {name}")
            for prefix in ("mc", "reco"):
                name = prefix + "_segment_count"
                # A native piece crossing the split is counted in both regions
                # and ONCE in Total. Requiring simple addition would be wrong.
                require(max(group[0][name], group[1][name]) <= group[2][name] <= group[0][name] + group[1][name], "Bad segment union count")
    for event_id, event in event_map.items():
        rows = by_event[event_id]
        require(event["n_tracks"] == len(rows), "Per-event track count mismatch")
        require(event["n_matched"] == sum(bool(row["sim_identity_valid"]) for row in rows), "Per-event matching count mismatch")
        valid = sum(row["valid"] for track in rows for row in grouped[key(track)].values())
        require(event["n_valid_regions"] == valid, "Per-event valid-region count mismatch")
        identities = Counter((row["sim_product"], row["sim_key"]) for row in rows if row["sim_identity_valid"])
        for row in rows:
            if row["sim_identity_valid"]:
                require(row["n_reco_for_mc"] == identities[(row["sim_product"], row["sim_key"])], "Wrong shared-MC multiplicity")
    return True


def statistics(values):
    """Unbinned summaries include histogram tails; no successful rows => null."""
    if not values:
        return {"n": 0, "mean": None, "rms": None, "min": None, "max": None}
    return dict(n=len(values), mean=sum(values)/len(values),
                rms=math.sqrt(sum(x*x for x in values)/len(values)), min=min(values), max=max(values))


def summarize(events, tracks, regions):
    check_records(events, tracks, regions)
    report = dict(events=len(events), tracks=len(tracks),
                  matched_tracks=sum(bool(row["sim_identity_valid"]) for row in tracks),
                  track_status_counts=dict(Counter(row["status"] for row in tracks)), regions={})
    for code, name in enumerate(REGIONS):
        rows = [row for row in regions if row["region"] == code]
        usable = [row for row in rows if row["valid"]]
        report["regions"][name] = dict(rows=len(rows), usable=len(usable),
            status_counts=dict(Counter(row["status"] for row in rows)),
            delta_length_mm=statistics([row["delta_length_mm"] for row in usable]),
            delta_segment_count=statistics([row["delta_segment_count"] for row in usable]))
    return report


def load(path):
    import uproot
    # NumPy values are converted to native Python scalars for consistent JSON,
    # CSV, dictionary keys, and the same checker used by the synthetic tests.
    def records(tree):
        columns = tree.arrays(library="np")
        return [{name: values[i].item() if hasattr(values[i], "item") else values[i]
                 for name, values in columns.items()} for i in range(tree.num_entries)]
    with uproot.open(path) as source:
        folder = source["TrajectoryLengthCompare"]
        return tuple(records(folder[name]) for name in ("events", "tracks", "regions"))


def plot(regions, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 2, figsize=(11, 10))
    for code, name in enumerate(REGIONS):
        rows = [row for row in regions if row["region"] == code and row["valid"]]
        for column, field in enumerate(("delta_length_mm", "delta_segment_count")):
            ax = axes[code, column]
            ax.hist([row[field] for row in rows], bins=60)
            ax.set(title=f"{name}: {len(rows)} usable tracks", ylabel="Tracks",
                   xlabel="Reco - MC [mm]" if column == 0 else "Reco pieces - MC edges")
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("--json", type=Path)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--pdf", type=Path)
    args = parser.parse_args()
    events, tracks, regions = load(args.input)
    report = summarize(events, tracks, regions)
    print(json.dumps(report, indent=2, allow_nan=False))
    if args.json:
        args.json.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if args.csv:
        with args.csv.open("w", newline="") as stream:
            fields = list(TRACK_KEY) + ["region", "valid", "status", "mc_length_mm", "reco_length_mm",
                "delta_length_mm", "mc_segment_count", "reco_segment_count", "delta_segment_count"]
            writer = csv.DictWriter(stream, fields, extrasaction="ignore")
            writer.writeheader(); writer.writerows(regions)
    if args.pdf:
        plot(regions, args.pdf)


if __name__ == "__main__":
    main()
