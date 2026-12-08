#!/usr/bin/env python3
"""Check a standalone or master timing output using ROOT contents, regardless of suffix.

Usage: python3 check_tracker_entrance_output.py ext.owner.analysis.000.art
Requires numpy and uproot. This checks stored invariants, not timing resolution
or the correctness of geometry/conditions for the producing simulation.
"""
import argparse
import numpy as np
import uproot


def check(path):
    with uproot.open(path) as source:
        folder = source["TrackerEntranceTimeCompare"]
        t = folder["tracks"].arrays(library="np")
        e = folder["events"].arrays(library="np")
        def require(ok, message):
            if not bool(ok):
                raise ValueError(message)
        require(np.all(t["schema_version"] == 1), "Unsupported entrance schema")
        require(np.all((t["status"] >= 0) & (t["status"] <= 11)), "Invalid status")
        good = t["status"] == 0
        require(len(t["status"]) == int(e["n_tracks"].sum()), "Event/track count mismatch")
        require(int(good.sum()) == int(e["n_usable"].sum()), "Usable count mismatch")
        # Inspect each event, not only the aggregate: a dropped/duplicated event
        # can otherwise cancel in totals. A single job must not repeat event IDs.
        event_keys = list(zip(e["run"], e["subrun"], e["event"]))
        require(len(event_keys) == len(set(event_keys)), "Duplicate event IDs; check inputs before merging")
        counts = {}
        for r, s, v, status in zip(t["run"], t["subrun"], t["event"], t["status"]):
            total, usable = counts.get((r, s, v), (0, 0))
            counts[(r, s, v)] = total + 1, usable + int(status == 0)
        require(set(counts).issubset(set(event_keys)), "Track without event row")
        for key, total, usable in zip(event_keys, e["n_tracks"], e["n_usable"]):
            require(counts.get(key, (0, 0)) == (total, usable), f"Bad event counts: {key}")
        for name in ["mc_time", "reco_time", "raw_dt", "clock_difference", "corrected_dt",
                     "mc_x", "mc_y", "mc_z", "reco_x", "reco_y", "reco_z"]:
            require(np.all(np.isfinite(t[name][good])), f"Nonfinite usable field: {name}")
        require(np.all(t["n_mc_entrances"][good] == 1), "Nonunique usable MC crossing")
        require(np.all(t["n_reco_entrances"][good] == 1), "Nonunique usable reco crossing")
        require(np.all(t["mc_pz"][good] > 0) and np.all(t["reco_pz"][good] > 0), "Wrong entrance direction")
        require(np.all(t["period_valid"][good] == 1), "Missing usable period index")
        require(np.all(t["reco_time"][good] >= t["segment_begin"][good]) and
                np.all(t["reco_time"][good] <= t["segment_end"][good]), "Crossing outside saved range")
        require(np.allclose(t["raw_dt"][good], t["reco_time"][good]-t["mc_time"][good], rtol=0, atol=1.e-9), "Wrong raw time difference")
        require(np.allclose(t["clock_corrected_dt"][good], t["raw_dt"][good]+t["clock_difference"][good], rtol=0, atol=1.e-9), "Wrong clock correction")
        require(np.all(np.abs(t["reco_z"][good]-t["mc_z"][good]) <= t["surface_tolerance_mm"][good]), "Reco and MC planes differ")
        require(np.allclose(t["corrected_dt"][good], t["clock_corrected_dt"][good]-t["period_index"][good]*t["bunch_period_ns"][good], rtol=0, atol=1.e-9), "Wrong period correction")
        require(int(folder["status"].values(flow=True).sum()) == len(t["status"]), "Status histogram count mismatch")
        print(f"Checked {len(event_keys)} events, {len(t['status'])} tracks, {int(good.sum())} usable entrance comparisons.")
        unique, number = np.unique(t["status"], return_counts=True)
        print("Status counts:", dict(zip(unique.tolist(), number.tolist())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    check(parser.parse_args().input)
