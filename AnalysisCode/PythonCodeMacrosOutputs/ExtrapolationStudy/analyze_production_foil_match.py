#!/usr/bin/env python3
#----------------------------------------------------------------------------------
#
# analyze_production_foil_match.py
#
# Purpose:
#   Read the ROOT output from ProductionFoilTruthRecoMatch and summarize whether
#   selected reconstructed tracks have saved intersections on their MC production
#   foil. The analyzer has already resolved the foil and counted intersections;
#   this reader validates those stored decisions and forms aggregate statistics.
#
# Input conventions:
#   The default analyzer directory is ProductionFoilTruthRecoMatch. Its events
#   tree has one row per processed event, including events with no input tracks.
#   The pft_* track vectors share one index: element i describes the same input
#   reconstructed track in every vector read below.
#
# Selection and matching:
#   selected  -> reconstructed electron hypothesis and downstream tracker motion
#   evaluable -> the associated truth electron has one resolved production foil
#   matched   -> an evaluable selected track has n_saved > 0 on that foil
#   usable    -> an evaluable selected track has n_usable > 0 on that foil
#
#   The primary match uses saved-foil presence. In-bounds and non-gap requirements
#   belong to the separate usable count. Multiple saved entries can describe one
#   track; they increase its entry multiplicity but count as one matched track.
#
# Statistical conventions:
#   Track fractions use either all selected tracks or evaluable selected tracks.
#   Event fractions explicitly use events with selected tracks or all processed
#   events. An all-match event must contain at least one selected track, and each
#   selected track must be evaluable and matched. Unresolved truth stays in the
#   selected denominators. Undefined fractions are written as null in JSON.
#
# Usage from a terminal:
#   python3 analyze_production_foil_match.py results/ext.sample.root
#   python3 analyze_production_foil_match.py results/ext.*.root \
#       --json summary.json --tracks-csv tracks.csv --show-tracks 10
#
#   --module selects a different analyzer directory. JSON contains aggregate
#   statistics; CSV and --show-tracks include unselected input tracks as well.
#   Existing output files are refused. Exit code 2 also identifies incomplete
#   or inconsistent completed-job summaries after the report has been printed.
#
#----------------------------------------------------------------------------------
"""Analyze ProductionFoilTruthRecoMatch ROOT files.

Prints unweighted track and event statistics.
Optional outputs:
  --json FILE        Aggregate counts and fractions.
  --tracks-csv FILE  All input track rows, including unselected tracks.

Requires uproot >= 5, awkward >= 2, and numpy.
"""

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import sys


#============================================================================
# Stored Branch Conventions
#============================================================================

# These values follow the C++ analyzer's TruthStatus enum. Only status 0 makes
# n_saved a measured count; unresolved truth uses -1 rather than a measured zero.
STATUS = {
    0: "evaluable",
    1: "no association",
    2: "multiple associations",
    3: "unavailable KalSeedMC",
    4: "empty MC contributor list",
    5: "matched truth is not an electron",
    6: "invalid/unavailable birth",
    7: "birth outside all foil slabs",
    8: "birth compatible with multiple foils",
}

# Every field below is stored as an event-level vector with one element
# per input reconstructed track.
# This is the subset needed for validation, counting, and the track CSV export;
# other diagnostic branches written by the analyzer can remain unread.
TRACK_FIELDS = [
    "selected", "reco_pdg", "direction", "truth_status",
    "production_foil", "n_saved", "n_inbounds", "n_usable",
    "has_saved", "has_usable", "n_stored_foil",
    "n_invalid_foil_index", "mc_step_status",
    "n_mc_production_steps", "birth_source",
    "sim_identity_status", "mc_active_fraction",
    "track_key", "input_slot",
]

# Mapping between report counters and scalar branches in the events tree.
# Summary branches use the keys on the left, while event branches use the names
# on the right. anyMatched and allMatched are event flags, not track counts.
SCALAR_COUNTS = {
    "tracks": "n_tracks",
    "selected": "n_downstream_electrons",
    "evaluable": "n_evaluable",
    "matched": "n_matched",
    "usable": "n_usable_matched",
    "missingInputs": "n_missing_inputs",
    "anyMatched": "pft_any_matched",
    "allMatched": "pft_all_matched",
}


#============================================================================
# Event Validation and Unweighted Counting
#============================================================================

def empty_result():
    # Counter supplies zero for categories not encountered in this sample.
    # Keep per-run, per-file, and aggregate totals so summary comparisons use
    # only the input file currently being checked.
    return {
        "counts": Counter(),
        "selected_truth_status": Counter(),
        "saved_entry_multiplicity": Counter(),
        "production_foils": defaultdict(Counter),
        "runs": defaultdict(Counter),
        "files": [],
        "metadata_warnings": [],
        "integrity_issues": [],
    }


def accumulate_event(event, result):
    """Validate one event and accumulate its unweighted statistics."""
    counts = Counter(events=1)
    ntracks = event["n_tracks"]

    # Check alignment before indexing any vector. A shortened branch would
    # otherwise attach fields to the wrong track or leave some tracks unchecked.
    for field in TRACK_FIELDS:
        if len(event["pft_" + field]) != ntracks:
            raise ValueError("Misaligned track vector: " + field)

    derived = Counter()

    for index in range(ntracks):
        # The event's vector index identifies the input track here; track_key
        # alone is not a unique identifier across products, events, or files.
        track = {
            field: event["pft_" + field][index]
            for field in TRACK_FIELDS
        }

        selected = track["selected"] == 1
        evaluable = track["truth_status"] == 0

        # Selection must agree with reconstructed electron hypothesis
        # and downstream direction.
        expected_selection = (
            track["reco_pdg"] == 11 and track["direction"] == 1
        )
        if selected != expected_selection:
            raise ValueError("Inconsistent downstream electron selection")

        if evaluable:
            # Usable entries are a subset of in-bounds entries, which in turn
            # are a subset of all raw saved entries on the production foil.
            if not (
                0 <= track["n_usable"]
                <= track["n_inbounds"]
                <= track["n_saved"]
            ):
                raise ValueError("Inconsistent intersection counts")

            if (
                track["has_saved"] != int(track["n_saved"] > 0)
                or track["has_usable"] != int(track["n_usable"] > 0)
            ):
                raise ValueError("Inconsistent intersection presence flags")
        elif track["has_saved"] != -1 or track["n_saved"] != -1:
            # Unknown production foil cannot be interpreted as a physical
            # zero-match measurement. Reject a lost unknown-value sentinel.
            raise ValueError(
                "Unresolved truth incorrectly stored as a measured count"
            )

        # Each Boolean contributes at most one track, even when n_saved > 1.
        # Truth status refines selection; it does not remove unresolved tracks
        # from the selected-track denominator.
        derived["selected"] += int(selected)
        derived["evaluable"] += int(selected and evaluable)
        derived["matched"] += int(
            selected and evaluable and track["n_saved"] > 0
        )
        derived["usable"] += int(
            selected and evaluable and track["n_usable"] > 0
        )

        counts["electron_direction_unknown"] += int(
            track["reco_pdg"] == 11 and track["direction"] == 0
        )
        counts["upstream_electrons"] += int(
            track["reco_pdg"] == 11 and track["direction"] == -1
        )

        if not selected:
            continue

        # These diagnostics include selected tracks with unresolved truth.
        # Having no stored ST_Foils entries anywhere is a different question
        # from having no saved entries on a resolved production foil.
        result["selected_truth_status"][track["truth_status"]] += 1
        counts["selected_no_stored_foils"] += int(
            track["n_stored_foil"] == 0
        )
        counts["selected_invalid_foil_indices"] += int(
            track["n_invalid_foil_index"] > 0
        )
        counts["selected_sim_identity_mismatch"] += int(
            track["sim_identity_status"] == 2
        )
        counts["selected_stub_birth"] += int(track["birth_source"] == 1)
        counts["selected_active_fraction_above_one"] += int(
            track["mc_active_fraction"] > 1
        )

        if evaluable:
            raw = track["n_saved"]
            usable = track["n_usable"]

            # This distribution counts tracks at each raw entry multiplicity.
            # A track with three matching entries fills multiplicity 3 once.
            result["saved_entry_multiplicity"][raw] += 1
            foil = result["production_foils"][str(track["production_foil"])]
            foil["evaluable"] += 1
            foil["matched"] += int(raw > 0)
            foil["usable"] += int(usable > 0)

            counts["matched_only_unusable"] += int(
                raw > 0 and usable == 0
            )

            if track["mc_step_status"] == 1:
                # Only available, identity-verified optional MC steps support
                # a measured zero. Missing MC steps stay outside this subtotal.
                counts["mc_steps_available"] += 1
                counts["mc_steps_positive"] += int(
                    track["n_mc_production_steps"] > 0
                )
                counts["mc_steps_zero"] += int(
                    track["n_mc_production_steps"] == 0
                )

    # Independently recompute the scalar counters from the track vectors.
    for key in ("selected", "evaluable", "matched", "usable"):
        if derived[key] != event[SCALAR_COUNTS[key]]:
            raise ValueError("Inconsistent event counter: " + key)

    any_match = int(derived["matched"] > 0)
    # Require a nonempty selected set. A zero-selected event must not become
    # an all-match event simply because both track counts are zero.
    all_match = int(
        derived["selected"] > 0
        and derived["matched"] == derived["selected"]
    )

    if (
        event["pft_any_matched"] != any_match
        or event["pft_all_matched"] != all_match
    ):
        raise ValueError("Inconsistent event match flags")

    for key, branch in SCALAR_COUNTS.items():
        counts[key] = event[branch]

    counts["zeroSelected"] = int(derived["selected"] == 0)
    counts["duplicate_ptrs_removed"] = event["n_duplicate_ptrs"]
    counts["events_missing_assns"] = int(event["assns_available"] == 0)

    # Count each event once in the aggregate and its run. Return the same event
    # contribution so the caller can independently accumulate per-file totals.
    result["counts"].update(counts)
    result["runs"][str(event["run"])].update(counts)
    return counts


#============================================================================
# Track and Event Proportions
#============================================================================

def fraction_record(numerator, denominator):
    """Store a fraction on a 0-to-1 scale; None means undefined."""
    # Keep the integer counts alongside the ratio so downstream readers can
    # inspect its denominator. JSON maps None to null, not a misleading 0%.
    return {
        "numerator": int(numerator),
        "denominator": int(denominator),
        "fraction": numerator / denominator if denominator else None,
    }


def add_proportions(result):
    """Derive event categories and explicitly defined fractions."""
    counts = result["counts"]
    selected_events = counts["events"] - counts["zeroSelected"]

    # Within selected events, all / some-but-not-all / none form a partition.
    # The any-match count overlaps all and some; it is not a fourth category.
    # Events without selected tracks are recorded separately from that partition.
    result["event_categories"] = {
        "with_selected_tracks": selected_events,
        "without_selected_tracks": counts["zeroSelected"],
        "any_selected_track_matched": counts["anyMatched"],
        "all_selected_tracks_matched": counts["allMatched"],
        "some_but_not_all_selected_tracks_matched":
            counts["anyMatched"] - counts["allMatched"],
        "no_selected_tracks_matched":
            selected_events - counts["anyMatched"],
    }

    # Sum integer counts across files before dividing. Averaging per-file
    # fractions would give small and large input files the same influence.
    # For all processed events, no-match is the complement of any-match and
    # therefore includes events with zero selected tracks.
    result["proportions"] = {
        "matched_tracks_over_selected_tracks":
            fraction_record(counts["matched"], counts["selected"]),
        "matched_tracks_over_evaluable_tracks":
            fraction_record(counts["matched"], counts["evaluable"]),
        "any_match_over_selected_events":
            fraction_record(counts["anyMatched"], selected_events),
        "all_matched_over_selected_events":
            fraction_record(counts["allMatched"], selected_events),
        "no_match_over_selected_events":
            fraction_record(selected_events - counts["anyMatched"], selected_events),
        "any_match_over_all_events":
            fraction_record(counts["anyMatched"], counts["events"]),
        "all_matched_over_all_events":
            fraction_record(counts["allMatched"], counts["events"]),
        "no_match_over_all_events":
            fraction_record(counts["events"] - counts["anyMatched"], counts["events"]),
    }


#============================================================================
# ROOT Input, Optional Track Export, and Completed-Job Checks
#============================================================================

def analyze(paths, module="ProductionFoilTruthRecoMatch", csv_path=None, show_tracks=0):
    # Load ROOT-reading dependencies only when analysis is requested, so the
    # counting helpers and command-line help remain usable without uproot.
    import awkward as ak
    import uproot

    result = empty_result()
    shown = 0
    csv_file = None

    try:
        if csv_path:
            csv_file = open(csv_path, "x", newline="")

        fields = ["file", "run", "subrun", "event"] + TRACK_FIELDS
        writer = (
            csv.DictWriter(csv_file, fieldnames=fields)
            if csv_file else None
        )
        if writer:
            writer.writeheader()

        for path in paths:
            # Reset at each file boundary: the summary belongs to this file,
            # while result contains contributions from every file read so far.
            local_counts = Counter()

            with uproot.open(path) as root_file:
                if module not in root_file:
                    raise ValueError(
                        f"{path}: missing analyzer directory {module!r}"
                    )
                root = root_file[module]

                # Older outputs may lack this metadata. Accept them only
                # after checking required branches; event validation below
                # still runs. Explicitly unsupported versions are rejected.
                if "schema_version" in root:
                    version = root["schema_version"].member("fTitle")
                    if version != "1":
                        raise ValueError(
                            f"{path}: unsupported schema_version {version!r}"
                        )
                else:
                    warning = (
                        f"{path}: schema_version missing; checking "
                        "required branches and event consistency."
                    )
                    result["metadata_warnings"].append(warning)
                    print("WARNING: " + warning, file=sys.stderr)

                # Read only the required payload. Branch checks apply even
                # when schema metadata exists, and also cover empty trees.
                expressions = [
                    "run", "subrun", "event",
                    *SCALAR_COUNTS.values(),
                    "n_duplicate_ptrs", "assns_available",
                    *["pft_" + field for field in TRACK_FIELDS],
                ]

                if "events" not in root:
                    raise ValueError(f"{path}: missing events tree")

                missing = set(expressions) - set(root["events"].keys())
                if missing:
                    raise ValueError(
                        f"{path}: missing event branches: {sorted(missing)}"
                    )

                if "summary" in root:
                    required = {"events", "zeroSelected", *SCALAR_COUNTS}
                    missing = required - set(root["summary"].keys())
                    if missing:
                        raise ValueError(
                            f"{path}: missing summary branches: "
                            f"{sorted(missing)}"
                        )

                # Stream bounded chunks, then process whole events so any/all
                # decisions never depend on flattening away event boundaries.
                for arrays in root["events"].iterate(
                    expressions=expressions,
                    step_size="50 MB",
                    library="ak",
                ):
                    for event in ak.to_list(arrays):
                        local_counts.update(accumulate_event(event, result))

                        if writer or shown < show_tracks:
                            # Export all input tracks in their stored order.
                            # shown is global across files; the CSV has no
                            # show-tracks limit and retains selection flags.
                            for index in range(event["n_tracks"]):
                                row = {
                                    "file": str(path),
                                    "run": event["run"],
                                    "subrun": event["subrun"],
                                    "event": event["event"],
                                    **{
                                        field: event["pft_" + field][index]
                                        for field in TRACK_FIELDS
                                    },
                                }
                                if writer:
                                    writer.writerow(row)
                                if shown < show_tracks:
                                    print(json.dumps(row, allow_nan=True))
                                    shown += 1

                # Check the event-derived totals against the analyzer's
                # completed-job summary.
                if "summary" not in root or root["summary"].num_entries == 0:
                    result["integrity_issues"].append(
                        f"{path}: no completed-job summary; output may be partial"
                    )
                else:
                    summary = root["summary"].arrays(library="np")
                    for key in ("events", "zeroSelected", *SCALAR_COUNTS):
                        # ROOT merging can preserve one summary row per job.
                        # Compare the sum, rather than assuming one row exists.
                        stored_total = sum(int(x) for x in summary[key])
                        if stored_total != local_counts[key]:
                            result["integrity_issues"].append(
                                f"{path}: summary mismatch for {key}"
                            )

            result["files"].append({
                "file": str(path),
                **dict(local_counts),
            })

    finally:
        # Close an optional CSV even if opening a ROOT file or validating an
        # event fails; the exception still propagates to the command-line handler.
        if csv_file:
            csv_file.close()

    add_proportions(result)
    return result


#============================================================================
# Human-Readable Report
#============================================================================

def print_report(result):
    # Recompute from current counts so callers that use accumulate_event()
    # directly receive the same categories as callers of analyze().
    add_proportions(result)
    counts = Counter(result["counts"])

    def line(label, key):
        print(f"{label:68s} {counts[key]:12,d}")

    def print_fraction(label, key):
        # JSON stores a 0-to-1 fraction; only terminal formatting uses percent.
        entry = result["proportions"][key]
        fraction = entry["fraction"]
        percentage = (
            f"{100 * fraction:.4f}%"
            if fraction is not None
            else "undefined (zero denominator)"
        )
        print(
            f"{label}: "
            f"{entry['numerator']:,}/{entry['denominator']:,} "
            f"= {percentage}"
        )

    line("Total processed events", "events")
    line("Total distinct input track pointers (configured collections)", "tracks")
    line("Downstream reconstructed electron tracks", "selected")
    line("  With evaluable truth production foil", "evaluable")
    line("  With >=1 saved production-foil intersection [PRIMARY]", "matched")
    line("  With >=1 in-bounds, non-gap production-foil intersection", "usable")

    print(
        f"{'  Evaluable but no saved production-foil intersection':68s} "
        f"{counts['evaluable'] - counts['matched']:12,d}"
    )
    print(
        f"{'  Truth production foil unresolved':68s} "
        f"{counts['selected'] - counts['evaluable']:12,d}"
    )

    # Diagnostic counts can overlap. For example, one selected track can use
    # stub birth coordinates and also have invalid saved foil indices.
    diagnostics = [
        ("Events with no selected downstream electrons", "zeroSelected"),
        ("Events with at least one matched selected track", "anyMatched"),
        ("Events with ALL selected tracks evaluable and matched", "allMatched"),
        ("Reco electrons with unknown tracker direction",
         "electron_direction_unknown"),
        ("Reco upstream electrons", "upstream_electrons"),
        ("Selected tracks with no ST_Foils entries at all",
         "selected_no_stored_foils"),
        ("Selected tracks with raw matches but no usable match",
         "matched_only_unusable"),
        ("Missing configured input collections (event x tag)", "missingInputs"),
        ("Duplicate ART track pointers removed", "duplicate_ptrs_removed"),
        ("Events without association collection", "events_missing_assns"),
        ("Selected tracks with invalid saved foil indices",
         "selected_invalid_foil_indices"),
        ("Selected tracks with SimParticle fingerprint mismatch",
         "selected_sim_identity_mismatch"),
        ("Selected tracks using stored stub birth coordinates",
         "selected_stub_birth"),
        ("Selected tracks with active-hit fraction above one",
         "selected_active_fraction_above_one"),
        ("Evaluable selected tracks with optional MC steps available",
         "mc_steps_available"),
        ("  With >=1 MC SurfaceStep in production foil", "mc_steps_positive"),
        ("  With zero MC SurfaceSteps in production foil", "mc_steps_zero"),
    ]
    for label, key in diagnostics:
        line(label, key)

    print("\nTrack-level production-foil matching:")
    print_fraction(
        "Saved-foil presence / all selected tracks",
        "matched_tracks_over_selected_tracks",
    )
    print_fraction(
        "Saved-foil presence / evaluable selected tracks",
        "matched_tracks_over_evaluable_tracks",
    )

    # Display the selected-event partition first, followed by ratios with both
    # denominator conventions. The label spells out zero-selected inclusion.
    categories = result["event_categories"]
    print("\nEvent-level production-foil matching:")
    print(
        "Events containing selected downstream electrons: "
        f"{categories['with_selected_tracks']:,}"
    )
    print(
        "  At least one selected track matched: "
        f"{categories['any_selected_track_matched']:,}"
    )
    print(
        "  All selected tracks matched: "
        f"{categories['all_selected_tracks_matched']:,}"
    )
    print(
        "  Some, but not all, selected tracks matched: "
        f"{categories['some_but_not_all_selected_tracks_matched']:,}"
    )
    print(
        "  No selected tracks matched: "
        f"{categories['no_selected_tracks_matched']:,}"
    )

    for label, key in [
        ("At least one match / events with selected tracks",
         "any_match_over_selected_events"),
        ("All tracks matched / events with selected tracks",
         "all_matched_over_selected_events"),
        ("No selected tracks matched / events with selected tracks",
         "no_match_over_selected_events"),
        ("At least one match / all processed events",
         "any_match_over_all_events"),
        ("All tracks matched / all processed events",
         "all_matched_over_all_events"),
        ("No selected tracks matched / all processed events (includes events with no selected tracks)",
         "no_match_over_all_events"),
    ]:
        print_fraction(label, key)

    print(
        "Events with unresolved truth remain in the selected-event denominator. "
        "An unresolved selected track prevents an 'all tracks matched' result."
    )

    print("\nTruth status for selected tracks:")
    for status, number in sorted(result["selected_truth_status"].items()):
        print(f"  {status}: {STATUS.get(status, 'UNKNOWN STATUS'):42s} {number:,}")

    print("\nRaw saved production-foil entry multiplicity "
          "(evaluable selected tracks):")
    for number, tracks in sorted(result["saved_entry_multiplicity"].items()):
        print(f"  {number} entries: {tracks:,} tracks")

    # Foil/run keys are strings for JSON; sort numerically for the printout.
    print("\nProduction foil index: evaluable / raw matched / usable matched")
    for foil in sorted(result["production_foils"], key=int):
        values = result["production_foils"][foil]
        print(
            f"  {foil}: {values['evaluable']} / "
            f"{values['matched']} / {values['usable']}"
        )

    print("\nRun: events / input tracks / selected / evaluable / matched")
    for run in sorted(result["runs"], key=int):
        values = result["runs"][run]
        print(
            f"  {run}: "
            + " / ".join(
                str(values[key])
                for key in ("events", "tracks", "selected", "evaluable", "matched")
            )
        )

    print(
        "\nCounts are unweighted and conditional on the retained input sample. "
        "Distinct fitted tracks are not deduplicated by MC particle identity. "
        "Repeated saved intersection entries are retained."
    )
    print(
        "No saved entry is not proof of a physical miss. "
        "MC SurfaceStep counts need not equal reco entry counts "
        "or physical crossing counts."
    )

    for issue in result["integrity_issues"]:
        print("INTEGRITY WARNING: " + issue)


#============================================================================
# Command-Line Arguments and Output Files
#============================================================================

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path)
    parser.add_argument("--module", default="ProductionFoilTruthRecoMatch")
    parser.add_argument("--json", type=Path, help="Write aggregate JSON")
    parser.add_argument(
        "--tracks-csv", type=Path,
        help="Export all input tracks, including unselected tracks",
    )
    parser.add_argument(
        "--show-tracks", type=int, default=0,
        help="Print the first N input track records",
    )
    args = parser.parse_args(argv)

    if args.show_tracks < 0:
        parser.error("--show-tracks must be nonnegative")

    # Resolve paths before comparing names so alternate spellings of the same
    # local input do not accidentally count its events twice.
    if len({path.resolve() for path in args.files}) != len(args.files):
        parser.error("The same input file was supplied more than once")

    # Validate every requested output before starting analysis. Exclusive file
    # creation below also protects an output created after this initial check.
    outputs = [path for path in (args.json, args.tracks_csv) if path]
    if len({path.resolve() for path in outputs}) != len(outputs):
        parser.error("JSON and CSV outputs must use different paths")

    for output in outputs:
        if output.exists():
            parser.error(f"Refusing to overwrite {output}")

    try:
        result = analyze(
            args.files, args.module, args.tracks_csv, args.show_tracks
        )
        print_report(result)

        if args.json:
            # Serialize the same aggregate result used for the terminal report,
            # including event categories, fractions, and integrity diagnostics.
            with args.json.open("x") as output:
                json.dump(result, output, indent=2)
                output.write("\n")

    except ImportError as exc:
        parser.exit(
            2,
            f"Missing Python dependency: {exc}\n"
            "Install requirements with the same Python interpreter "
            "used to run this script.\n",
        )
    except (KeyError, ValueError, OSError) as exc:
        parser.exit(2, f"Analysis failed: {exc}\n")

    # Metadata warnings alone allow success for compatible older files.
    # Summary integrity issues keep the report but signal failure to batch jobs.
    return 2 if result["integrity_issues"] else 0


if __name__ == "__main__":
    sys.exit(main())

