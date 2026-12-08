# ProductionFoilTruthRecoMatch — version 1

A small, heavily commented ART `EDAnalyzer` for the first stage of the extrapolation
study. It audits **stored** reconstruction intersections; it does not rerun fitting,
propagate a track, generate new intersections, or write a new ART file.

## Exact question answered

For each configured reconstructed track, determine its associated MC electron's
production foil, then count saved `KalIntersection` records whose surface type is
`ST_Foils` and whose surface index is exactly that foil's geometry-vector index.

The main population is **reconstructed PDG +11, downstream in the tracker**.
Reflected electrons are included when they travel downstream in the tracker, even
if their initial momentum was upstream. No generator name, event-primary count,
beam energy, nominal number of foils, or hardcoded foil positions are assumed.
All configured input tracks remain in the tree so selections can be audited.
No fit-quality cut is imposed; `FitOK`, hit count and fit consistency are saved.

Three distinct counts are retained:

- `pft_n_saved`: raw saved entries with the production foil's exact surface ID/index.
- `pft_n_inbounds`: those entries whose stored `inBounds()` flag is true.
- `pft_n_usable`: those entries in bounds and not in a trajectory gap.

Repeated saved entries count repeatedly, as requested. This is not a deduplicated
physical-passage count and does not establish that the production passage is the
one represented. There is deliberately no nearest-time or nearest-position match.
A wildcard surface index -1 is never accepted as an exact production-foil match.

**No saved entry is not proof that the physical reconstructed trajectory misses
the foil.** The producing configuration may not have saved that surface.
`SaveTrajectory: "Full"` and saved surface intersections are separate concerns.

## Contents

| File | Purpose |
|---|---|
| `ProductionFoilTruthRecoMatch_module.cc` | ART analyzer, comments on every configuration/track attribute |
| `ProductionFoilTruthRecoMatchUtils.hh` | Only helper: pure annular-slab containment and exact surface comparison |
| `ProductionFoilTruthRecoMatch.fcl` | Standalone analyzer job using standard Mu2e services |
| `CMakeLists.fragment.txt` | Plugin declaration for an Offline CMake build |
| `run_production_foil_match.py` | One job/output per MCS input; automatic naming; standard library only |
| `analyze_production_foil_match.py` | Printed counts, consistency checks, optional JSON and track CSV |
| `requirements.txt` | Python ROOT-reading dependencies |
| `tests/` | Tests of counting, filename handling, and the actual geometry helper |

## Install into an existing Mu2e work area

Use the Offline/Production release compatible with the input file. This package
is source to install; it does not ship or overwrite either repository.
From the work-area directory containing `Offline/`:

```bash
PACKAGE=/absolute/path/to/CreatedCode/ExtrapolationAnalysisTools
mkdir -p Offline/Analyses/inc
cp "$PACKAGE/ProductionFoilTruthRecoMatch_module.cc" Offline/Analyses/src/
cp "$PACKAGE/ProductionFoilTruthRecoMatchUtils.hh" Offline/Analyses/inc/
cp "$PACKAGE/ProductionFoilTruthRecoMatch.fcl" Offline/Analyses/fcl/
muse build -j 8
```

These `cp` commands replace same-named files; review any existing local version
before installing. In the inspected Muse/SCons configuration, the existing
`Analyses/src/SConscript` discovers module sources and already links the required
libraries. For CMake, append `CMakeLists.fragment.txt` **once** to
`Offline/Analyses/CMakeLists.txt` and rebuild that configured CMake tree. If headers
are installed for downstream builds, also add `install_headers(SUBDIRS inc)` if
that package does not already install its `inc` directory.

No EventNtuple dependency, new EDM class, dictionary, producer, or reconstruction
patch is needed. The default tags are common examples, not universal promises:
inspect the actual input's product inventory and process provenance.

## Run

Use the configured Mu2e environment. Supply the same geometry/conditions overrides
as the producing job, especially for half-field or nonstandard target geometry.
The analyzer uses the current GeometryService; it cannot infer historical geometry
from a filename. A mismatched geometry can misidentify a foil even when indices
look plausible. The output includes the foil dimensions used so this is auditable.

```bash
python3 "$PACKAGE/run_production_foil_match.py" \
  /path/mcs.owner.description.version.001430_00000000.art \
  --conditions /path/to/matching_conditions.fcl \
  --output-dir results --events 20
```

The conditions file is a FHiCL fragment of service/conditions overrides. Omit the
option only when the base FHiCL's geometry/conditions already match. Omit `--events`
for all events. `--events` limits processed events, not tracks.

Output:

```
results/ext.owner.description.version.001430_00000000.root
results/ext.owner.description.version.001430_00000000.root.fcl
results/ext.owner.description.version.001430_00000000.root.log
```

The entire identifying portion between `mcs.` and `.art` is preserved, including
any version token. This avoids collisions between production versions. The runner
refuses existing outputs/companions and duplicate output basenames. A failed job
can leave a partial ROOT file: inspect the log and move/remove partial artifacts
before retrying. It never silently overwrites an earlier result.

For multiple inputs, pass several filenames or a shell glob: each gets its own job.
For changed tags:

```bash
python3 "$PACKAGE/run_production_foil_match.py" mcs.owner.sample.seq.art \
  --track-tag KKDe --assns-tag SelectReco \
  --sim-tag compressRecoMCs --surface-step-tag compressRecoMCs --dry-run
```

A tag may name either `KalSeedCollection` or `KalSeedPtrCollection`. Repeat
`--track-tag` for additional intended collections. Identical ART pointers are
counted once across overlapping collections; distinct fit hypotheses/refits are
not deduplicated by hit overlap or by MC identity. Prefer one downstream-electron
collection when measuring its performance. Fully qualified `label:instance:process`
tags are accepted.

The runner invokes `mu2e -c DRIVER -s INPUT -T OUTPUT [-n N]` without a shell.
It stores the submitted driver and full job log alongside the output. The ROOT
metadata stores the resolved analyzer parameter set and input filename; it does
not claim to capture all service settings or external conditions payloads.
Archive the matching conditions fragment and software release alongside results.

## How truth and direction are established

1. Match each reco pointer to `KalSeedMCAssns` by complete ProductID/key identity.
   Missing, unavailable and multiple distinct associations get separate statuses.
2. Use the first `SimPartStub` in the associated `KalSeedMC`, matching EventNtuple's
   leading-contributor convention. Save its PDG and active-hit contribution. No
   assumption that it is the first generated particle or an event primary.
3. The stub stores the particle's global birth coordinates. When the configured
   SimParticle collection exists, validate key **and** the stored birth/momentum/
   time fingerprint before using its pointer. Follow `selfParent()` continuations
   back to the earliest representation of the same physical particle. Never walk
   through genuine physics ancestors to force a daughter onto its parent's foil.
   Unavailable continuation pointers are reported as unresolved truth.
4. Otherwise use the stub birth, explicitly marked `birth_source=1`. A mismatch in
   the optional SimParticle collection is recorded, and MC SurfaceStep identity is
   not asserted. For staged inputs where only a continuation stub survives, a true
   earlier origin may be unrecoverable; inspect these status/source branches.
5. Require birth membership in exactly one finite annular foil slab from geometry,
   using the normal, inner/outer radii, half thickness and configurable tolerance.
   This handles births within foil material without requiring a midplane crossing.
   Births outside foils and ambiguous memberships are not assigned the nearest foil.
6. Reco direction comes from the saved tracker-surface momentum nearest the center
   of the active-hit time span. With no active hit times, use the earliest stored
   non-gap tracker-surface state. If no such state exists, use a saved segment whose
   validity interval contains the active-hit time center. If neither is available,
   direction is unknown and the track is not silently classified downstream.

Unknown truth gives `n_saved=-1` and `has_saved=-1`; a resolved true production foil
with no matching records gives `n_saved=0` and `has_saved=0`. This distinction is
preserved throughout the Python summary.

The optional `SurfaceStepCollection` comparison counts saved MC records for the
verified **matched SimParticle pointer** and production foil. It does not merge
records across simulation-stage continuation pointers. Missing products/unresolved
identity give -1, not zero. A present collection can itself have been filtered or
compressed: zero entries is not evidence that no material was traversed. This
version does not interpolate MCTrajectory points or rebuild MC crossings.

## ROOT layout (module directory: ProductionFoilTruthRecoMatch)

| Object | Meaning |
|---|---|
| `events` | One row per processed event, including zero-track events |
| `summary` | One row per completed job; absence indicates potentially incomplete output |
| `runs` | One row per run per job, with processed counts |
| `foils` | One row per run/foil, with global center, normal, radii and half thickness |
| `schema_version` | TNamed with title `1` |
| `configuration` | TNamed with resolved analyzer parameters |
| `input_file` | TNamed with input provenance supplied by the runner |
| `definition` | Short description of what the principal count measures |

`events` includes scalar `run`, `subrun`, `event`, `n_tracks`,
`n_downstream_electrons`, `n_evaluable`, `n_matched`, `n_usable_matched`,
`n_missing_inputs`, `n_duplicate_ptrs`, `assns_available`, `pft_any_matched`, and
`pft_all_matched`. The latter requires **at least one selected track** and that
**every selected track** has an evaluable production foil with a raw saved match.
An event containing unresolved selected tracks never passes this all-track test.

Every `pft_*` vector has length `n_tracks` and identical ordering. The exceptions
are the two scalar event flags just described. The track identity is the event
plus `pft_track_product` (ART ProductID string) plus `pft_track_key`, qualified by
input-file provenance when combining datasets with overlapping event IDs.
`pft_input_slot` points into the recorded `KalSeedTags` list. `pft_mc_key` is only
an MC stub key, NOT a globally unique truth identifier; its missing sentinel is
maximum unsigned 64-bit integer. Other unavailable integers are -1 and doubles
are NaN unless their status documentation says otherwise.

Truth status codes:

| Code | Meaning |
|---|---|
| 0 | True electron production foil resolved uniquely; test evaluable |
| 1 | No matching association |
| 2 | Multiple distinct associated KalSeedMC pointers |
| 3 | Unavailable/null KalSeedMC pointer |
| 4 | Empty MC contributor list |
| 5 | Leading MC contributor is not an electron |
| 6 | Invalid birth coordinates or unavailable continuation origin |
| 7 | Birth outside every foil slab |
| 8 | Birth inside multiple foil slabs within tolerance |

## Analyze the output

```bash
python3 -m pip install -r "$PACKAGE/requirements.txt"
python3 "$PACKAGE/analyze_production_foil_match.py" results/ext.*.root \
  --json results/summary.json --tracks-csv results/tracks.csv --show-tracks 10
```

The script prints total processed events; configured input tracks; downstream
electrons; evaluable tracks; tracks with raw and usable production-foil matches;
unresolved/missing cases; any/all event counts; per-foil and per-run totals; and
raw-entry multiplicities. It checks vector alignment, per-event counts, status
sentinels, and the completed-job summaries. Integrity warnings return exit code 2.
It reads bounded chunks, with event-wise counting to keep the statistical unit clear.

The two principal fractions are:

- matched / all selected downstream reco electrons: presence yield, includes
  unresolved truth in the denominator;
- matched / evaluable selected downstream reco electrons: conditional stored-foil
  presence fraction.

The event report gives counts and fractions for any, all, and no selected tracks
matched, with denominators labeled as either events containing selected tracks
or all processed events. The all-match category requires at least one selected
track; unresolved selected tracks prevent an all-match result. The no-match
fraction over all processed events includes events with zero selected tracks.
The selected-event categories (all, some but not all, and none) exclude those
zero-selected events. JSON includes `event_categories` and `proportions`; each
proportion records its numerator, denominator, and fraction on a 0-to-1 scale
(`null` for a zero denominator).

Older ROOT files without `schema_version` are accepted with a metadata warning
after required branches are validated. Event consistency and summary checks
still apply; explicit unsupported schema versions are rejected.

Neither is a generator-level reconstruction efficiency. All counts are unweighted.
No POT, livetime, generated-event count or event weight is guessed when a generator
omits that information. The same truth electron can have multiple distinct fits;
these are track counts, not unique truth-particle counts. Do not add files with
overlapping processed events unless that duplication is intentional. The script
rejects repeated identical filenames but does not deduplicate cross-file events.

After ROOT merging, summary and run records remain one row per contributing job;
the script sums counts before forming ratios. If geometry differs between files,
interpret the aggregate foil-index table only after checking the saved foil geometry.

## EventNtuple reference and API sources

Reviewed against public Mu2e source on 2026-11-20; native compatibility remains a
release-specific build check. EventNtuple is a design reference, not a dependency:

- [EventInfo.hh](https://github.com/Mu2e/EventNtuple/blob/main/inc/EventInfo.hh): run/subrun/event identifiers. Generator/beam-specific fields are deliberately not fabricated.
- [TrkInfo.hh](https://github.com/Mu2e/EventNtuple/blob/main/inc/TrkInfo.hh): particle hypothesis, active hits, fit quality and surface counts.
- [TrkSegInfo.hh](https://github.com/Mu2e/EventNtuple/blob/main/inc/TrkSegInfo.hh): surface ID/index, in-bounds and gap distinctions.
- [EventNtupleMaker](https://github.com/Mu2e/EventNtuple/blob/main/src/EventNtupleMaker_module.cc): event-based vector branches and separate summary information.
- [InfoMCStructHelper](https://github.com/Mu2e/EventNtuple/blob/main/src/InfoMCStructHelper.cc): leading associated SimPartStub and global birth coordinates.
- [KalSeedMC.hh](https://github.com/Mu2e/Offline/blob/main/MCDataProducts/inc/KalSeedMC.hh): ART associations and stored MC contributor representation.
- [KalIntersection.hh](https://github.com/Mu2e/Offline/blob/main/RecoDataProducts/inc/KalIntersection.hh): saved intersection accessors.
- [SurfaceStep.hh](https://github.com/Mu2e/Offline/blob/main/MCDataProducts/inc/SurfaceStep.hh): optional MC surface records.
- [KinKalGeomMaker.cc](https://github.com/Mu2e/Offline/blob/main/GeometryService/src/KinKalGeomMaker.cc): foil surface index is geometry vector index.
- [TargetFoil.hh](https://github.com/Mu2e/Offline/blob/main/StoppingTargetGeom/inc/TargetFoil.hh): actual finite foil geometry.

## Validation and limits

Locally executed: seven Python tests of the actual event reducer and runner naming/
collision/dry-run behavior; C++17 helper tests compiled with `-Wall -Wextra -Werror`
for finite slabs, holes, tolerance, rotated normals, invalid input, exact indices,
and repeated saved records. Python source compilation and command help checks.

This environment has no Mu2e/ART or ROOT installation. Attempts to install uproot
and awkward were unsuccessful. Therefore **the ART module has not been compiled
or run**, and **ROOT serialization/deserialization has not been exercised here**.
The Python counting engine is tested independently of its thin uproot I/O layer.
No native or physics validation is claimed. A matching-release build and small
real-input run are required before a large analysis.

On the Mu2e machine:

1. Build the plugin in the matching release; check the resolved FHiCL and tags.
2. Run 20 events with the runner, then the Python reader. Confirm summary checks.
3. Manually inspect at least a raw match, an evaluable zero, and unresolved truth:
   the stored `ST_Foils` indices should reproduce `pft_n_saved` exactly.
4. Check the saved foil geometry and `birth_source` against the production setup.
5. Confirm unknown direction, missing inputs, association failures and invalid
   foil indices are understood. A file with zero processed events is valid but
   contains no physics measurement; a missing summary is a separate integrity issue.
6. Run without the event limit only after these checks.

To repeat dependency-free local tests:

```bash
python3 -m unittest discover -s "$PACKAGE/tests" -v
c++ -std=c++17 -Wall -Wextra -Werror "$PACKAGE/tests/test_geometry.cc" -o /tmp/pft_geometry_test
/tmp/pft_geometry_test
```

## Per-track branch reference

All names below have the prefix `pft_`.

| Name | Meaning |
|---|---|
| `input_slot` | index into KalSeedTags |
| `reco_pdg` | reconstruction mass/charge hypothesis; electron = +11 |
| `direction` | +1 downstream, -1 upstream, 0 unknown |
| `direction_source` | 1 tracker intersection, 2 saved tracker-time segment |
| `selected` | reco_pdg==11 AND direction==+1; no fit-quality cut |
| `nactive` | reconstructed active straw hits |
| `ndof` | fit degrees of freedom |
| `fit_ok` | FitOK flag, stored for diagnostics only |
| `n_intersections` | ALL stored surface records, including non-target |
| `n_stored_foil` | ALL ST_Foils records, repeated passages retained |
| `n_unique_foil` | distinct ST_Foils indices stored |
| `n_invalid_foil_index` | records with index outside current geometry |
| `truth_status` | enum documented above and in README |
| `mc_pdg` | leading associated MC contributor's PDG |
| `mc_nactive` | active hits credited to that contributor |
| `birth_source` | 0 unavailable, 1 stub, 2 resolved origin SimParticle |
| `sim_identity_status` | 0 unavailable, 1 verified, 2 fingerprint mismatch, 3 unavailable continuation |
| `production_foil` | geometry VECTOR index, -1 when unresolved |
| `n_foil_candidates` | birth point compatible with this many foil slabs |
| `n_saved` | raw entries with exact ST_Foils + production index; -1 unknown |
| `n_inbounds` | matching entries with inBounds()==true |
| `n_usable` | matching entries in bounds AND !gap() |
| `has_saved` | -1 unknown, 0 none, 1 one or more raw matches |
| `has_usable` | -1 unknown, 0 none, 1 one or more usable matches |
| `mc_step_status` | 0 disabled/missing, 1 available + verified identity, 2 unresolved identity |
| `n_mc_production_steps` | saved SurfaceSteps for SAME matched particle and birth foil; -1 unavailable |
| `chisq` | fit chi square |
| `fitcon` | fit consistency |
| `mc_active_fraction` | matched MC active hits / reco active hits, NaN if zero |
| `birth_x` | global Mu2e birth coordinate, mm |
| `birth_y` | global Mu2e birth coordinate, mm |
| `birth_z` | global Mu2e birth coordinate, mm |
| `birth_pz` | initial physical momentum, MeV/c; separates direct/reflected birth |

