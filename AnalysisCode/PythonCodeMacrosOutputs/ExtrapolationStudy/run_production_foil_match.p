#!/usr/bin/env python3
#----------------------------------------------------------------------------------
#
# run_production_foil_match.py
#
# Purpose:
#   Run the production-foil analyzer once per supplied ART input file and retain
#   enough naming and configuration information to trace every ROOT result back
#   to its source. Run this script inside the configured Mu2e release containing
#   ProductionFoilTruthRecoMatch and the requested geometry/conditions.
#
# Output conventions:
#   mcs.owner.description.[version.]sequencer.art becomes
#   ext.owner.description.[version.]sequencer.root in the requested directory.
#   Each result also has a .root.fcl driver and a .root.log job transcript.
#   Version tokens are retained so distinct inputs do not share an output name.
#
# Usage from a terminal:
#   python3 run_production_foil_match.py mcs.owner.sample.001.art --dry-run
#   python3 run_production_foil_match.py inputs/mcs.*.art --output-dir results
#   python3 run_production_foil_match.py mcs.owner.sample.001.art \
#       --conditions sample_conditions.fcl --events 100
#
#   Repeat --track-tag to inspect several configured track collections. Empty
#   --sim-tag or --surface-step-tag values disable those optional inputs.
#   --dry-run prints commands and generated settings without creating outputs.
#
# Execution conventions:
#   Jobs run sequentially. Every output name is checked before the first job,
#   and the first failed job stops the sequence. The command is passed directly
#   to subprocess; shlex.join is used only for the readable terminal printout.
#
#----------------------------------------------------------------------------------
"""Run one Mu2e job per input ART file; preserve its entire identifying basename.

Only Python's standard library is needed. Run inside your configured Mu2e release.
No shell is used. This script sets TFileService's name through mu2e -T; the C++
analyzer itself never opens a second ROOT file or changes shared service state.
"""
import argparse
import json
from pathlib import Path
import shlex
import subprocess
import tempfile
from urllib.parse import urlsplit


#============================================================================
# Input Basenames and Output Identity
#============================================================================

def output_name(source):
    """mcs.<all identifying tokens>.art -> ext.<same tokens>.root.

    Preserve optional version tokens as well as the sequencer: dropping a version
    can create output collisions. Accept local paths and xrootd-style URLs.
    """
    # Use only the URL path for naming. The original source string, including
    # any remote host, is preserved separately in the submitted job command.
    name = Path(urlsplit(source).path).name
    if not name.startswith('mcs.') or not name.endswith('.art'):
        raise ValueError(f'Expected mcs.<identifying tokens>.art, got {name!r}')
    # Require owner, description, and sequencer; allow additional identifying
    # tokens between them without interpreting or shortening their contents.
    middle = name[4:-4]
    if len(middle.split('.')) < 3 or any(not s for s in middle.split('.')):
        raise ValueError(f'Expected owner.description.[version.]sequencer: {name}')
    return f'ext.{middle}.root'


#============================================================================
# Command-Line Configuration and Preflight Checks
#============================================================================

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs', nargs='+', help='Explicit ART paths/URLs; shell globbing is supported')
    p.add_argument('--output-dir', type=Path, default=Path('.'))
    p.add_argument('--fcl', type=Path, default=Path(__file__).with_name('ProductionFoilTruthRecoMatch.fcl'))
    p.add_argument('--conditions', type=Path, help='FHiCL overrides matching the input geometry/conditions')
    p.add_argument('--track-tag', action='append', help='Repeat for several collections; default KKDe')
    p.add_argument('--assns-tag', default='SelectReco')
    p.add_argument('--sim-tag', default='compressRecoMCs', help='Empty string disables optional resolution')
    p.add_argument('--surface-step-tag', default='compressRecoMCs', help='Empty string disables optional MC steps')
    p.add_argument('--birth-tolerance-mm', type=float, default=0.01)
    p.add_argument('--events', type=int, help='Maximum events per input (omit for all)')
    p.add_argument('--mu2e', default='mu2e', help='Executable in the configured release')
    p.add_argument('--dry-run', action='store_true', help='Print commands/configuration without running')
    args = p.parse_args(argv)
    # Reject invalid event limits and geometry tolerances before writing any
    # job files. The C++ analyzer independently validates its own tolerance.
    if args.events is not None and args.events < 0:
        p.error('--events must be nonnegative')
    import math
    if not math.isfinite(args.birth_tolerance_mm) or args.birth_tolerance_mm < 0:
        p.error('--birth-tolerance-mm must be finite and nonnegative')
    if not args.fcl.is_file():
        p.error(f'FHiCL not found: {args.fcl}')
    if args.conditions and not args.conditions.is_file():
        p.error(f'Conditions fragment not found: {args.conditions}')
    # Plan the entire batch before submitting a job. Two different input paths
    # can still collide when their identifying basenames are the same.
    try:
        outputs = [args.output_dir.resolve() / output_name(s) for s in args.inputs]
    except ValueError as exc:
        p.error(str(exc))
    if len(set(outputs)) != len(outputs):
        p.error('Inputs map to the same output basename; use separate output directories')
    # Check ALL names before running any jobs; never silently replace prior results.
    for out in outputs:
        if out.exists() or Path(str(out)+'.fcl').exists() or Path(str(out)+'.log').exists():
            p.error(f'Output or companion file already exists: {out}')
    if not args.dry_run:
        args.output_dir.mkdir(parents=True, exist_ok=True)

    #========================================================================
    # Per-Input FHiCL Driver and Mu2e Execution
    #========================================================================

    for source, out in zip(args.inputs, outputs):
        # These overrides address the named analyzer in the supplied base FHiCL.
        # InputFile is provenance metadata; the -s argument selects ART input.
        settings = {
            'KalSeedTags': args.track_tag or ['KKDe'],
            'KalSeedMCAssnsTag': args.assns_tag,
            'SimParticleTag': args.sim_tag,
            'SurfaceStepTag': args.surface_step_tag,
            'BirthToleranceMM': args.birth_tolerance_mm,
            'InputFile': source,
        }
        # Include the base job first and dataset-specific conditions second,
        # then apply explicit command-line analyzer settings last.
        # JSON encodes the strings and lists used by these FHiCL settings.
        config = '#include '+json.dumps(str(args.fcl.resolve()))+'\n'
        if args.conditions:
            config += '#include '+json.dumps(str(args.conditions.resolve()))+'\n'
        for key, value in settings.items():
            config += 'physics.analyzers.ProductionFoilTruthRecoMatch.'+key+': '+json.dumps(value)+'\n'
        # Keep the submitted driver alongside the output; includes still require
        # the same release. C++ also records its resolved module parameter set.
        driver = Path(str(out)+'.fcl')
        # -T assigns TFileService output for this job. A list of arguments keeps
        # spaces and remote URLs intact without invoking a command shell.
        cmd = [args.mu2e, '-c', str(driver), '-s', source, '-T', str(out)]
        if args.events is not None:
            cmd += ['-n', str(args.events)]
        print(shlex.join(cmd), flush=True)
        if args.dry_run:
            # Stop before driver/log creation while still showing the complete
            # generated configuration for review in the current release.
            print(config)
            continue
        driver.write_text(config)
        # Keep stderr with stdout in one per-input transcript. A failed job can
        # leave a partial ROOT file, so propagate failure and retain its log.
        with Path(str(out)+'.log').open('w') as log:
            result = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=False)
        if result.returncode:
            raise SystemExit(f'mu2e failed ({result.returncode}); inspect {out}.log. Output may be incomplete.')
        if not out.is_file():
            # A zero process status alone does not establish that the expected
            # output was produced. Require the named ROOT file as well.
            raise SystemExit(f'mu2e returned success but output is missing: {out}')
        print(f'Created {out}')

if __name__ == '__main__':
    main()

