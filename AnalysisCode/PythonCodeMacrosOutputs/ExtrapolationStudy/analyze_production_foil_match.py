#!/usr/bin/env python3
"""Print auditable unweighted counts from ProductionFoilTruthRecoMatch ROOT files.

Requires uproot >=5, awkward >=2, numpy. Reads in bounded chunks. Optional JSON
and per-track CSV preserve numerical results. No ROOT/C++ dictionaries required.
"""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import sys

STATUS = {0:'evaluable', 1:'no association', 2:'multiple associations',
          3:'unavailable KalSeedMC', 4:'empty MC contributor list',
          5:'matched truth is not an electron', 6:'invalid/unavailable birth',
          7:'birth outside all foil slabs', 8:'birth compatible with multiple foils'}
TRACK_FIELDS = ['selected','reco_pdg','direction','truth_status','production_foil',
                'n_saved','n_inbounds','n_usable','has_saved','has_usable',
                'n_stored_foil','n_invalid_foil_index','mc_step_status','n_mc_production_steps',
                'birth_source','sim_identity_status','mc_active_fraction','track_key','input_slot']
SCALAR_COUNTS = {'tracks':'n_tracks', 'selected':'n_downstream_electrons',
                 'evaluable':'n_evaluable', 'matched':'n_matched',
                 'usable':'n_usable_matched', 'missingInputs':'n_missing_inputs',
                 'anyMatched':'pft_any_matched','allMatched':'pft_all_matched'}


def empty_result():
    return {'counts':Counter(), 'selected_truth_status':Counter(),
            'saved_entry_multiplicity':Counter(), 'production_foils':defaultdict(Counter),
            'runs':defaultdict(Counter), 'files':[], 'integrity_issues':[]}


def accumulate_event(e, result):
    """Validate and count one event using only Python builtins (unit-testable).

    ROOT deserialization is deliberately kept outside this function. Counters
    are unweighted; every retained fitted track, not unique MC particle, counts.
    """
    c=Counter();c['events']=1
    n=e['n_tracks']
    for field in TRACK_FIELDS:
        if len(e['pft_'+field])!=n:raise ValueError('Misaligned track vector '+field)
    derived=Counter()
    for i in range(n):
        t={key:e['pft_'+key][i] for key in TRACK_FIELDS}
        sel=t['selected']==1;valid=t['truth_status']==0
        if sel != (t['reco_pdg']==11 and t['direction']==1):
            raise ValueError('Inconsistent downstream electron selection')
        if valid:
            if not (0<=t['n_usable']<=t['n_inbounds']<=t['n_saved']):
                raise ValueError('Inconsistent intersection counts')
            if t['has_saved']!=int(t['n_saved']>0) or t['has_usable']!=int(t['n_usable']>0):
                raise ValueError('Inconsistent presence flags')
        elif t['has_saved']!=-1 or t['n_saved']!=-1:
            raise ValueError('Unknown truth incorrectly stored as a measured count')
        derived['selected']+=sel;derived['evaluable']+=sel and valid
        derived['matched']+=sel and valid and t['n_saved']>0
        derived['usable']+=sel and valid and t['n_usable']>0
        c['electron_direction_unknown']+=t['reco_pdg']==11 and t['direction']==0
        c['upstream_electrons']+=t['reco_pdg']==11 and t['direction']==-1
        if not sel:continue
        result['selected_truth_status'][t['truth_status']]+=1
        c['selected_no_stored_foils']+=t['n_stored_foil']==0
        c['selected_invalid_foil_indices']+=t['n_invalid_foil_index']>0
        c['selected_sim_identity_mismatch']+=t['sim_identity_status']==2
        c['selected_stub_birth']+=t['birth_source']==1
        c['selected_active_fraction_above_one']+=t['mc_active_fraction']>1
        if valid:
            raw=t['n_saved'];usable=t['n_usable']
            result['saved_entry_multiplicity'][raw]+=1
            fc=result['production_foils'][str(t['production_foil'])]
            fc['evaluable']+=1;fc['matched']+=raw>0;fc['usable']+=usable>0
            c['matched_only_unusable']+=raw>0 and usable==0
            if t['mc_step_status']==1:
                c['mc_steps_available']+=1
                c['mc_steps_positive']+=t['n_mc_production_steps']>0
                c['mc_steps_zero']+=t['n_mc_production_steps']==0
    for key in ['selected','evaluable','matched','usable']:
        if derived[key]!=e[SCALAR_COUNTS[key]]:raise ValueError('Inconsistent event counter '+key)
    any_match=int(derived['matched']>0)
    all_match=int(derived['selected']>0 and derived['matched']==derived['selected'])
    if e['pft_any_matched']!=any_match or e['pft_all_matched']!=all_match:
        raise ValueError('Inconsistent event match flags')
    for key,branch in SCALAR_COUNTS.items():c[key]=e[branch]
    c['zeroSelected']=int(derived['selected']==0)
    c['duplicate_ptrs_removed']=e['n_duplicate_ptrs']
    c['events_missing_assns']=int(e['assns_available']==0)
    result['counts'].update(c)
    rc=result['runs'][str(e['run'])];rc['events']+=1
    for key in SCALAR_COUNTS:rc[key]+=c[key]
    return c


def analyze(paths, module='ProductionFoilTruthRecoMatch', csv_path=None, show_tracks=0):
    import awkward as ak
    import uproot
    result=empty_result();shown=0
    csv_file=open(csv_path,'w',newline='') if csv_path else None
    fields=['file','run','subrun','event']+TRACK_FIELDS
    writer=csv.DictWriter(csv_file,fieldnames=fields) if csv_file else None
    if writer:writer.writeheader()
    try:
        for path in paths:
            local=Counter()
            with uproot.open(path) as f:
                root=f[module]
                if 'schema_version' in root:
                    if root['schema_version'].member('fTitle') != '1':
                        raise ValueError(f'{path}: unsupported schema_version')
                else:
                    print(
                        f'WARNING: {path}: schema_version missing; '
                        'checking required branches and event consistency.',
                        file=sys.stderr,
                    )

                expressions=['run','subrun','event',*SCALAR_COUNTS.values(),
                             'n_duplicate_ptrs','assns_available']
                expressions+=['pft_'+x for x in TRACK_FIELDS]

                if 'events' not in root:
                    raise ValueError(f'{path}: missing events tree')
                missing = set(expressions) - set(root['events'].keys())
                if missing:
                    raise ValueError(
                        f'{path}: missing required event branches: {sorted(missing)}'
                    )

                if 'summary' in root:
                    required_summary = {'events', 'zeroSelected', *SCALAR_COUNTS}
                    missing = required_summary - set(root['summary'].keys())
                    if missing:
                        raise ValueError(
                            f'{path}: missing summary branches: {sorted(missing)}'
                        )

                for a in root['events'].iterate(expressions=expressions,step_size='50 MB',library='ak'):
                    for e in ak.to_list(a):
                        local.update(accumulate_event(e,result))
                        if writer or shown<show_tracks:
                            for i in range(e['n_tracks']):
                                row={'file':str(path),**{k:e[k] for k in ['run','subrun','event']},
                                     **{k:e['pft_'+k][i] for k in TRACK_FIELDS}}
                                if writer:writer.writerow(row)
                                if shown<show_tracks:print(json.dumps(row,allow_nan=True));shown+=1
                if 'summary' not in root or root['summary'].num_entries==0:
                    result['integrity_issues'].append(f'{path}: no completed-job summary; output may be partial')
                else:
                    s=root['summary'].arrays(library='np')
                    for key in ['events','zeroSelected',*SCALAR_COUNTS]:
                        if int(sum(s[key]))!=local[key]:
                            result['integrity_issues'].append(f'{path}: summary mismatch for {key}')
            result['files'].append({'file':str(path),**dict(local)})
    finally:
        if csv_file:csv_file.close()
    return result


def print_report(r):
    c=Counter(r['counts'])
    def line(label,key): print(f'{label:62s} {c[key]:12,d}')
    line('Total processed events','events')
    line('Total distinct input track pointers (configured collections)','tracks')
    line('Downstream reconstructed electron tracks','selected')
    line('  With evaluable truth production foil','evaluable')
    line('  With >=1 saved production-foil intersection [PRIMARY]','matched')
    line('  With >=1 in-bounds, non-gap production-foil intersection','usable')
    print(f'{"  Evaluable but no saved production-foil intersection":62s} {c["evaluable"]-c["matched"]:12,d}')
    print(f'{"  Truth production foil unresolved":62s} {c["selected"]-c["evaluable"]:12,d}')
    for label,key in [
        ('Events with no selected downstream electrons','zeroSelected'),
        ('Events with at least one matched selected track','anyMatched'),
        ('Events with ALL selected tracks evaluable and matched','allMatched'),
        ('Reco electrons with unknown tracker direction','electron_direction_unknown'),
        ('Reco upstream electrons','upstream_electrons'),
        ('Selected tracks with no ST_Foils entries at all','selected_no_stored_foils'),
        ('Selected tracks with raw matches but no usable match','matched_only_unusable'),
        ('Missing configured input collections (event x tag)','missingInputs'),
        ('Duplicate ART track pointers removed','duplicate_ptrs_removed'),
        ('Events without association collection','events_missing_assns'),
        ('Selected tracks with invalid saved foil indices','selected_invalid_foil_indices'),
        ('Selected tracks with SimParticle fingerprint mismatch','selected_sim_identity_mismatch'),
        ('Selected tracks using stored stub birth coordinates','selected_stub_birth'),
        ('Selected tracks with active-hit fraction above one','selected_active_fraction_above_one'),
        ('Evaluable selected tracks with optional MC steps available','mc_steps_available'),
        ('  With >=1 MC SurfaceStep in production foil','mc_steps_positive'),
        ('  With zero MC SurfaceSteps in production foil','mc_steps_zero')]:line(label,key)
    for label,den in [('All selected tracks',c['selected']),('Evaluable selected tracks',c['evaluable'])]:
        ratio=f'{100*c["matched"]/den:.4f}%' if den else 'undefined (zero denominator)'
        print(f'Saved-foil presence / {label.lower()}: {c["matched"]}/{den} = {ratio}')
    print('\nTruth status for selected tracks:')
    for key,n in r['selected_truth_status'].items(): print(f'  {key}: {STATUS.get(int(key),"UNKNOWN STATUS"):42s} {n}')
    print('\nRaw saved production-foil entry multiplicity (evaluable selected tracks):')
    for key,n in r['saved_entry_multiplicity'].items(): print(f'  {key} entries: {n} tracks')
    print('\nProduction foil index: evaluable / raw matched / usable matched')
    for foil,v in r['production_foils'].items(): print(f'  {foil}: {v["evaluable"]} / {v["matched"]} / {v["usable"]}')
    print('\nRun: events / input tracks / selected / evaluable / matched')
    for run,v in r['runs'].items():print(f'  {run}: '+ ' / '.join(str(v[k]) for k in ['events','tracks','selected','evaluable','matched']))
    print('\nCounts are unweighted and conditional on the retained input sample. No deduplication of distinct fitted tracks or of saved intersection entries is performed.')
    print('No saved entry is not proof of a physical miss. MC SurfaceStep counts need not equal reco entry counts or physical crossing counts.')
    for issue in r['integrity_issues']:print('INTEGRITY WARNING: '+issue)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('files',nargs='+',type=Path)
    p.add_argument('--module',default='ProductionFoilTruthRecoMatch')
    p.add_argument('--json',type=Path,help='Write machine-readable counters')
    p.add_argument('--tracks-csv',type=Path,help='Export all input track rows, including unselected ones')
    p.add_argument('--show-tracks',type=int,default=0,help='Print first N track records')
    args=p.parse_args(argv)
    if len({x.resolve() for x in args.files})!=len(args.files):p.error('The same input file was supplied more than once')
    for output in [args.json,args.tracks_csv]:
        if output and output.exists():p.error(f'Refusing to overwrite {output}')
    try:r=analyze(args.files,args.module,args.tracks_csv,args.show_tracks)
    except (ImportError,KeyError,ValueError,OSError) as exc:
        p.exit(2,f'Analysis failed: {exc}\nInstall dependencies with: python -m pip install -r requirements.txt\n')
    print_report(r)
    if args.json:args.json.write_text(json.dumps(r,indent=2)+'\n')
    return 2 if r['integrity_issues'] else 0

if __name__=='__main__':sys.exit(main())
