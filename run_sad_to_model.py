"""Unified SAD -> density modification -> model building, with audited restart."""
import argparse
import json
from pathlib import Path
import sys
import os
for _thread_key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:
    os.environ[_thread_key]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent/'src'))


def build_parser():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['sad','sequence','heavy','output']:p.add_argument('--'+name,required=True)
    p.add_argument('--native',default='',help='Optional original mean observations; blank uses selected SAD observations')
    p.add_argument('--native-labels',default='')
    p.add_argument('--auto-hand',action=argparse.BooleanOptionalAction,default=None,help='Resolve both hands by masked work-only three-cycle sequence tracing; no Rfree selection')
    p.add_argument('--refinement-prior',choices=['original_sad','dm_phifom'],default=None)
    p.add_argument('--per-round-cleanup',action=argparse.BooleanOptionalAction,default=False,help='Opt-in single-copy exact-sequence/work-map cleanup before each refinement; original model retained on refusal')
    p.add_argument('--canonical-dm-seed',action=argparse.BooleanOptionalAction,default=False,help='Opt-in map-only phase0.001deg/FOM1e-6 precision contract; original P+ results unchanged')
    p.add_argument('--phase-blur-scale',type=float,default=None,help='Opt-in DM phase restraint confidence scale, paired with --phase-blur-b')
    p.add_argument('--phase-blur-b',type=float,default=None,help='Opt-in resolution-dependent DM phase restraint blurring B')
    p.add_argument('--building-recipe',choices=['legacy','ccp4','pipeline'],default=None,help='pipeline runs the same CCP4 buccaneer_pipeline builder as the reference route')
    p.add_argument('--input-columns',action=argparse.BooleanOptionalAction,default=None)
    p.add_argument('--fpp',default='',help='Legacy explicit factors for reproducibility; new runs can use --elements and mandatory --wavelength')
    p.add_argument('--elements',default='',help='Heavy-atom element symbols, e.g. Se or Se,S; computes theoretical factors offline from explicit wavelength')
    p.add_argument('--auto-fpp',action=argparse.BooleanOptionalAction,default=False)
    p.add_argument('--reference',default='')
    p.add_argument('--ccp4-root',default='',help='User-supplied CCP4 installation root (containing bin/ and lib/data/), e.g. /Applications/ccp4-9')
    p.add_argument('--runtime',default='',help=argparse.SUPPRESS)  # Backward-compatible alias, equivalent to --ccp4-root
    p.add_argument('--labels',default='')
    p.add_argument('--build-model',action=argparse.BooleanOptionalAction,default=True,
                   help='Enable Buccaneer model building and refinement. --no-build-model stops after DM')
    p.add_argument('--method',choices=['pplus_internal','pplus_external','pplus_bundled','pplus_trust','likelihood','pplus'],
                   metavar='{pplus_internal,pplus_external}',default=None,
                   help='Internal P+ is the default. External P+ imports --observation-prior when supplied or runs Phaser')
    p.add_argument('--solvent-fraction',type=float)
    p.add_argument('--aoe',type=float,default=.5)
    p.add_argument('--triplet-weight',type=float,default=.1)
    p.add_argument('--kmin',type=float,default=.03)
    p.add_argument('--max-neighbors',type=int,default=600)
    p.add_argument('--max-per-target',type=int)
    p.add_argument('--rank-fit',action='store_true')
    p.add_argument('--observation-prior',default='',help='Optional original Phaser SAD likelihood MTZ for external P+')
    p.add_argument('--composition-sequence',default='',help='Optional matching sequence with explicit (MSE) residues')
    p.add_argument('--wavelength',type=float,default=None)
    p.add_argument('--trust-kl',type=float,default=.0005)
    p.add_argument('--trust-cleanup',action=argparse.BooleanOptionalAction,default=None)
    p.add_argument('--trust-work-weight',action=argparse.BooleanOptionalAction,default=None,help='Work-only pilots choose post-cleanup restraint weight; enabled for new default runs')
    p.add_argument('--trust-wang-radius',type=float,default=None,help='New default profile uses8 Angstrom; explicit historical routes retain14')
    p.add_argument('--trust-stability',action=argparse.BooleanOptionalAction,default=False,help='Opt-in disjoint-relation stability shrinkage of genuine P+ updates')
    p.add_argument('--trust-partial-cleanup',action=argparse.BooleanOptionalAction,default=None,help='Work-map/sequence-anchored cleanup; enabled for new default runs')
    p.add_argument('--dm-engine',choices=['parrot','handdm'],default='handdm',help='Density-modification engine (default: OASIS-DM)')
    p.add_argument('--internal-dm-backend', choices=('mlhl', 'handdm'),
                   help='pplus_internal DM backend. handdm uses the P+ seed and original SAD HL')
    p.add_argument('--refine-engine',choices=['refmac','minirefmac'],default='minirefmac',help='Refinement engine (default: OASIS-Refine)')
    p.add_argument('--refine-b-scale',type=float,help='OASIS-Refine B-factor optimizer scale in square angstroms')
    p.add_argument('--refine-profile', choices=('standard', 'retain-dm'),
                   help='OASIS-Refine settings for the pipeline building recipe')
    p.add_argument('--select-work-round', action=argparse.BooleanOptionalAction, default=None,
                   help='Return the pipeline building round with the lowest R-work')
    p.add_argument('--final-amplitude-refine', action=argparse.BooleanOptionalAction, default=None,
                   help='Refine the selected pipeline model against amplitudes with OASIS-Refine')
    p.add_argument('--handdm-script',default='',help='Explicit handdm_v2.py path; blank searches the standard deployment locations')
    p.add_argument('--handdm-hist-lib',default='',help='Explicit histogram library for handdm; blank searches the standard locations')
    p.add_argument('--minirefmac-root',default='',help='Explicit minirefmac deployment root; blank searches the standard locations')
    p.add_argument('--dm-solvent',type=float,default=None,help='Override the sequence-estimated solvent content for density modification')
    p.add_argument('--dm-mask-radius',type=float,default=3.0,help='Solvent-mask filter radius in Angstrom')
    p.add_argument('--dm-anisotropy',action=argparse.BooleanOptionalAction,default=True,help='Anisotropic scaling correction during density modification')
    p.add_argument('--feedback-cycles',type=int,default=0,help='Work-only trace -> model Fcalc -> density-modification feedback cycles')
    p.add_argument('--trace-resolution',type=float,default=2.0,help='Resolution used for the partial-model tracing step')
    p.add_argument('--dm-executable',default='',help='Explicit cparrot path; blank searches the runtime and PATH')
    p.add_argument('--fcalc',choices=['fc','fc_all','refined'],default='fc',help='Partial-model structure factors used by the trace feedback: fc = FC/PHIC with REFMAC overall-B undone (default, conventional Fcalc scale); fc_all = FC_ALL/PHIC_ALL with bulk solvent; refined = FC_ALL_LS/PHIC_ALL_LS')
    p.add_argument('--build-semet',action='store_true')
    p.add_argument('--copies',default='auto',help='Number of copies of the sequence file in the ASU: a positive integer, or auto (default; first read the Chains annotation in the RCSB FASTA header, otherwise take the minimum copy number from a Matthews solvent content of 20–65%%)')
    for name,default in [('phase-cycles',5),('dm-cycles',None),('rounds',5),('cycles',10),('free-value',0),('seed',20261023)]:
        p.add_argument('--'+name,type=int,default=default)
    p.add_argument('--feedback-endpoints',default='',help='Comma-separated feedback round numbers (e.g. 2,3): run the fixed protocol once per value, then select by work-set R; R-free is never read')
    p.add_argument('--dm-solvents',default='',help='Solvent contents paired with --feedback-endpoints, comma-separated; auto means estimated from the sequence (e.g. auto,0.5)')
    p.add_argument('--resume',action='store_true')
    p.add_argument('--check',action='store_true',help='Read-only preflight and plan; create no output')
    return p


def main(argv=None):
    p=build_parser()
    args=vars(p.parse_args(argv));resume=args.pop('resume');check=args.pop('check')
    if args.get('ccp4_root'):
        if args.get('runtime'):
            p.error('--ccp4-root and --runtime cannot be specified together; they are equivalent, choose either one')
        args['runtime']=args['ccp4_root']
    args.pop('ccp4_root',None)
    endpoints=[int(x) for x in str(args.pop('feedback_endpoints') or '').replace(' ','').split(',') if x]
    solvents=[]
    for token in str(args.pop('dm_solvents') or '').replace(' ','').split(','):
        if not token:continue
        if token=='auto':solvents.append(None)
        else:
            try:solvents.append(float(token))
            except ValueError:p.error('--dm-solvents must be auto or a number between 0 and 1')
    if args['copies']!='auto':
        try:args['copies']=int(args['copies'])
        except ValueError:p.error('--copies must be a positive integer or auto')
    from phasebuild.sad_pipeline import INTERNAL_WORKFLOW,resolve_public_method,validate,stage_plan,run_pipeline
    new_default=args['method'] is None
    external=args['method']=='pplus_external'
    if external and args['dm_solvent'] is None:
        args['dm_solvent']='auto'
    if new_default or external:
        for key,value in INTERNAL_WORKFLOW.items():
            if external and key in ('method','internal_dm_backend'):
                continue
            if args.get(key) is None:
                if key in ('refine_profile','select_work_round','final_amplitude_refine') and (
                        not args['build_model'] or args['building_recipe'] != 'pipeline' or
                        (key != 'select_work_round' and args['refine_engine'] != 'minirefmac')):
                    continue
                args[key]=value
    historical=dict(internal_dm_backend='mlhl', input_columns=False, max_per_target=96,
                    trust_cleanup=True, refine_profile='standard', select_work_round=False,
                    final_amplitude_refine=False)
    for key,value in historical.items():
        if args[key] is None:args[key]=value
    args['method']=resolve_public_method(args['method'],args['observation_prior'])
    profile=not external and args['method']=='pplus_bundled' and (bool(args['elements']) or args['auto_fpp'])
    if args['auto_hand'] is None:args['auto_hand']=profile and args['build_model']
    if args['refinement_prior'] is None:args['refinement_prior']='dm_phifom' if profile else 'original_sad'
    if args['building_recipe'] is None:args['building_recipe']='pipeline' if profile else 'legacy'
    if args['dm_cycles'] is None:args.pop('dm_cycles')
    if profile and not args['fpp']:args['auto_fpp']=True
    for flag in ['trust_work_weight','trust_partial_cleanup']:
        if args[flag] is None:args[flag]=profile and args['build_model']
    if args['trust_wang_radius'] is None:args['trust_wang_radius']=8. if profile else 14.
    cfg=validate(args)
    if check:
        if Path(cfg['output']).exists() and not resume:p.error('Output exists; choose a new directory')
        print(json.dumps(dict(config=cfg,stages=stage_plan(cfg),output_created=False),indent=2));return 0
    if not endpoints:
        report=run_pipeline(cfg,resume=resume)
        print(json.dumps({'status':report['status'],'primary_model':report['primary_model'],
                          'dm_phases':report['dm_phases']},indent=2));return 0
    # Fixed-endpoint portfolio: every endpoint is a predeclared protocol, and the
    # retained one is chosen by the final work-set R only.
    root=Path(cfg['output']);runs=[]
    grid=[(fb,solvent) for fb in endpoints for solvent in (solvents or [cfg.get('dm_solvent')])]
    for feedback,solvent in grid:
        sub=dict(cfg);sub['feedback_cycles']=feedback
        sub['dm_solvent']=solvent if solvent is not None else 'auto'
        tag='endpoint_fb%d%s'%(feedback,'' if solvent is None else '_s%s'%('%.2f'%solvent))
        sub['output']=str(root/tag)
        print(json.dumps({'event':'endpoint','feedback':feedback,'solvent':solvent,
                          'output':sub['output']}),flush=True)
        runs.append((feedback,solvent,tag,run_pipeline(sub,resume=False)))
    best_feedback,best_solvent,best_tag,best=min(runs,key=lambda item: item[3]['primary_metric']['r_work'])
    selection={'rule':'lowest final work-set R across the predeclared endpoint grid; R-free never read',
        'endpoints':[{'feedback':fb,'solvent':sol,'status':rep['status'],
                      'primary_metric':rep.get('primary_metric'),'output':str(root/tag)}
                     for fb,sol,tag,rep in runs],
        'selected_feedback':best_feedback,'selected_solvent':best_solvent,'selected_metric':best['primary_metric']}
    (root/'endpoint_selection.json').write_text(json.dumps(selection,indent=2)+'\n')
    print(json.dumps({'status':best['status'],'selected_feedback':best_feedback,'selected_solvent':best_solvent,
                      'primary_metric':best['primary_metric'],'primary_model':best['primary_model'],
                      'dm_phases':best['dm_phases'],'selection':str(root/'endpoint_selection.json')},indent=2))
    return 0


if __name__=='__main__':raise SystemExit(main())
