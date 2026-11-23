"""Execute the CCP4 buccaneer_pipeline building recipe as a pipeline stage."""
import argparse
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'src'))
from phasebuild import ccp4_pipeline


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--map',required=True)
    p.add_argument('--native',required=True)
    p.add_argument('--sequence',required=True)
    p.add_argument('--runtime',required=True)
    p.add_argument('--output',required=True)
    p.add_argument('--rounds',type=int,default=5)
    p.add_argument('--free-value',type=int,default=0)
    p.add_argument('--refine-engine',choices=['refmac','minirefmac'],default='refmac',
                   help='Refinement engine: external CCP4 REFMAC, or the in-house minirefmac engine')
    p.add_argument('--refine-b-scale',type=float)
    p.add_argument('--refine-profile', choices=('standard', 'retain-dm'),
                   default='standard', help='OASIS-Refine settings for the building loop')
    p.add_argument('--select-work-round', action='store_true',
                   help='Return the completed round with the lowest R-work')
    p.add_argument('--final-amplitude-refine', action='store_true',
                   help='Refine the selected model against amplitudes with OASIS-Refine')
    p.add_argument('--minirefmac-root',default='',help='Explicit minirefmac deployment root')
    p.add_argument('--use-dm-coefficients',action='store_true')
    a=p.parse_args()
    if a.refine_profile != 'standard' and a.refine_engine != 'minirefmac':
        p.error('--refine-profile requires --refine-engine minirefmac')
    if a.final_amplitude_refine and a.refine_engine != 'minirefmac':
        p.error('--final-amplitude-refine requires --refine-engine minirefmac')
    report=ccp4_pipeline.run(a.native,a.map,a.sequence,a.runtime,a.output,
        cycles=a.rounds,free_value=a.free_value,
        refine_engine=a.refine_engine,minirefmac_root=a.minirefmac_root or None,
        use_dm_coefficients=a.use_dm_coefficients, refine_b_scale=a.refine_b_scale,
        refine_profile=a.refine_profile, select_work_round=a.select_work_round,
        final_amplitude_refine=a.final_amplitude_refine)
    print(json.dumps({'status':report['status'],'primary_metric':report['primary_metric']}))


if __name__=='__main__':main()
