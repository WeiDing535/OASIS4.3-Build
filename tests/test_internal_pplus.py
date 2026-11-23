"""No-suite scientific route and explicit portability boundaries."""
import json
from pathlib import Path
import subprocess
import sys
import gemmi
import numpy as np
import pytest
from test_sad_pipeline import inputs,mtz
from test_trust_workflow import trusted
from phasebuild import sad_pipeline as pipeline,internal_pplus as internal,oasis_workflow
from phasebuild.sad_bridge import prepare_sad,FLAG
from phasebuild.sad_input import read_sad_pairs,read_phase_prior


@pytest.fixture
def own(trusted):
    cfg={**trusted,'method':'pplus_internal','observation_prior':'','reference':str(Path(trusted['sad']).parent/'reference.mtz')}
    m=gemmi.read_mtz_file(cfg['sad']);a=np.array(m);d=12*np.sin(np.arange(len(a)));f=(a[:,3]+a[:,5])/2;a[:,3]=f+d/2;a[:,5]=f-d/2;m.set_data(a);m.write_to_file(cfg['sad'])
    return cfg


def test_internal_preflight_needs_no_external_suite_or_phase_file(own,monkeypatch):
    monkeypatch.setenv('OASIS_INSTALLATION_FREE','1')
    cfg=pipeline.validate(own)
    assert cfg['observation_prior']=='' and cfg['phase_cycles']==100
    stages=pipeline.stage_plan(cfg)
    assert len(stages)==6 and 'internal' in stages[1]['name'] and 'internal' in stages[2]['name']
    checked,steps=oasis_workflow.make_plan(own,Path(__file__).resolve().parents[1]);assert checked['method']=='pplus_internal'
    assert not Path(own['output']).exists()
    with pytest.raises(ValueError):pipeline.validate({**own,'method':'pplus_trust'})
    with pytest.raises(ValueError,match='does not accept external'):pipeline.validate({**own,'observation_prior':'from_phaser.mtz'})


def test_math_phase_dm_execute_no_external_program_and_keep_original_prior(own,tmp_path,monkeypatch):
    cfg=pipeline.validate({**own,'dm_cycles':1});root=tmp_path/'math';root.mkdir();phase=root/'02_sad';dm=root/'03_dm';phase.mkdir();dm.mkdir()
    prepared=root/'prepared.mtz';prepare_sad(cfg['sad'],cfg['native'],prepared,cfg['free_value']);cfg['prepared_sad']=str(prepared)
    def prohibited(*args,**kwargs):raise AssertionError('Phasing and DM must execute no external program')
    monkeypatch.setattr(subprocess,'Popen',prohibited)
    internal.phase(cfg,phase);original=(phase/'observations.mtz').read_bytes();internal.dm(cfg,dm)
    assert original==(phase/'observations.mtz').read_bytes()
    meta=json.loads((phase/'experimental.json').read_text());assert meta['Phaser_input_used'] is False and meta['mean_abs_probability_change']>0
    result=gemmi.read_mtz_file(str(dm/'map_phases.mtz'))
    assert {'F','SIGF','FWT','PHWT','PHIB','FOM','HLA','HLB','HLC','HLD'}<=set(result.column_labels())
    assert np.isfinite(np.array(result)).all()
    flags={tuple(h):v for h,v in zip(gemmi.read_mtz_file(cfg['native']).make_miller_array(),gemmi.read_mtz_file(cfg['native']).column_with_label('FreeR_flag').array)}
    assert all(flags[tuple(h)]!=cfg['free_value'] for h in result.make_miller_array())
    assert not {'phaser','mmtbx','solve_resolve'} & set(sys.modules)


def test_dm_uses_separate_seed_but_does_not_accumulate_observations(own,tmp_path):
    cfg=pipeline.validate(own);prepared=tmp_path/'prepared.mtz';prepare_sad(cfg['sad'],cfg['native'],prepared,cfg['free_value']);cfg['prepared_sad']=str(prepared)
    out=tmp_path/'phase';out.mkdir();internal.phase(cfg,out)
    data,_,_=read_sad_pairs(prepared,free_label=FLAG,free_value=cfg['free_value']);prior=read_phase_prior(out/'observations.mtz',data);before=prior.hl.copy()
    seed=gemmi.read_mtz_file(str(out/'experimental.mtz'));ph=np.deg2rad(seed.column_with_label('PHIB').array);fom=seed.column_with_label('FOM').array
    a,ca=internal.seeded_dm(data,prior,ph,fom,.45,cfg['reference'],cycles=1,random_seed=1)
    b,cb=internal.seeded_dm(data,prior,ph+.8*np.sin(np.arange(len(ph))),fom,.45,cfg['reference'],cycles=1,random_seed=1)
    np.testing.assert_array_equal(prior.hl,before);assert np.max(abs(ca-cb))>1e-4
    assert 'Original' in a.metadata['fixed_HL'] and 'never accumulated' in b.metadata['fixed_HL']


def test_oasis_dm_receives_original_hl_and_internal_pplus_seed(own, tmp_path, monkeypatch):
    from phasebuild import handdm_dm, trace_feedback

    monkeypatch.setattr(handdm_dm, 'locate', lambda *_: None)
    cfg = pipeline.validate({**own, 'internal_dm_backend': 'handdm', 'dm_cycles': 1})
    assert 'original SAD HL' in pipeline.stage_plan(cfg)[2]['name']
    prepared = tmp_path/'prepared.mtz'
    prepare_sad(cfg['sad'], cfg['native'], prepared, cfg['free_value'])
    cfg['prepared_sad'] = str(prepared)
    phase, dm = tmp_path/'02_sad', tmp_path/'03_dm'
    phase.mkdir()
    dm.mkdir()
    internal.phase(cfg, phase)
    observations = gemmi.read_mtz_file(str(phase/'observations.mtz'))
    seed = gemmi.read_mtz_file(str(phase/'experimental.mtz'))

    def fake_run(native, prior, sequence, runtime, output, **options):
        staged = gemmi.read_mtz_file(str(prior))
        assert options['dm_engine'] == 'handdm'
        for label in ('HLA', 'HLB', 'HLC', 'HLD'):
            np.testing.assert_array_equal(staged.column_with_label(label).array,
                                          observations.column_with_label(label).array)
        rows = {tuple(h): i for i, h in enumerate(seed.make_miller_array())}
        order = [rows[tuple(h)] for h in staged.make_miller_array()]
        for label in ('PHIB', 'FOM'):
            np.testing.assert_array_equal(staged.column_with_label(label).array,
                                          seed.column_with_label(label).array[order])
        return {'final_map': str(prior)}

    monkeypatch.setattr(trace_feedback, 'run', fake_run)
    internal.dm(cfg, dm)
    report = json.loads((dm/'map_phases.json').read_text())
    assert oasis_workflow._engine_label('pplus_internal', cfg, report) == 'OASIS-DM'
