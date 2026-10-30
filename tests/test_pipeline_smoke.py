"""End-to-end smoke tests on the synthetic cohort (data/make_synthetic.py)."""
import json
import os

import pandas as pd

from regimen_matching.cli import main


def test_patients_loaded(pipeline_results):
    pipeline, _ = pipeline_results
    assert set(pipeline.data_model.get_patient_ids()) == {'SYN_FOLFOX', 'SYN_CAPE'}


def test_patient_without_drugs_is_skipped(pipeline_results):
    _, results = pipeline_results
    assert 'SYN_NODRUGS' not in results
    assert set(results) == {'SYN_FOLFOX', 'SYN_CAPE'}


def test_result_structure(pipeline_results):
    _, results = pipeline_results
    for patient_id, result in results.items():
        assert result['Pt_ID'] == patient_id
        assert isinstance(result['df_time'], pd.DataFrame)
        assert isinstance(result['df_segs'], pd.DataFrame)
        assert isinstance(result['pt_Dxs'], list)


def test_iv_regimen_identified(pipeline_results):
    _, results = pipeline_results
    segs = results['SYN_FOLFOX']['df_segs']
    assert len(segs) == 1
    assert 'FOLFOX' in segs.iloc[0]['RG_name']
    assert len(segs.iloc[0]['actual_st']) == 6  # six synthetic cycles


def test_oral_regimen_identified(pipeline_results):
    _, results = pipeline_results
    segs = results['SYN_CAPE']['df_segs']
    assert len(segs) >= 1
    assert 'Capecitabine' in segs.iloc[0]['RG_name']


def test_main_writes_json(synthetic_dir, tmp_path):
    from conftest import DB_DIR
    out_dir = str(tmp_path / 'out')
    os.makedirs(out_dir)
    main(input=synthetic_dir, output=out_dir, db_dir=DB_DIR, output_format='json')

    files = sorted(os.listdir(out_dir))
    assert files == ['patient_SYN_CAPE.json', 'patient_SYN_FOLFOX.json']
    with open(os.path.join(out_dir, 'patient_SYN_FOLFOX.json')) as f:
        data = json.load(f)
    assert {'patient_id', 'diagnoses', 'unassigned_drugs', 'timeline',
            'treatment_segments', 'metadata'} <= set(data)
    segment = data['treatment_segments'][0]
    assert {'regimen_name', 'regimen_index', 'diagnosis', 'start_day', 'end_day',
            'start_date', 'end_date', 'duration_days', 'cycles', 'holidays'} <= set(segment)
    assert len(segment['cycles']) == 6
    assert data['unassigned_drugs'] == []  # every administration was explained by the regimen
