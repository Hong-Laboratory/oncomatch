"""Input validation: clear errors for missing files and columns (these fail before any heavy processing)."""
import os
import shutil

import pytest

from regimen_matching.data_model import DataModel
from regimen_matching.defaults import PT_ADMIN_FILE, PT_COHORT_FILE, INPUT


def test_missing_patient_file(tmp_path, reference_dir):
    with pytest.raises(FileNotFoundError, match=PT_COHORT_FILE):
        DataModel(pt_data_path=str(tmp_path), db_data_path=reference_dir)


def test_missing_required_column(synthetic_dir, tmp_path, reference_dir):
    bad_dir = tmp_path / 'bad'
    shutil.copytree(synthetic_dir, bad_dir)
    path = os.path.join(bad_dir, PT_ADMIN_FILE)
    with open(path) as f:
        text = f.read().replace(INPUT.DRUG_COLUMN, 'DrugX', 1)
    with open(path, 'w') as f:
        f.write(text)
    with pytest.raises(ValueError, match=INPUT.DRUG_COLUMN):
        DataModel(pt_data_path=str(bad_dir), db_data_path=reference_dir)


def test_missing_reference_data_points_to_the_build(synthetic_dir, tmp_path):
    with pytest.raises(FileNotFoundError, match='regimen-matching-data build'):
        DataModel(pt_data_path=synthetic_dir, db_data_path=str(tmp_path))
    with pytest.raises(FileNotFoundError, match='regimen-matching-data build'):
        DataModel(pt_data_path=synthetic_dir)


def test_similarity_cache_from_other_reference_data_is_recomputed(synthetic_dir, reference_dir, tmp_path):
    import shutil
    import pandas as pd
    from regimen_matching.data_model import DataModel
    database = tmp_path / 'database'
    shutil.copytree(reference_dir, database)
    stale = pd.DataFrame([[1.0, 0.0], [0.0, 1.0]], columns=[0, 1], index=[0, 1])
    stale.to_csv(database / 'protocol.similarity.csv')
    model = DataModel(synthetic_dir, str(database))
    assert model.protocol_similarity.shape == (len(model.RG_uniq), len(model.RG_uniq))
    assert pd.read_csv(database / 'protocol.similarity.csv', index_col=0).shape == model.protocol_similarity.shape
