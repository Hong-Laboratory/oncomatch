import importlib.util
import os
import sys

import pytest

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_DIR not in sys.path:
    sys.path.insert(0, REPO_DIR)

from reference_data import build as build_reference_data  # noqa: E402


def _load_synthetic_module():
    path = os.path.join(REPO_DIR, 'data', 'make_synthetic.py')
    spec = importlib.util.spec_from_file_location('make_synthetic', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope='session')
def synthetic_module():
    return _load_synthetic_module()


@pytest.fixture(scope='session')
def synthetic_dir(tmp_path_factory, synthetic_module):
    """A fresh copy of the synthetic cohort (patient input files only)."""
    return synthetic_module.write(str(tmp_path_factory.mktemp('synthetic_cohort')))


@pytest.fixture(scope='session')
def reference_dir(tmp_path_factory):
    """Small reference data for the synthetic cohort, built from a hand-written snapshot (tests/reference_data.py)."""
    return build_reference_data(str(tmp_path_factory.mktemp('reference_data')))


@pytest.fixture(scope='session')
def pipeline_results(synthetic_dir, reference_dir):
    """Runs the full pipeline once on the synthetic cohort and shares the result."""
    from regimen_matching.pipeline import Pipeline
    pipeline = Pipeline(config={'pt_dir': synthetic_dir, 'db_dir': reference_dir})
    return pipeline, pipeline.run(pipeline.data_model.get_patient_ids())
