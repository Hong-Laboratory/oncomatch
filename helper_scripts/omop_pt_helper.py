'''
An example helper script to extract medication orders
and medication administrations from OMOP database (parquet files) as input
for regimen matching algorithm
'''

from pathlib import Path
import sys, os, shutil, gzip
import pandas as pd, numpy as np
import functools
import traceback
from joblib import Parallel, delayed
import duckdb
from typing import Sequence
from collections import defaultdict
import argparse

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR  = PROJECT_ROOT / "helper_scripts"
DATA_DIR = SCRIPTS_DIR
OMOP_FILE = SCRIPTS_DIR / 'omop_concept_list.txt'

sys.path.append(str(SCRIPTS_DIR))

OMOP_BASE = Path('')
PERSON_FILE       = OMOP_BASE / 'person/*.parquet'
DRUG_EXPOSURE     = OMOP_BASE / 'drug_exposure/*.parquet'
CONDITION_OCC     = OMOP_BASE / 'condition_occurrence/*.parquet'
CONCEPT           = OMOP_BASE / 'concept/*.parquet'


def main(args):

    if args.cohort_file is not None:
        cohort_file = Path(args.cohort_file).resolve()
    elif not args.output_dir:
        raise ValueError("If no cohort file, must set output directory")
    output_dir  = Path(args.output_dir).resolve() if args.output_dir \
                  else cohort_file.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    # Build cohort from ICD-10 codes
    if args.all_patients:
        patient_df = extractbyicd10()
    else:
        sep = '\t' if cohort_file.suffix in ('.tsv', '.txt') else ','
        patient_df = pd.read_csv(cohort_file, sep=sep)

    con = setup_con()
    omop_names = get_omop_names()
    patient_df = add_hemonc_condition_groups(patient_df,con,omop_names,
                                             output_col='hemonc_condition')
    patient_df = clean_hemonc_conditions(patient_df)

    patient_df['Diagnoses']        = patient_df['hemonc_condition'].copy()
    patient_df['hemonc_condition'] = patient_df['hemonc_condition'].apply(
        lambda x: ';'.join(x))

    outputfile = output_dir / 'cohort.diagnoses.csv'
    patient_df.to_csv(outputfile, index=False)

def setup_con():
    tables = ["drug_exposure", "concept", "concept_ancestor",
              'visit_occurrence', 'care_site', 'visit_occurrence_extension',
              'condition_occurrence', 'concept_relationship']

    con = duckdb.connect()
    for t in tables:
        con.execute(f"""
            CREATE VIEW {t} AS
            SELECT * FROM read_parquet('{OMOP_BASE}/{t}/*.parquet')
        """)
    return con

def get_omop_names():
    with open(OMOP_FILE) as f1:
        omop_terms = [x.strip() for x in f1.readlines()]
    return omop_terms

def parse_icd_file(limit_conditions=False):
    """Unchanged logic – reads your local ICD-10 mapping CSVs."""
    cancer_df  = pd.read_csv(DATA_DIR / 'cancer_conditions.csv', header=0)
    icd10_df   = pd.read_csv(DATA_DIR / 'condition2icd10.csv', index_col=0)
    if limit_conditions:
        icd10_df = icd10_df.loc[cancer_df['HemOnc_Condition']]
    icd10_df['ICD_10'] = icd10_df['ICD_10'].apply(lambda x: str(x).split(';'))
    icd10_df = manual_icd10_adjustment(icd10_df)
    icd10_df = icd10_df.explode('ICD_10')
    icd10_df = icd10_df.loc[icd10_df['ICD_10'] != 'nan']
    return icd10_df


def extractbyicd10():
    """
    Original:  DiagnosisTerminologyDim + DiagnosisEventFact (custom CDW)
    OMOP:      concept (vocabulary_id='ICD10CM') + condition_occurrence

    Returns DataFrame with columns:
        person_id, condition_start_date, condition_end_date,
        condition_occurrence_id, concept_code   (≈ icd-10 value)
    """
    icd10_df    = parse_icd_file(limit_conditions=True)
    icd10codes  = tuple(icd10_df['ICD_10'].tolist())

    concept_tbl    = duckdb.read_parquet(str(CONCEPT))
    condition_tbl  = duckdb.read_parquet(str(CONDITION_OCC))

    # Step 1: resolve ICD-10 codes to concept_ids
    # OMOP concept table: vocabulary_id='ICD10CM', concept_code = the raw code
    query = f"""
        SELECT c.concept_id, c.concept_code
        FROM concept_tbl AS c
        WHERE c.vocabulary_id = 'ICD10CM'
          AND c.concept_code IN {icd10codes}
    """
    diag_concepts = duckdb.sql(query).df()

    # Step 2: pull condition_occurrence rows for those concept_ids
    query = """
        SELECT co.person_id,
               co.condition_start_date,
               co.condition_end_date,
               co.condition_occurrence_id,
               dc.concept_code          AS value   -- keep 'value' to reuse clean_pt_diagnosis
        FROM condition_tbl  AS co
        JOIN diag_concepts   AS dc
          ON co.condition_concept_id = dc.concept_id
    """
    all_pts = duckdb.sql(query).df()
    return all_pts


def add_hemonc_condition_groups(
    patients_df: pd.DataFrame,
    con: duckdb.DuckDBPyConnection,
    hemonc_condition_names: Sequence[str],
    person_col: str = "person_id",
    condition_table: str = "condition_occurrence",
    concept_table: str = "concept",
    concept_relationship_table: str = "concept_relationship",
    concept_ancestor_table: str = "concept_ancestor",
    output_col: str = "diagnoses",
) -> pd.DataFrame:
    """
    Add a list column containing the HEMOnc condition names that apply to each patient.

    Workflow:
      1) exact match input HEMOnc names to HEMOnc concept_name
      2) map HEMOnc concept_ids -> standard SNOMED condition concepts via concept_relationship ('Maps to')
      3) expand SNOMED seeds to descendants via concept_ancestor
      4) match against condition_occurrence.condition_concept_id
    """
    if person_col not in patients_df.columns:
        raise ValueError(f"'{person_col}' column not found in patients_df")

    names = [n.strip() for n in hemonc_condition_names if n and n.strip()]
    if not names:
        raise ValueError("hemonc_condition_names is empty after cleaning.")

    patients = patients_df[[person_col]].drop_duplicates().copy()
    terms = pd.DataFrame({"term_name": names})

    con.register("patients_tmp", patients)
    con.register("requested_terms_tmp", terms)

    query = f"""
    WITH hemonc_seed_concepts AS (
        SELECT DISTINCT
            rt.term_name AS seed_name,
            c.concept_id AS hemonc_concept_id,
            c.concept_name AS hemonc_concept_name
        FROM requested_terms_tmp rt
        JOIN {concept_table} c
         ON lower(c.concept_name) = lower(rt.term_name)
    ),
    snomed_seeds AS (
        SELECT DISTINCT
            h.seed_name,
            c2.concept_id AS snomed_concept_id,
            c2.concept_name AS snomed_concept_name
        FROM hemonc_seed_concepts h
        JOIN {concept_relationship_table} cr
          ON cr.concept_id_1 = h.hemonc_concept_id
         AND cr.relationship_id = 'Maps to'
        JOIN {concept_table} c2
          ON c2.concept_id = cr.concept_id_2
        WHERE c2.domain_id = 'Condition'
    ),
    snomed_and_descendants AS (
        SELECT
            seed_name,
            snomed_concept_id AS concept_id
        FROM snomed_seeds

        UNION ALL

        SELECT
            sd.seed_name,
            ca.descendant_concept_id AS concept_id
        FROM snomed_seeds sd
        JOIN {concept_ancestor_table} ca
          ON ca.ancestor_concept_id = sd.snomed_concept_id
    ),
    matched AS (
        SELECT DISTINCT
            p.{person_col} AS person_id,
            sad.seed_name AS diagnosis_group
        FROM patients_tmp p
        JOIN {condition_table} co
          ON p.{person_col} = co.{person_col}
        JOIN snomed_and_descendants sad
          ON co.condition_concept_id = sad.concept_id
        WHERE co.condition_concept_id IS NOT NULL
          AND co.condition_concept_id <> 0
    )
    SELECT person_id, diagnosis_group
    FROM matched
    ORDER BY person_id, diagnosis_group
    """

    matched = con.execute(query).df()

    out = patients_df.copy()

    if matched.empty:
        out[output_col] = [[] for _ in range(len(out))]
        return out

    agg = (
        matched.groupby("person_id")["diagnosis_group"]
        .apply(lambda s: sorted(set(x for x in s if pd.notna(x))))
        .reset_index()
    )

    out = out.merge(agg, left_on=person_col, right_on="person_id", how="left")
    #out.drop(columns=["person_id"], inplace=True)

    out[output_col] = out["diagnosis_group"].apply(lambda x: x if isinstance(x, list) else [])
    out.drop(columns=["diagnosis_group"], inplace=True)

    return out


def clean_pt_diagnosis(all_pts, patient_key='person_id'):
    icd10_df = parse_icd_file()
    icd10_df = icd10_df.reset_index()
    icd10_df = icd10_df.groupby('ICD_10').agg(list)

    all_pts['hemonc_condition'] = all_pts['value'].map(icd10_df['HemOnc_Condition'])
    pts_collapsed = (
        all_pts[[patient_key, 'hemonc_condition']]
        .groupby(patient_key, as_index=False)['hemonc_condition']
        .agg(lambda x: list(set([yy for xx in x for yy in (xx if isinstance(xx, list) else [xx])])))
    )
    return clean_hemonc_conditions(pts_collapsed, patient_key)


def clean_hemonc_conditions(pt_cohort, patient_key='person_id'):
    supercede = {
        'T-cell lymphoma':           ['Peripheral T-cell lymphoma'],
        'Gallbladder cancer':        ['Hepatobiliary cancer'],
        'Head and neck cancer':      ['Nasopharyngeal cancer'],
        'Non-Hodgkin lymphoma':      ['Diffuse large B-cell lymphoma', 'MALT lymphoma',
                                      'Follicular lymphoma',
                                      'Primary mediastinal B-cell lymphoma'],
    }
    combine = {
        'Cholangiocarcinoma': ['Cholangiocarcinoma', 'Gallbladder cancer'],
        'Multiple myeloma':   ['Multiple myeloma', 'Plasma cell leukemia'],
        'Endometrial cancer': ['Endometrial cancer', 'Uterine cancer'],
    }
    combine_switch = {v: k for k, vs in combine.items() for v in vs}

    clean_supercede = lambda x: [xx for xx in x if not (
        xx in supercede and any(yy in x for yy in supercede[xx]))]
    clean_combine   = lambda x: [combine_switch.get(xx, xx) for xx in x]
    clean_mets      = lambda x: x if len(x) < 2 or 'Metastasis' not in x else [
        xx for xx in x if xx != 'Metastasis']

    pt_cohort['hemonc_condition'] = pt_cohort['hemonc_condition'].apply(clean_supercede)
    pt_cohort['hemonc_condition'] = pt_cohort['hemonc_condition'].apply(clean_combine)
    pt_cohort['hemonc_condition'] = pt_cohort['hemonc_condition'].apply(clean_mets)
    pt_cohort['hemonc_condition'] = pt_cohort['hemonc_condition'].apply(lambda x: list(set(x)))

    # OMOP person_id is never '-1'; keep the filter in case of bad ETL rows
    pt_cohort = pt_cohort.loc[pt_cohort[patient_key] != -1]
    return pt_cohort

def manual_icd10_adjustment(icd_df):
    extra_icd = {
        'Metastasis': ['C79.51','C78.1','C80.1','C79.9','C79.31','C78.00','C77.9',
                       'C79.89','C79.49','C79.52','C77.3','C78.6','C77.2','C77.1',
                       'C78.2','C79.2','C77.5','C77.8','C79.00','C78.7'],
        'Acute myeloid leukemia': ['C92.00','C92.01','C92.02','C92.90','C93.00'],
        'Leukemia':               ['C95.00','C91.Z0','C95.90','C91.90','C95.01','C94.80'],
        'Chronic lymphocytic leukemia': ['C91.10','C91.11','C91.12'],
        'Head and neck cancer':   ['C76.0','C77.0','C32.9','C30.0','C32.0','C31.0',
                                   'C32.1','C31.9','C31.1'],
        'Classical Hodgkin lymphoma':   ['C85.89'],
        'Uterine cancer':               ['C54.9','C55'],
        'Non-Hodgkin lymphoma':         ['C85.90','C85.80','C85.99','C85.10',
                                         'C85.81','C85.88','C85.19'],
        'Follicular lymphoma':          ['C82.90','C82.00','C82.99','C82.08','C82.18',
                                         'C82.03','C82.98','C82.01'],
        'CNS lymphoma':                 ['C83.390'],
        'Non-melanoma skin cancer':     ['C44.90'],
        'Bladder':                      ['C32.9','C66.9','C68.0'],
        'Gallbladder cancer':           ['C23'],
        'Peritoneal cancer':            ['C48.2'],
        'Retinoblastoma':               ['C69.21','C69.20','C69.22'],
        'Appendiceal tumor':            ['C18.1'],
        'Kidney Cancer':                ['C65.9','C65.1'],
        'Vaginal cancer':               ['C52'],
        'Waldenstroem macroglobulinemia': ['C88.00'],
        'Duodenal cancer':              ['C17.0','C17.9'],
        'MALT lymphoma':                ['C88.4','C88.40'],
        'Diffuse large B-cell lymphoma': ['C83.398'],
        'Myelodysplastic syndrome':     ['C94.6'],
        'Juvenile myelomonocytic leukemia': ['C93.30'],
        'Angioimmunoblastic T-cell lymphoma': ['C86.5','C85.50'],
    }
    icd_df['ICD_10'] = icd_df['ICD_10'].astype(object)
    for cl, codes in extra_icd.items():
        if cl in icd_df.index:
            icd_df.at[cl, 'ICD_10'] = icd_df.at[cl, 'ICD_10'] + codes
        else:
            icd_df.loc[cl] = {'ICD_10': codes}
    return icd_df


def parse_args():
    p = argparse.ArgumentParser(
        prog='extract_patients_omop',
        description='Extract OMOP diagnosesfor a patient cohort.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    p.add_argument(
        'cohort_file',
        nargs='?',
        help='CSV/TSV cohort file with patient IDs (required unless --all-patients)',
    )
    p.add_argument(
        '--id-col',
        default='person_id',
        metavar='COL',
        help="Name of the patient ID column in the cohort file  [default: person_id]",
    )
    p.add_argument(
        '--omop-base',
        default=str(DEFAULT_OMOP_BASE),
        metavar='DIR',
        help=f"Root of OMOP parquet directory  [default: {DEFAULT_OMOP_BASE}]",
    )
    p.add_argument(
        '--output-dir',
        default=None,
        metavar='DIR',
        help='Output directory  [default: same directory as cohort file]',
    )
    p.add_argument(
        '--all-patients',
        action='store_true',
        help='Generate cohort of all patients with cancer diagnosis rather than use existing cohort',
    )
    args = p.parse_args()

    if not args.all_patients and not args.cohort_file:
        p.error('cohort_file is required unless --all-patients is set')

    return args


if __name__ == '__main__':
    main()
