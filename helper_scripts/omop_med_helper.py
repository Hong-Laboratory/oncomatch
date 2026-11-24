#! /usr/bin/env python
'''
An example helper script to extract medication orders
and medication administrations from OMOP database (parquet files) as input
for reigmen matching algorithm

Usage
-----
    python extract_meds_omop.py COHORT_FILE [OPTIONS]

    COHORT_FILE   CSV or TSV with one patient ID per row.
                  The ID column defaults to 'person_id'; override with --id-col.
                  Any extra columns are ignored (they stay in the cohort but do
                  not affect the medication query).

Required configuration (edit the CONFIG block below or pass as arguments)
-----
    --omop-base   Root directory of OMOP parquet files
                  (must contain drug_exposure/ and concept/ subdirectories)
    --drug-map    Path to drugs_culled CSV mapping OMOP/source names -> HemOnc
    --output-dir  Directory for output files  [default: same dir as cohort file]

Outputs
-------
    cohort.admins.csv          - administration records (ADMIN_TYPE_IDS)
    cohort.orders.csv          - order / prescription records (ORDER_TYPE_IDS)
    cohort.admins.summary.csv  - patient counts per drug (admins)
    cohort.orders.summary.csv  - patient counts per drug (orders)


OMOP drug_type_concept_id reference
------------------------------------
    Orders / prescriptions:
        38000177  Prescription written
        38000175  Prescription dispensed in pharmacy
        38000176  Prescription dispensed through PBM
        32839     EHR prescription issue record
    Administrations:
        581452    Physician administered drug
        38000180  Inpatient administration
        32818     EHR administration record
        32821     EHR billing record
        32825     EHR dispensing record

    Edit ORDER_TYPE_IDS / ADMIN_TYPE_IDS below if your ETL uses different ids.
    To check what values exist in your data run:
        python extract_meds_omop.py --list-type-ids --omop-base /your/path

'''

import argparse
import sys
from collections import defaultdict
from typing import Sequence,Optional,Tuple
from pathlib import Path

import duckdb,re
import pandas as pd

# ---------------------------------------------------------------------------
# CONFIG  – edit these defaults to match your environment
# ---------------------------------------------------------------------------
OMOP_BASE = Path('') ### script written for parquet files
DRUG_MAP  = Path(__file__).parent / 'drugs_culled.csv'

ORDER_TYPE_IDS = (38000177, 38000175, 38000176,32839)
ADMIN_TYPE_IDS = (581452, 38000180, 32818,32821,32825,32810)
# ---------------------------------------------------------------------------


def main(args = None):
    if args is None:
        args = parse_args()

    if args.list_type_ids:
        list_type_ids(args.omop_base)
        return

    cohort_file = Path(args.cohort_file).resolve()
    output_dir  = Path(args.output_dir).resolve() if args.output_dir \
                  else cohort_file.parent
    omop_base   = Path(args.omop_base).resolve()
    drug_map    = Path(args.drug_map).resolve()
    id_col      = args.id_col

    output_dir.mkdir(parents=True, exist_ok=True)

    # Load cohort
    sep = '\t' if cohort_file.suffix in ('.tsv', '.txt') else ','
    cohort_df = pd.read_csv(cohort_file, sep=sep)

    if id_col not in cohort_df.columns:
        sys.exit(
            f"ERROR: column '{id_col}' not found in {cohort_file}.\n"
            f"       Available columns: {list(cohort_df.columns)}\n"
            f"       Use --id-col to specify the patient ID column."
        )

    n_pts = cohort_df[id_col].nunique()
    print(f"[cohort]  {n_pts:,} unique patients from {cohort_file.name}")

    # Extract medications
    df_admin, df_orders = create_meds(
        cohort_df, omop_base=omop_base, drug_map=drug_map, cohort_pt_id=id_col
    )

    print(f"[admins]  {len(df_admin):,} rows  "
          f"({df_admin[id_col].nunique():,} patients)")
    print(f"[orders]  {len(df_orders):,} rows  "
          f"({df_orders[id_col].nunique():,} patients)")

    # ------------------------------------------------------------------
    # Write outputs
    # ------------------------------------------------------------------
    admin_file  = output_dir / 'cohort.admins.csv'
    order_file  = output_dir / 'cohort.orders.csv'
    df_admin.to_csv(admin_file,  index=False)
    df_orders.to_csv(order_file, index=False)
    print(f"[saved]   {admin_file}")
    print(f"[saved]   {order_file}")

    for df, fname in [(df_admin,  'cohort.admins.summary.csv'),
                      (df_orders, 'cohort.orders.summary.csv')]:
        summary_file = output_dir / fname
        (df.groupby('Drug', as_index=False)[id_col]
           .nunique()
           .sort_values(by=id_col, ascending=False)
           .to_csv(summary_file, index=False))
        print(f"[saved]   {summary_file}")


# ---------------------------------------------------------------------------
# Medication extraction
# ---------------------------------------------------------------------------

def create_meds(cohort_df, omop_base, drug_map, cohort_pt_id='person_id'):
    """
    Pull drug_exposure rows for the patients in cohort_df, split into
    administration and order DataFrames, map drug names to HemOnc vocabulary,
    and return (df_admin, df_orders).
    """
    hemonc_drugs = _load_name_mapping(drug_map)

    omop_base    = Path(omop_base)
    drug_exp_tbl = duckdb.read_parquet(str(omop_base / 'drug_exposure' / '*.parquet'))
    concept_tbl  = duckdb.read_parquet(str(omop_base / 'concept'       / '*.parquet'))


    con = setup_con()
    df_all = get_medication_administrations(con,hemonc_drugs,cohort_df)

    if df_all.empty:
        print("[warn]    No drug_exposure rows found for this cohort.")
        empty = _empty_med_df(cohort_pt_id)
        return empty, empty

    df_all = clean_columns(df_all)

    ### select correct route
    df_all = df_all.loc[(df_all.ROA =='IV')|(df_all.ROA =='PO')]

    # Split by drug_type_concept_id
    df_admin  = df_all.loc[df_all['drug_type_concept_id'].isin(ADMIN_TYPE_IDS)].copy()
    df_orders = df_all.loc[df_all['drug_type_concept_id'].isin(ORDER_TYPE_IDS)].copy()

    unmapped = (
        ~df_all['drug_type_concept_id'].isin(ADMIN_TYPE_IDS) &
        ~df_all['drug_type_concept_id'].isin(ORDER_TYPE_IDS)
    )
    if unmapped.any():
        ids = df_all.loc[unmapped, 'drug_type_concept_id'].value_counts().to_dict()
        print(f"[warn]    {unmapped.sum():,} rows have unrecognised "
              f"drug_type_concept_id and were dropped: {ids}")
        print("          Edit ORDER_TYPE_IDS / ADMIN_TYPE_IDS at the top of "
              "this script, or run --list-type-ids to inspect your data.")


    # Map to HemOnc names
    #df_admin  = _map_hemonc_names(df_admin,  hemonc_drugs)
    #df_orders = _map_hemonc_names(df_orders, hemonc_drugs)

    # Normalise biosimilar suffixes
    df_admin  = _normalise_names(df_admin)
    df_orders = _normalise_names(df_orders)
    return df_admin, df_orders


def clean_columns(df):
    PATIENT_ID_COLUMN = 'person_id'
    MEDICATION_NAME = 'MedicationName'
    MEDICATION_KEY = 'MedicationKey'
    ADMIN_ROUTE = 'AdministrationRoute'
    ADMIN_DATE = 'AdministrationDateKeyValue'
    ORDER_DATE = 'StartDateKeyValue'
    DOSE_COLUMN = 'minimumdose'
    DOSE_UNIT_COLUMN = 'doseunit'
    DRUG_COLUMN = 'Drug'

    df[PATIENT_ID_COLUMN] = df['person_id']
    df[DRUG_COLUMN] = df['ingredient_name']
    df[MEDICATION_NAME] = df['ingredient_name']
    df[MEDICATION_KEY] = df['ingredient_name']
    df[ADMIN_DATE] = df['medication_date']
    df[ORDER_DATE] = df['medication_date']
    df[ADMIN_ROUTE] = df['route_category']
    df['ROA'] = df['route_category']
    df[DOSE_COLUMN] = df['dose_value']
    df[DOSE_UNIT_COLUMN] = df['dose_unit']

    return df




ROUTE_PATTERNS = [
    ("IV", [r"\bintravenous\b", r"\binfusion\b", r"\biv\b", r"\binjection\b",
                       r"\bintramuscular\b", r"\bim\b", r"\bsubcutaneous\b",
                       r"\binjectable\b",r"\bsyringe\b",r"\bimplant\b"]),
    ("PO", [r"\boral\b", r"\bpo\b", r"\btablet\b", r"\bcapsule\b", r"\bcaplet\b",
              r"\bsolution\b", r"\bsuspension\b"]),
]

CONCENTRATION_RE = re.compile(
    r"(?P<num>\d+(?:\.\d+)?)\s*(?P<num_unit>mcg|µg|ug|mg|g|kg|iu|units?|%)\s*/\s*"
    r"(?P<den>\d+(?:\.\d+)?)\s*(?P<den_unit>ml|mL|l|L)\b",
    flags=re.IGNORECASE,
)

STRENGTH_RE = re.compile(
    r"(?P<val>\d+(?:\.\d+)?)\s*(?P<unit>mcg|µg|ug|mg|g|kg|iu|units?|%)\b",
    flags=re.IGNORECASE,
)
def _normalize_text(x: Optional[str]) -> Optional[str]:
    if x is None or pd.isna(x):
        return None
    s = str(x).strip()
    if not s:
        return None
    return re.sub(r"(?<=\d),(?=\d)", "", s)

def _infer_route_category(name: Optional[str]) -> Tuple[Optional[str], str]:

    text = _normalize_text(name)
    if text is None:
        return None

    low = text.lower()

    for category, patterns in ROUTE_PATTERNS:
        for pat in patterns:
            if re.search(pat, low):
                return category

    return None

def _load_name_mapping(drug_map_path):
    """
    Read drugs_culled CSV and return:
        drug2hemonc   : {source_name -> HemOnc_component_name}  (1-to-1)
        multidrug     : {source_name -> [HemOnc_name, ...]}      (1-to-many combos)

    Source names that map to more than one HemOnc component (e.g. combination
    products) are removed from drug2hemonc and kept only in multidrug so they
    get exploded into separate rows downstream.
    """
    clean_drugs     = pd.read_csv(drug_map_path)
    drug_names = list(set(clean_drugs.HemOnc_component_name.values))
    return drug_names


    drug2hemonc     = {}
    multidrug_match = defaultdict(list)

    for _, row in clean_drugs.iterrows():
        hdrug = row['HemOnc_component_name']
        if pd.isnull(row.get('UCSF_Names')):
            continue
        for src_name in row['UCSF_Names'].split(';'):
            src_name = src_name.strip()
            if not src_name:
                continue
            if src_name in drug2hemonc:
                multidrug_match[src_name].append(hdrug)
            drug2hemonc[src_name] = hdrug

    for k in multidrug_match:
        drug2hemonc.pop(k, None)

    return drug2hemonc, multidrug_match


def _map_hemonc_names(df, drug2hemonc, multidrug):
    """
    Filter df to rows whose medicationname is in our mapping, then replace
    source names with HemOnc names.  Rows for combination products are
    exploded so each component gets its own row.
    """
    if df.empty:
        return df

    single_mask = df['medicationname'].isin(drug2hemonc)
    multi_mask  = df['medicationname'].isin(multidrug)

    dfa = df.loc[single_mask].copy()
    dfa['medicationname'] = dfa['medicationname'].map(drug2hemonc)

    dfb = df.loc[multi_mask].copy()
    dfb['medicationname'] = dfb['medicationname'].map(multidrug)
    dfb = dfb.explode('medicationname')

    dropped = (~single_mask & ~multi_mask).sum()
    if dropped:
        print(f"[info]    {dropped:,} rows dropped – drug not in mapping file")

    return pd.concat([dfa, dfb], ignore_index=True)


def _normalise_names(df):
    """
    Strip four-character biosimilar suffixes (e.g. bevacizumab-awwb -> bevacizumab)
    and add a 'Drug' column used by the downstream regimen-matching module.
    """
    if df.empty:
        return df

    def _strip_biosimilar(name):
        if isinstance(name, str) and '-' in name:
            parts = name.split('-')
            if len(parts[-1]) == 4:
                return '-'.join(parts[:-1])
        return name

    df['Drug'] = df['Drug'].apply(_strip_biosimilar)
    return df


# ---------------------------------------------------------------------------
# Dose adjustment
# ---------------------------------------------------------------------------

def _adjust_admin_dose(df_admin, df_orders,
                       merge_col='medicationorderepicid'):
    """
    For each administration record, try to pull a more precise dose from the
    linked order record (matched on visit_occurrence_id / medicationorderepicid).

    Only order rows with a weight- or surface-area-normalised unit (/mg or /m2)
    are used; the lowest recorded dose per order episode is preferred.
    """
    if df_admin.empty or df_orders.empty:
        return df_admin

    precise = df_orders.loc[
        df_orders['doseunit'].str.endswith(('/mg', '/m2'), na=False)
    ].copy()

    if precise.empty:
        return df_admin

    precise = (precise
               .dropna(subset=['dose'])
               .sort_values('dose')
               .drop_duplicates(subset=[merge_col], keep='first')
               .rename(columns={'dose':    'minimumdose',
                                'doseunit': 'doseunit_order'})
               [[merge_col, 'minimumdose', 'doseunit_order']])

    df_admin = df_admin.merge(precise, on=merge_col, how='left')
    df_admin['dose']     = df_admin['minimumdose'].fillna(df_admin['dose'])
    df_admin['doseunit'] = df_admin['doseunit_order'].fillna(df_admin['doseunit'])
    df_admin.drop(columns=['minimumdose', 'doseunit_order'], inplace=True)
    return df_admin


# ---------------------------------------------------------------------------
# Utility
# ---------------------------------------------------------------------------

def _empty_med_df(id_col):
    return pd.DataFrame(columns=[
        id_col, 'drug_exposure_id', 'drug_exposure_start_date',
        'drug_exposure_end_date', 'drug_type_concept_id',
        'dose', 'doseunit', 'medicationorderepicid',
        'medicationname', 'AdministrationRoute', 'Drug',
    ])

def setup_con():
    tables = ["drug_exposure", "concept", "concept_ancestor",'drug_strength',
              'visit_occurrence', 'care_site', 'visit_occurrence_extension',
              'condition_occurrence', 'concept_relationship']

    con = duckdb.connect()
    for t in tables:
        con.execute(f"""
            CREATE VIEW {t} AS
            SELECT * FROM read_parquet('{OMOP_BASE}/{t}/*.parquet')
        """)
    return con


def list_type_ids(omop_base):
    """Print a frequency table of drug_type_concept_id values in the DB."""
    omop_base    = Path(omop_base)
    drug_exp_tbl = duckdb.read_parquet(str(omop_base / 'drug_exposure' / '*.parquet'))
    concept_tbl  = duckdb.read_parquet(str(omop_base / 'concept'       / '*.parquet'))

    query = """
        SELECT
            de.drug_type_concept_id,
            c.concept_name,
            COUNT(*)                      AS row_count,
            COUNT(DISTINCT de.person_id)  AS patient_count
        FROM drug_exp_tbl AS de
        LEFT JOIN concept_tbl AS c
          ON de.drug_type_concept_id = c.concept_id
        GROUP BY de.drug_type_concept_id, c.concept_name
        ORDER BY row_count DESC
    """
    print(duckdb.sql(query).df().to_string(index=False))


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _format_strength(row) -> Optional[str]:
    amt = row.get("amount_value")
    amt_u = _clean_text(row.get("amount_unit_name"))
    num = row.get("numerator_value")
    num_u = _clean_text(row.get("numerator_unit_name"))
    den = row.get("denominator_value")
    den_u = _clean_text(row.get("denominator_unit_name"))

    if pd.notna(amt):
        return f"{amt:g} {amt_u}".strip() if amt_u else f"{amt:g}"
    if pd.notna(num):
        if pd.notna(den):
            left = f"{num:g} {num_u}".strip() if num_u else f"{num:g}"
            right = f"{den:g} {den_u}".strip() if den_u else f"{den:g}"
            return f"{left}/{right}"
        return f"{num:g} {num_u}".strip() if num_u else f"{num:g}"
    return None


def _estimate_dose(row) -> tuple:
    """
    Returns (dose_value, dose_unit, dose_source).

    Heuristic:
    - Fixed-dose/solid products: quantity * amount_value
    - Concentration-based products: use quantity when present, otherwise use numerator_value
    - Fallback to quantity when strength is missing
    """
    qty = row.get("quantity")
    if not pd.isnull(qty): qty = abs(float(qty)) ### occasional flipped values
    dose = row.get("dose_value")
    days = row.get("days_supply")
    amt = row.get("amount_value")
    amt_u = _clean_text(row.get("amount_unit_name"))
    num = row.get("numerator_value")
    num_u = _clean_text(row.get("numerator_unit_name"))
    denom = row.get("denominator_value")
    denom_u = _clean_text(row.get("denominator_unit_name"))

    start_day = row.get("medication_date")
    end_day = row.get("medication_end_date")
    try:
        duration = max(1,(pd.to_datetime(end_day)-pd.to_datetime(start_day)).days + 1)
    except ValueError:
        duration = None

    if pd.notna(qty) and pd.notna(days):
        tnumber = round(qty / days)
    elif pd.notna(qty) and duration is not None:
        tnumber = round(qty / duration)
    else:
        tnumber = 1

    ### first choice is amount
    if pd.notna(amt) and amt_u != 'No matching concept' and amt>0:
        return float(tnumber) * float(amt), amt_u, "amount_value"
    ### next check numerator
    elif pd.notna(num) and num_u != 'No matching concept' and num>0:
        ### decide if should use numerator or quantity
        ### there are some situations for injections where quantity
        ### captures the full dose better than numerators
        if pd.notna(qty) and qty>num and duration == 1:
            return float(qty), num_u, 'quantity_over_numerator'
        return float(num),num_u, 'numerator_value'

    elif pd.notna(qty):
        return float(qty), num_u, 'quantity'
    else:
        return None,None,'missing'

    return None, None, "missing"

_route_category_from_text = _infer_route_category

def _clean_text(x: Optional[str]) -> Optional[str]:
    if x is None or pd.isna(x):
        return None
    s = str(x).strip()
    return s if s else None

def get_medication_administrations(
    con: duckdb.DuckDBPyConnection,
    medications: Sequence[str],
    cohort_df: Optional[pd.DataFrame] = None,
    drug_exposure_table: str = "drug_exposure",
    concept_table: str = "concept",
    concept_ancestor_table: str = "concept_ancestor",
    drug_strength_table: str = "drug_strength",
    person_col: str = 'person_id'
) -> pd.DataFrame:
    """
    Return one row per matched ingredient exposure with:
      - person_id
      - medication date
      - ingredient_name
      - dose_value
      - dose_unit
      - route_category (oral / iv_injectable / None)
      - raw sig
      - raw source route fields
      - structured drug_strength fields
    """
    meds = [m.strip() for m in medications if m and m.strip()]
    if not meds:
        raise ValueError("medications is empty after cleaning.")

    requested_meds = pd.DataFrame({"med_name": meds})
    con.register("requested_meds_tmp", requested_meds)

    cohort_join = ""
    if cohort_df is not None:
        if person_col not in cohort_df.columns:
            raise ValueError(f"'{person_col}' column not found in cohort_df")
        cohort_tmp = cohort_df[[person_col]].drop_duplicates().copy()
        con.register("cohort_tmp", cohort_tmp)
        cohort_join = f"JOIN cohort_tmp c ON de.{person_col} = c.{person_col}"

    query = f"""
    WITH ingredient_concepts AS (
        SELECT DISTINCT
            c.concept_id AS ingredient_concept_id,
            c.concept_name AS ingredient_name
        FROM {concept_table} c
        JOIN requested_meds_tmp rm
          ON lower(c.concept_name) = lower(rm.med_name)
        WHERE c.concept_class_id = 'Ingredient'
          AND c.standard_concept = 'S'
    ),
    strength_by_drug_and_ingredient AS (
        SELECT
            ds.drug_concept_id,
            ds.ingredient_concept_id,
            ds.amount_value,
            amount_u.concept_name AS amount_unit_name,
            ds.numerator_value,
            numerator_u.concept_name AS numerator_unit_name,
            ds.denominator_value,
            denominator_u.concept_name AS denominator_unit_name
        FROM {drug_strength_table} ds
        LEFT JOIN {concept_table} amount_u
          ON ds.amount_unit_concept_id = amount_u.concept_id
        LEFT JOIN {concept_table} numerator_u
          ON ds.numerator_unit_concept_id = numerator_u.concept_id
        LEFT JOIN {concept_table} denominator_u
          ON ds.denominator_unit_concept_id = denominator_u.concept_id
    )
    SELECT
        de.drug_exposure_id,
        de.person_id,
        de.drug_exposure_start_date AS medication_date,
        de.drug_exposure_end_date AS medication_end_date,
        de.drug_concept_id,
        de.drug_type_concept_id,
        drug.concept_name AS drug_concept_name,
        ic.ingredient_concept_id,
        ic.ingredient_name,

        de.quantity,
        de.days_supply,
        de.sig,

        de.route_concept_id,
        route.concept_name AS route_name,
        de.route_source_value,
        de.dose_unit_source_value,

        s.amount_value,
        s.amount_unit_name,
        s.numerator_value,
        s.numerator_unit_name,
        s.denominator_value,
        s.denominator_unit_name
    FROM {drug_exposure_table} de
    {cohort_join}
    JOIN {concept_ancestor_table} ca
      ON de.drug_concept_id = ca.descendant_concept_id
    JOIN ingredient_concepts ic
      ON ca.ancestor_concept_id = ic.ingredient_concept_id
    JOIN {concept_table} drug
      ON de.drug_concept_id = drug.concept_id
    LEFT JOIN {concept_table} route
      ON de.route_concept_id = route.concept_id
    LEFT JOIN strength_by_drug_and_ingredient s
      ON s.drug_concept_id = de.drug_concept_id
     AND s.ingredient_concept_id = ic.ingredient_concept_id
    """

    df = con.execute(query).df()

    if df.empty:
        df["strength_text"] = []
        df["route_category"] = []
        df["dose_value"] = []
        df["dose_unit"] = []
        df["dose_source"] = []
        return df

    df = df.copy()

    df["strength_text"] = df.apply(_format_strength, axis=1)

    df["route_category"] = df.apply(
        lambda r: (
            _route_category_from_text(r.get("route_name"))
            or _route_category_from_text(r.get("route_source_value"))
            or _route_category_from_text(r.get("drug_concept_name"))
        ),
        axis=1,
    )

    dose_rows = df.apply(_estimate_dose, axis=1, result_type="expand")
    dose_rows.columns = ["dose_value", "dose_unit", "dose_source"]
    df = pd.concat([df, dose_rows], axis=1)

    return df

def parse_args():
    p = argparse.ArgumentParser(
        prog='extract_meds_omop',
        description='Extract OMOP drug administrations and orders for a patient cohort.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    p.add_argument(
        'cohort_file',
        nargs='?',
        help='CSV/TSV cohort file with patient IDs (required unless --list-type-ids)',
    )
    p.add_argument(
        '--id-col',
        default='person_id',
        metavar='COL',
        help="Name of the patient ID column in the cohort file  [default: person_id]",
    )
    p.add_argument(
        '--omop-base',
        default=str(OMOP_BASE),
        metavar='DIR',
        help=f"Root of OMOP parquet directory  [default: {OMOP_BASE}]",
    )
    p.add_argument(
        '--drug-map',
        default=str(OMOP_BASE),
        metavar='FILE',
        help=f"HemOnc drug mapping CSV  [default: {OMOP_BASE}]",
    )
    p.add_argument(
        '--output-dir',
        default=None,
        metavar='DIR',
        help='Output directory  [default: same directory as cohort file]',
    )
    p.add_argument(
        '--list-type-ids',
        action='store_true',
        help='Print a frequency table of drug_type_concept_id values and exit '
             '(useful for verifying ORDER_TYPE_IDS / ADMIN_TYPE_IDS constants)',
    )
    args = p.parse_args()

    if not args.list_type_ids and not args.cohort_file:
        p.error('cohort_file is required unless --list-type-ids is set')

    return args


if __name__ == '__main__':
    main()
