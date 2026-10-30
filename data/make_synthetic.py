"""
Generate a tiny fully synthetic cohort for trying the pipeline and for the smoke tests.

    python data/make_synthetic.py [output_dir]      (default: data/synthetic)

Writes pt_cohort.csv, drug_admins.csv and drug_orders.csv in the input format documented in
docs/inputs.md. No real patient data is involved.
"""
import os
import sys
import datetime as dt
import pandas as pd

ADMIN_COLS = ['person_id', 'Drug', 'MedicationName', 'AdministrationRoute',
              'AdministrationDateKeyValue', 'minimumdose', 'doseunit']
ORDER_COLS = ['person_id', 'Drug', 'MedicationName', 'AdministrationRoute',
              'StartDateKeyValue', 'minimumdose', 'doseunit']


def _iso(start, offset):
    return (start + dt.timedelta(days=offset)).isoformat()


def build():
    admins, orders = [], []
    start = dt.date(2024, 1, 1)

    # Patient 1: FOLFOX for colorectal cancer, 6 cycles every 14 days (IV only)
    for cycle in range(6):
        day = cycle * 14
        for drug, dose, unit in [('Oxaliplatin', 85, 'mg/m2'), ('Leucovorin', 400, 'mg/m2')]:
            admins.append(['SYN_FOLFOX', drug, drug.upper() + ' INJECTION', 'Intravenous',
                           _iso(start, day), dose, unit])
        for d in (day, day + 1):
            admins.append(['SYN_FOLFOX', 'Fluorouracil', 'FLUOROURACIL INFUSION', 'Intravenous',
                           _iso(start, d), 1200, 'mg/m2'])

    # Patient 2: oral capecitabine for colorectal cancer, one order per 21 days (orders file only)
    for cycle in range(4):
        orders.append(['SYN_CAPE', 'Capecitabine', 'CAPECITABINE 500 MG TABLET', 'Oral',
                       _iso(start, cycle * 21), 1000, 'mg/m2'])

    # Patient 3: in the cohort file but has no matching drug records
    cohort = pd.DataFrame({
        'person_id': ['SYN_FOLFOX', 'SYN_CAPE', 'SYN_NODRUGS'],
        'Diagnoses': [str(['Colorectal cancer']), str(['Colorectal cancer']), str(['Pancreatic cancer'])],
    })
    return (cohort, pd.DataFrame(admins, columns=ADMIN_COLS), pd.DataFrame(orders, columns=ORDER_COLS))


def write(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    cohort, admins, orders = build()
    cohort.to_csv(os.path.join(out_dir, 'pt_cohort.csv'), index=False)
    admins.to_csv(os.path.join(out_dir, 'drug_admins.csv'), index=False)
    orders.to_csv(os.path.join(out_dir, 'drug_orders.csv'), index=False)
    return out_dir


if __name__ == '__main__':
    default = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'synthetic')
    print('Wrote synthetic cohort to', write(sys.argv[1] if len(sys.argv) > 1 else default))
