'''
Defaults file for regimen_matching package

Store defaults for patient/drug naming to allow easy matching
Default is based on OMOP structure
'''
import os
from dataclasses import dataclass

### reference data shipped inside the package
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')

### hemonc.org database files (shipped in regimen_matching/data/, see docs/inputs.md)
RG_UNIQ = 'RG_uniq.pkl'
RG_MAP = 'RG_map.pkl'
DX_RG = 'Dx_RG.pkl'
PROTOCOL_RG = 'Protocol_RG.pkl'
DRUG_REF = 'drug2disease_hemonc.csv'
PROTOCOL_SIM = 'protocol.similarity.csv' ### cache, computed and written on first run if missing
CACHE_DIR_NAME = 'regimen_matching' ### fallback under ~/.cache if the database folder is read-only

### default patient input files (looked up in the --input_dir folder)
PT_COHORT_FILE = 'pt_cohort.csv'
PT_ADMIN_FILE = 'drug_admins.csv'
PT_ORDER_FILE = 'drug_orders.csv'

### Column names the pipeline reads from the patient input files.
### Required columns:
###   cohort file:  PATIENT_ID_COLUMN, DIAGNOSES_COLUMN
###   admin file:   PATIENT_ID_COLUMN, DRUG_COLUMN, MEDICATION_NAME, ADMIN_ROUTE,
###                 ADMIN_DATE, DOSE_COLUMN, DOSE_UNIT_COLUMN
###   order file:   PATIENT_ID_COLUMN, DRUG_COLUMN, MEDICATION_NAME, ADMIN_ROUTE,
###                 ORDER_DATE, DOSE_COLUMN, DOSE_UNIT_COLUMN
### Change a name here if your extract uses different headers, or list the
### mapping in ADMIN_RENAMES / ORDER_RENAMES to rename on load.
@dataclass(frozen=True)
class DataSettings:
    PATIENT_ID_COLUMN = 'person_id'
    DIAGNOSES_COLUMN = 'Diagnoses'
    MEDICATION_NAME = 'MedicationName'
    ADMIN_ROUTE = 'AdministrationRoute'
    ADMIN_DATE = 'AdministrationDateKeyValue'
    ORDER_DATE = 'StartDateKeyValue'
    DOSE_COLUMN = 'minimumdose'
    DOSE_UNIT_COLUMN = 'doseunit'
    DRUG_COLUMN = 'Drug'

### applied (if the source column is present) before the pipeline reads the files
COMMON_RENAMES = {'patientdurablekey': 'PatientDurableKey', 'medicationname': 'MedicationName',
                  'medicationkey': 'MedicationKey', 'administrationroute': 'AdministrationRoute'}
ORDER_RENAMES = {**COMMON_RENAMES, 'startdatekeyvalue': 'StartDateKeyValue'}
ADMIN_RENAMES = {**COMMON_RENAMES, 'administrationdatekeyvalue': 'AdministrationDateKeyValue',
                 'dose': 'minimumdose'}

class AlgorithmSettings:
    PO_EXTEND = 60
    PO_BREAK_LIMIT = 183
    PROTOCOL_LIMIT = 183 ### gap of >6 months, different protocol
    HOLIDAY_PENALTY = 0.2
    ZERO_CYCLE = 0.55 ### point at which adding cycles accumulates rather than decreases score
    ZERO_OFFSET = ZERO_CYCLE*2

INPUT = DataSettings()
ALGORITHM = AlgorithmSettings()


### drug edge cases
DISEASE_RESTRICTED_DRUGS = ('Ketoconazole', 'Tacrolimus', 'Megestrol', 'Estradiol', 'Octreotide', 'Everolimus',
                            'Valproate', 'Goserelin', 'Quinine', 'Sirolimus', 'Hydroxyurea','Leucovorin','Levoleucovorin')
BAD_DRUGS = ('Dexamethasone','Prednisone','Prednisolone','Methylprednisolone','Filgrastim','Folinic Acid','Pravastatin',
                'Tacrolimus','Mesna','Mycophenolate mofetil','Hydrocortisone','Omeprazole','Ciprofloxacin','Metronidazole','Ketoconazole',
                 'Doxycycline','Amoxicillin','Clarithromycin','Fluconazole','Amoxicillin','Dactinomycin','Pegfilgrastim','Denosumab',
             'Dutasteride')
MTX_IT = ('METHOTREXATE 2 MG/ML INTRATHECAL INJECTION (PEDI)', 'METHOTREXATE INTRATHECAL INJECTION',
          'METHOTREXATE INTRAVITREAL INJECTION')
ORAL_ROUTES = ('PO','Oral','Sublingual','Buccal','Feeding Tube')
IV_ROUTES = ('Intravenous','Intramuscular','Subcutaneous','Injection','IM','INJ')

### more work to be done to pull out fluorourical from hard-coding
SPECIAL_CASES = {
    'Fluorouracil': ['Fluorouracil Bolus','Fluorouracil Infusion']
}
