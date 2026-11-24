import numpy as np
import pandas as pd
import pickle
import os
import re
import ast
from .defaults import (DISEASE_RESTRICTED_DRUGS, BAD_DRUGS, MTX_IT, SPECIAL_CASES, INPUT, PROTOCOL_SIM, CACHE_DIR_NAME,
                       RG_UNIQ, RG_MAP, DX_RG, PROTOCOL_RG, DOSE_RG,
                       PT_COHORT_FILE, PT_ADMIN_FILE, PT_ORDER_FILE, ADMIN_RENAMES, ORDER_RENAMES)
from .utils import protocol_similarity,idf_weights_from_regimens,precompute_schedule_similarity
import itertools
import logging

def prepare_cycles(rg_uniq):
    cycles = rg_uniq.copy()
    cycles['Drug_list'] = cycles['iv_drug'] + cycles['po_drug']
    cycles = cycles.rename(columns={"cycle_len": "Cycle_len"})
    cycles['Removed_Drugs'] = cycles['Drug_list'].apply(lambda x: any([xx in BAD_DRUGS for xx in x]))
    for col in ['Binary_IV', 'Binary_PO', 'Binary_fuzzy']:
        cycles[col] = cycles[col].apply(lambda x: x[[yy for yy in x.columns if yy not in BAD_DRUGS]])
    for col in ['iv_drug', 'po_drug', 'Drug_list']:
        cycles[col] = cycles[col].apply(lambda x: [yy for yy in x if yy not in BAD_DRUGS])
    cycles['Cycle_score'] = cycles.apply(
        lambda x: np.sum(x.Binary_IV.values) + x.Binary_PO.shape[1] - (0.1 * x.Removed_Drugs) + x.Cycle_len * 0.01,
        axis=1)
    return cycles


def compute_protocol_similarity(cycle_data):
    weights = idf_weights_from_regimens([row for x, row in cycle_data.iterrows()])
    sim_data = precompute_schedule_similarity([row for x, row in cycle_data.iterrows()])

    sim_mat = np.zeros((cycle_data.shape[0], cycle_data.shape[0]))
    np.fill_diagonal(sim_mat, 1.0)
    drug2index = {c: set([]) for c in weights}
    for x, row in cycle_data.iterrows():
        for c in row.Binary_PO.columns: drug2index[c + '_po'].add(x)
        for c in row.Binary_fuzzy.columns: drug2index[c + '_iv'].add(x)
    for dr in drug2index:
        for ind1, ind2 in itertools.combinations(drug2index[dr], 2):
            if ind1 == ind2: continue
            if sim_mat[ind1, ind2] != 0: continue
            similarity = protocol_similarity(cycle_data.iloc[ind1], cycle_data.iloc[ind2],
                                             weights=weights, admin_similarities=sim_data)
            sim_mat[ind1, ind2] = similarity
            sim_mat[ind2, ind1] = similarity
    return pd.DataFrame(sim_mat, columns=cycle_data.index, index=cycle_data.index)


class DataModel:
    """
    Encapsulates all data loading and processing logic for the cancer treatment regimen analysis.

    This class is responsible for loading raw data files, including CSVs and pickled DataFrames,
    and then processing them to replicate the logic originally found in 'main/utils_main.py'.
    It provides a clean interface for accessing the processed data through public attributes
    and getter methods, ensuring that the data handling is centralized and reusable.

    Attributes:
        rg_uniq_df (pd.DataFrame): DataFrame containing unique regimen data.
        rg_map_df (pd.DataFrame): DataFrame mapping regimens to diseases.
        dx_rg_df (pd.DataFrame): DataFrame mapping diseases to regimens.
        example_patient_dx_file_df (pd.DataFrame): DataFrame with example patient diagnosis data.
        drug_administration_example_df (pd.DataFrame): DataFrame with example drug administration data.
        drug_orders_example_df (pd.DataFrame): DataFrame with example drug order data.
    """
    def __init__(self, pt_data_path=None,db_data_path = None):
        """
        Initializes the DataModel by loading and processing the data.

        Args:
            pt_data_path (str): The path to the directory containing the patient data files.
            db_data_path (str): The path to the directory with the reference data written by
                           regimen-matching-data build.
        """
        if pt_data_path is None:
            raise ValueError("pt_data_path is required: the folder with the patient files "
                             f"{PT_COHORT_FILE}, {PT_ADMIN_FILE} and {PT_ORDER_FILE}")
        self._check_reference_data(db_data_path)

        self.db_data_path = db_data_path
        # Load data
        self._load_data(db_data_path,pt_data_path)
        # Process data
        self._process_data()

    @staticmethod
    def _check_reference_data(db_data_path):
        required = (RG_UNIQ, RG_MAP, DX_RG, PROTOCOL_RG)
        missing = [name for name in required
                   if db_data_path is None or not os.path.isfile(os.path.join(db_data_path, name))]
        if missing:
            raise FileNotFoundError(
                f"Reference data not found{'' if db_data_path is None else ' in ' + str(db_data_path)} "
                f"(missing {', '.join(missing)}). It is built from a HemOnc download with "
                "'regimen-matching-data build --hemonc-tables <Tables folder> --out <folder>' and the "
                "folder is passed with --database_dir; see docs/reference-data.md")

    def _load_data(self, db_data_path,pt_data_path):
        """
        Loads all necessary data files from the specified directory.

        This method loads .pkl and .csv files into pandas DataFrames and stores them
        as instance attributes.

        Args:
            data_path (str): The path to the source data directory.
        """
        # Load all pkl and csv files
        with open(os.path.join(db_data_path, RG_UNIQ), 'rb') as f:
            self.rg_uniq_df = pickle.load(f)
        # RG_map.pkl: Maps protocol names to disease categories and unique identifiers
        with open(os.path.join(db_data_path, RG_MAP), 'rb') as f:
            self.rg_map_df = pickle.load(f)
        with open(os.path.join(db_data_path, DX_RG), 'rb') as f:
            self.dx_rg_df = pickle.load(f)
        with open(os.path.join(db_data_path, PROTOCOL_RG), 'rb') as f:
            self.protocol_rg_df = pickle.load(f)
        # Dose_RG.pkl (every variant's own dose frames) is written by regimen-matching-data build; older
        # reference data does not have it, and the doses of the RG_uniq rows are used instead
        self.dose_rg_df = None
        dose_file = os.path.join(db_data_path, DOSE_RG)
        if os.path.exists(dose_file):
            with open(dose_file, 'rb') as f:
                self.dose_rg_df = pickle.load(f)

        self.example_patient_dx_file_df = self._read_patient_file(pt_data_path, PT_COHORT_FILE)
        self.drug_administration_example_df = self._read_patient_file(pt_data_path, PT_ADMIN_FILE)
        self.drug_orders_example_df = self._read_patient_file(pt_data_path, PT_ORDER_FILE)
        self._check_columns(self.example_patient_dx_file_df, PT_COHORT_FILE,
                            [INPUT.PATIENT_ID_COLUMN, INPUT.DIAGNOSES_COLUMN])
        self._check_columns(self.drug_administration_example_df.rename(columns=ADMIN_RENAMES), PT_ADMIN_FILE,
                            [INPUT.PATIENT_ID_COLUMN, INPUT.DRUG_COLUMN, INPUT.MEDICATION_NAME, INPUT.ADMIN_ROUTE,
                             INPUT.ADMIN_DATE, INPUT.DOSE_COLUMN, INPUT.DOSE_UNIT_COLUMN])
        self._check_columns(self.drug_orders_example_df.rename(columns=ORDER_RENAMES), PT_ORDER_FILE,
                            [INPUT.PATIENT_ID_COLUMN, INPUT.DRUG_COLUMN, INPUT.MEDICATION_NAME, INPUT.ADMIN_ROUTE,
                             INPUT.ORDER_DATE, INPUT.DOSE_COLUMN, INPUT.DOSE_UNIT_COLUMN])

    @staticmethod
    def _read_patient_file(pt_data_path, file_name):
        path = os.path.join(pt_data_path, file_name)
        if not os.path.exists(path):
            raise FileNotFoundError(f"Patient input file not found: {path} (see docs/inputs.md)")
        return pd.read_csv(path)

    @staticmethod
    def _check_columns(df, file_name, required):
        missing = [c for c in required if c not in df.columns]
        if missing:
            raise ValueError(f"{file_name} is missing required column(s) {missing}; "
                             f"found {list(df.columns)}. Column names are set in regimen_matching/defaults.py "
                             f"(see docs/inputs.md)")

    def _process_data(self):
        """
        Processes the loaded data to replicate the logic from main/utils_main.py.

        This method performs several data transformation and cleaning steps, including:
        - Merging drug lists for each regimen.
        - Identifying and mapping multi-use drugs to specific diseases.
        - Filtering and creating lists of IV and PO drugs.
        - Cleaning and renaming columns in patient administration and order data.
        - Removing "bad drugs" and handling special cases like Fluorouracil.
        - Filtering out irrelevant drug administrations (e.g., Intrathecal).
        """
        # Replicate logic from load_RG
        self.RG_uniq = self.rg_uniq_df.copy()
        self.RG_map = self.rg_map_df.copy()
        self.Dx_RG = self.dx_rg_df.copy()
        self.Protocol_RG = self.protocol_rg_df.copy()
        # dose frames by Dose_ID, only usable together with the protocols' Dose_Options
        self.dose_frames = {}
        if self.dose_rg_df is not None and 'Dose_Options' in self.Protocol_RG.columns:
            self.dose_frames = {row.Dose_ID: (row.Dose_IV, row.Dose_PO) for row in self.dose_rg_df.itertuples()}
        
        self.RG_uniq['Drug_list'] = self.RG_uniq['iv_drug'] + self.RG_uniq['po_drug']
        self.RG_uniq = self.RG_uniq.rename(columns={"cycle_len": "Cycle_len"})

        ### create Dx hierarchy
        self.Dx_hierarchy = {}
        all_diags =  self.Dx_RG['Disease'].values
        self.dx_hierarchy_lambda = lambda full_string, sub_string: bool(re.search(r'\b{}\b'.format(re.escape(sub_string)),
                                                                            full_string, re.IGNORECASE))
        for indx in all_diags:
            sub_values = [x for x in all_diags if x!= indx and self.dx_hierarchy_lambda(x,indx)]
            self.Dx_hierarchy[indx] = sub_values

        # These are drugs like hormones, antifungals that should only be used for specific diseases
        disease_restricted_drugs = DISEASE_RESTRICTED_DRUGS
        self.multi_use_drugs = {}

        # Optimized loop for multi-use drugs
        for drug in disease_restricted_drugs:
            # Filter RG_map for rows containing the drug name
            drug_regimens = self.RG_map[self.RG_map['Name'].str.contains(drug, case=False, na=False)]
            
            # Explode the 'Diseases' column to get one row per disease
            if not drug_regimens.empty:
                all_diseases = drug_regimens['Diseases'].explode()
                unique_diseases = all_diseases.unique().tolist()
                self.multi_use_drugs[drug] = unique_diseases
            else:
                self.multi_use_drugs[drug] = []

        # Create a comprehensive list of all drugs used in the regimens
        rg_drug_list = set()
        for i in range(len(self.RG_uniq)):
            drugs_cur = self.RG_uniq.loc[i,'iv_drug'] + self.RG_uniq.loc[i,'po_drug']
            rg_drug_list = rg_drug_list.union(set(drugs_cur))
        self.all_drugs_list = list(rg_drug_list)
        
        iv_in_regimens = {drug for drugs in self.RG_uniq['iv_drug'] for drug in drugs}
        po_in_regimens = {drug for drugs in self.RG_uniq['po_drug'] for drug in drugs}
        self.drug_IV = list(iv_in_regimens.intersection(set(self.all_drugs_list)))
        self.drug_PO = list(po_in_regimens.intersection(set(self.all_drugs_list)))
        self.drug_IV = list(set(self.drug_IV).union(set(['Octreotide LAR'])))

        # Replicate logic from load_pt_data
        self.pt_dxs = self.example_patient_dx_file_df.copy()
        self.pt_dxs[INPUT.DIAGNOSES_COLUMN] = self.pt_dxs[INPUT.DIAGNOSES_COLUMN].apply(ast.literal_eval)
        self.df_admins = self.drug_administration_example_df.copy()
        self.df_admins[INPUT.DRUG_COLUMN] = self.df_admins[INPUT.DRUG_COLUMN].str.capitalize()
        self.df_orders = self.drug_orders_example_df.copy()
        self.df_orders[INPUT.DRUG_COLUMN] = self.df_orders[INPUT.DRUG_COLUMN].str.capitalize()

        self.df_orders = self.df_orders.rename(columns=ORDER_RENAMES)
        self.df_admins = self.df_admins.rename(columns=ADMIN_RENAMES)
        # doses must be floats: the timeline encodes "no dose" as the string '0.0;' (integer doses broke this)
        for df in (self.df_admins, self.df_orders):
            df[INPUT.DOSE_COLUMN] = pd.to_numeric(df[INPUT.DOSE_COLUMN], errors='coerce').astype(float)

        # Filter out non-oncology and supportive care drugs
        bad_drugs = BAD_DRUGS
        self.all_drugs_list = [i for i in self.all_drugs_list if i not in bad_drugs]
        # Handle special case for Fluorouracil,
        # which can be administered as a bolus or infusion
        for drug in SPECIAL_CASES:
            if drug in self.all_drugs_list:
                self.all_drugs_list.extend(SPECIAL_CASES[drug])

        self.df_admins = self.df_admins[self.df_admins[INPUT.DRUG_COLUMN].isin(self.all_drugs_list)].reset_index(drop=True)
        self.df_orders = self.df_orders[self.df_orders[INPUT.DRUG_COLUMN].isin(self.all_drugs_list)].reset_index(drop=True)
        self.df_admins = self.df_admins[self.df_admins[INPUT.MEDICATION_NAME].isin(MTX_IT)==False].reset_index(drop=True)
        self.df_orders = self.df_orders[self.df_orders[INPUT.MEDICATION_NAME].isin(MTX_IT)==False].reset_index(drop=True)

        self.df_admins = self.df_admins[self.df_admins[INPUT.ADMIN_ROUTE]!='Intrathecal'].reset_index(drop=True)


        combined_pt = np.concatenate([self.df_admins[INPUT.PATIENT_ID_COLUMN].unique(),
                                      self.df_orders[INPUT.PATIENT_ID_COLUMN].unique()])
        _, idx = np.unique(combined_pt, return_index=True)
        logging.info(f"Loaded {self.pt_dxs.shape[0]} cohort rows, {self.df_admins.shape[0]} administrations, {self.df_orders.shape[0]} orders")

        self.pt_list = combined_pt[np.sort(idx)]
        self.pt_dxs = self.pt_dxs[self.pt_dxs[INPUT.PATIENT_ID_COLUMN].isin(self.pt_list)].reset_index(drop=True)


        bad_idx = [i for i in range(len(self.df_orders)) if not isinstance(self.df_orders.loc[i,INPUT.ORDER_DATE],str)]
        self.df_orders = self.df_orders.drop(bad_idx).reset_index(drop=True)

        #### need to filter out the bad_drugs from the protocols as well
        fix_df_columns = ['Binary_IV','Binary_PO','Binary_fuzzy']
        fix_list_columns = ['iv_drug','po_drug','Drug_list']
        self.RG_uniq['Removed_Drugs'] = self.RG_uniq['Drug_list'].apply(lambda x: any([xx in BAD_DRUGS for xx in x]))
        for col1 in fix_df_columns:
            self.RG_uniq[col1] = self.RG_uniq[col1].apply(lambda x: x[[yy for yy in x.columns if yy not in
                                                                       BAD_DRUGS]])
        for col2 in fix_list_columns:
            self.RG_uniq[col2] = self.RG_uniq[col2].apply(lambda x: [yy for yy in x if yy not in
                                                                       BAD_DRUGS])
        self.score_cycles()


        #### parse the protocol data
        id_to_index = {v: k for k, v in self.rg_uniq_df["ID"].items()}
        id_to_index[None] = None
        self.protocol_rg_df["Index_Order"] = self.protocol_rg_df["Cycle_Order"].apply(
            lambda t: tuple(id_to_index[name] for name in t)
        )
        exploded = self.protocol_rg_df.reset_index()[["index", "Index_Order"]].explode("Index_Order")
        self.cycle2protocol = (
                exploded
                .groupby("Index_Order")["index"]
                .apply(set)
                .to_dict()
            )

        # load/create protocol similarity scores
        self._load_protocol_similarity()

        # create hormone/GnRH databases
        self.GnRH_regimens = self.RG_uniq.loc[self.RG_uniq['GnRH_Regimen']]
        self.hormone_regimens = self.RG_uniq.loc[self.RG_uniq['Hormone_Regimen']]
        self.supportive_regimens = self.RG_uniq.loc[self.RG_uniq['Supportive_Regimen']]

    # load/create regimen similarities
    def _load_protocol_similarity(self):
        # the cache lives next to the database files; if that folder is read-only
        # (e.g. a system-wide install) fall back to the user's cache folder
        user_cache = os.path.join(os.path.expanduser('~'), '.cache', CACHE_DIR_NAME)
        candidates = [os.path.join(self.db_data_path, PROTOCOL_SIM), os.path.join(user_cache, PROTOCOL_SIM)]
        file = next((f for f in candidates if os.path.exists(f)), None)
        self.protocol_similarity = None
        if file is not None:
            cached = pd.read_csv(file,index_col = 0)
            if cached.shape == (len(self.RG_uniq), len(self.RG_uniq)):
                self.protocol_similarity = cached
            else:
                logging.warning("%s has %s rows but the reference data has %d cycle templates (it was made from "
                                "other reference data); recomputing it", file, cached.shape[0], len(self.RG_uniq))
        if self.protocol_similarity is None:
            logging.warning("Computing the protocol similarity matrix (one-time, takes a few minutes)")
            self.protocol_similarity = self._create_protocol_matrix()
            for file in candidates:
                try:
                    os.makedirs(os.path.dirname(file), exist_ok=True)
                    self.protocol_similarity.to_csv(file)
                    break
                except OSError:
                    continue
            else:
                logging.warning("Could not save the protocol similarity cache; it will be recomputed next run")
        self.protocol_similarity.columns = self.protocol_similarity.columns.map(int)


    def _create_protocol_matrix(self):
        return compute_protocol_similarity(self.RG_uniq)

    def score_cycles(self):
        ### small offset for removed drugs is to preference the cleaner cycles if otherwise identical
        score_lambda = lambda x: (np.sum(x.Binary_IV.values) + x.Binary_PO.shape[1]
                                  - (0.1*x.Removed_Drugs) + x.Cycle_len*0.01)
        self.RG_uniq['Cycle_score'] = self.RG_uniq.apply(score_lambda,axis = 1)


    # Getter functions
    def get_rg_uniq(self):
        """Returns the unique regimen DataFrame."""
        return self.RG_uniq
    
    def get_rg_map(self):
        """Returns the regimen-to-disease map DataFrame."""
        return self.RG_map

    def get_protocol_rg(self):
        """Returns the protocol-to-cycle map DataFrame."""
        return self.protocol_rg_df


    def get_dx_rg(self):
        """Returns the disease-to-regimen map DataFrame."""
        return self.Dx_RG


    def get_example_patient_dx_file(self):
        """Returns the example patient diagnosis DataFrame."""
        return self.example_patient_dx_file_df

    def get_drug_administration_example(self):
        """Returns the example drug administration DataFrame."""
        return self.drug_administration_example_df

    def get_drug_orders_example(self):
        """Returns the example drug orders DataFrame."""
        return self.drug_orders_example_df

    def get_patient_ids(self):
        """Returns the list of patient IDs."""
        return self.pt_list
