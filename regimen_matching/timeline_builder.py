import pandas as pd
import datetime as dt
import logging
import numpy as np
from .defaults import INPUT, ALGORITHM, ORAL_ROUTES, IV_ROUTES

def _suffixed(frame, suffix):
    return frame.rename(columns=lambda column: column if column == 'date' else f'{column}_{suffix}')


class TimelineBuilder:
    """
    A class to construct a patient's treatment timeline from raw EHR data.

    This class takes raw drug administration and order dataframes and transforms
    them into a structured, day-by-day timeline that serves as the foundational
    data structure for all subsequent analysis.
    """

    def __init__(self, data_model,use_route = True):
        """
        Initializes the TimelineBuilder with a DataModel object.

        Args:
            data_model (DataModel): An instance of the DataModel class containing
                                    the loaded and preprocessed patient data.
        """
        self.data_model = data_model
        self.use_route = use_route
        logging.info("TimelineBuilder initialized with DataModel.")

    def _time_table_for_pt(self, df_admin, df_order, drugs_covered, added_dates):
        # Add specific drug types if 'Fluorouracil' is in the list
        if isinstance(drugs_covered, list) and "Fluorouracil" in drugs_covered:
            drugs_covered.extend(['Fluorouracil Bolus', 'Fluorouracil Infusion'])

        # Filter DataFrames for covered drugs
        df_pt_iv = df_admin[df_admin[INPUT.DRUG_COLUMN].isin(drugs_covered)]
        df_pt_po = df_order[df_order[INPUT.DRUG_COLUMN].isin(drugs_covered)]

        # Initialize sets for dates and lists for dose/unit/epic_id DataFrames
        iv_dates, po_dates = set(), set()
        df_dose_po, df_unit_po, df_epic_id_po = [], [], []
        df_dose_iv, df_unit_iv, df_epic_id_iv = [], [], []

        # Construct the time array for IV data
        if not df_pt_iv.empty:
            iv_dates = set(pd.to_datetime(df_pt_iv[INPUT.ADMIN_DATE]).dt.date)
            iv_dates.update([max(iv_dates) + dt.timedelta(days=x) for x in range(added_dates)])

        # Construct the time array for PO data
        if not df_pt_po.empty:
            po_dates = set(pd.to_datetime(df_pt_po[INPUT.ORDER_DATE]).dt.date)
            po_dates.update([max(po_dates) + dt.timedelta(days=x) for x in range(added_dates)])

        # Create the time DataFrame
        if iv_dates or po_dates:
            min_date = min(po_dates.union(iv_dates))
            max_date = max(po_dates.union(iv_dates))
            date_range = pd.date_range(min_date, periods=(max_date - min_date).days + 1)
            df_time = pd.DataFrame({'date': date_range})
            df_time1 = df_time.copy()
        else:
            return [], [], [], [], [], [], [], []  # Added two more empty lists for Epic IDs

        # Add drugs for IV medications
        if not df_pt_iv.empty:
            df_dose_iv = df_time.copy()
            df_unit_iv = df_time.copy()
            df_epic_id_iv = df_time.copy()  # New DataFrame for IV Epic IDs
            for drug in df_pt_iv[INPUT.DRUG_COLUMN].unique():
                df_drg = df_pt_iv[df_pt_iv[INPUT.DRUG_COLUMN] == drug].reset_index(drop=True)
                dates_cur = pd.to_datetime(df_drg[INPUT.ADMIN_DATE]).dt.date
                new_drg = [0] * len(df_time)
                new_dose = [0] * len(df_time)
                new_unit = [''] * len(df_time)
                new_epic_id = [''] * len(df_time)  # New array for Epic IDs
                for idx, date in enumerate(dates_cur):
                    idx_cur = (date - min_date).days
                    new_drg[idx_cur] = 1
                    new_dose[idx_cur] = df_drg.loc[idx, INPUT.DOSE_COLUMN]
                    new_unit[idx_cur] = df_drg.loc[idx, INPUT.DOSE_UNIT_COLUMN]
                    new_epic_id[idx_cur] = ['']*idx_cur
                    #new_epic_id[idx_cur] = str(df_drg.loc[idx, 'medicationorderepicid'])  # Add Epic ID
                df_time[drug] = new_drg
                df_dose_iv[drug] = new_dose
                df_unit_iv[drug] = new_unit
                df_epic_id_iv[drug] = new_epic_id  # Add Epic ID column

            # Combine 'Fluorouracil' drug types
            if 'Fluorouracil Infusion' in df_time.columns and 'Fluorouracil Bolus' in df_time.columns:
                df_time['Fluorouracil'] = (df_time['Fluorouracil Infusion'] | df_time['Fluorouracil Bolus']).astype(int)
                df_time.drop(['Fluorouracil Infusion', 'Fluorouracil Bolus'], axis=1, inplace=True)
            elif 'Fluorouracil Infusion' in df_time.columns:
                df_time['Fluorouracil'] = df_time['Fluorouracil Infusion']
                df_time.drop(['Fluorouracil Infusion'], axis=1, inplace=True)
            elif 'Fluorouracil Bolus' in df_time.columns:
                df_time['Fluorouracil'] = df_time['Fluorouracil Bolus']
                df_time.drop(['Fluorouracil Bolus'], axis=1, inplace=True)
        else:
            df_time, df_dose_iv, df_unit_iv, df_epic_id_iv = [], [], [], []

        # Add drugs for PO medications
        if not df_pt_po.empty:
            df_dose_po = df_time1.copy()
            df_unit_po = df_time1.copy()
            df_epic_id_po = df_time1.copy()  # New DataFrame for PO Epic IDs
            for drug in df_pt_po[INPUT.DRUG_COLUMN].unique():
                df_drg = df_pt_po[df_pt_po[INPUT.DRUG_COLUMN] == drug].reset_index(drop=True)
                dates_cur = pd.to_datetime(df_drg[INPUT.ORDER_DATE]).dt.date
                new_drg = [0] * len(df_time1)
                new_dose = [0] * len(df_time1)
                new_unit = [''] * len(df_time1)
                new_epic_id = [''] * len(df_time1)  # New array for Epic IDs
                for idx, date in enumerate(dates_cur):
                    idx_cur = (date - min_date).days
                    new_drg[idx_cur] = 1
                    new_dose[idx_cur] = df_drg.loc[idx, INPUT.DOSE_COLUMN]
                    new_unit[idx_cur] = df_drg.loc[idx, INPUT.DOSE_UNIT_COLUMN]
                    new_epic_id[idx_cur] = ['']*idx_cur
                    #new_epic_id[idx_cur] = str(df_drg.loc[idx,INPUT.EPIC_ID])  # Add Epic ID
                df_time1[drug] = new_drg
                df_dose_po[drug] = new_dose
                df_unit_po[drug] = new_unit
                df_epic_id_po[drug] = new_epic_id  # Add Epic ID column
        else:
            df_time1, df_dose_po, df_unit_po, df_epic_id_po = [], [], [], []

        return df_time, df_time1, df_dose_iv, df_unit_iv, df_dose_po, df_unit_po, df_epic_id_iv, df_epic_id_po

    def build(self, patient_id, days_after_po_order=ALGORITHM.PO_EXTEND, day_buffer_for_next_therapy=14,
              max_extension_distance = ALGORITHM.PO_BREAK_LIMIT):
        logging.info(f"Starting timeline construction for patient_id: {patient_id}")

        df_admins_pt = self.data_model.df_admins[self.data_model.df_admins[INPUT.PATIENT_ID_COLUMN] == patient_id].reset_index(drop=True)
        df_orders_pt = self.data_model.df_orders[self.data_model.df_orders[INPUT.PATIENT_ID_COLUMN] == patient_id].reset_index(drop=True)

        if self.use_route:
            df_admins_pt = df_admins_pt.loc[~df_admins_pt[INPUT.ADMIN_ROUTE].isin(ORAL_ROUTES)].reset_index(drop=True)
            df_orders_pt = df_orders_pt.loc[~df_orders_pt[INPUT.ADMIN_ROUTE].isin(IV_ROUTES)].reset_index(drop=True)


        df_admin_pt, df_order_pt, df_dose_iv, df_unit_iv, df_dose_po, df_unit_po, df_epic_id_iv, df_epic_id_po = self._time_table_for_pt(df_admins_pt, df_orders_pt, self.data_model.all_drugs_list, 60)

        # Initialize empty DataFrames to store results
        df_iv, df_po, df_dose_full, df_unit_full, df_epic_id_full, df_time, df_po_pure = (pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame())

        # Set order buffer
        order_buffer = 10

        # Check if inputs are lists, return empty lists if so
        if (len(df_admin_pt) >0) or (len(df_order_pt)>0):
            # Process IV data if available
            if len(df_admin_pt) > 0:

                pt_drug_names_admin = df_admin_pt.columns[1:]
                pt_drug_names_admin_iv = list(set(pt_drug_names_admin).intersection(self.data_model.drug_IV))

                iv_list = ['date'] + pt_drug_names_admin_iv
                iv_list_dose = [i for i in iv_list] # if i != 'Fluorouracil']

                ### fluorouracil dosing (with bolus + infusion) will be off
                #if 'Fluorouracil' in iv_list:
                #    if 'Fluorouracil Bolus' in df_dose_iv.columns:
                #        iv_list_dose.append('Fluorouracil Bolus')
                #    if 'Fluorouracil Infusion' in df_dose_iv.columns:
                #        iv_list_dose.append('Fluorouracil Infusion')

                df_iv = df_admin_pt.loc[:, iv_list]
                df_dose_iv = df_dose_iv.loc[:, iv_list_dose]
                df_unit_iv = df_unit_iv.loc[:, iv_list_dose]
                df_epic_id_iv = df_epic_id_iv.loc[:, iv_list_dose]

            # Process PO data if available
            if len(df_order_pt) > 0:
                pt_drug_names_order = df_order_pt.columns[1:]
                pt_drug_names_order_po = list(set(pt_drug_names_order).intersection(self.data_model.drug_PO))
                po_list = ['date'] + pt_drug_names_order_po
                df_po = df_order_pt.loc[:, po_list]
                df_dose_po = df_dose_po.loc[:, po_list]
                df_unit_po = df_unit_po.loc[:, po_list]
                df_epic_id_po = df_epic_id_po.loc[:, po_list]
            else:
                pt_drug_names_order_po = []

            # Determine which DataFrame to use for testing
            routes_suffixed = False
            if isinstance(df_po, list) or (isinstance(df_po, pd.DataFrame) and df_po.empty):
                df_binary_test = df_iv
                df_dose_test = df_dose_iv
                df_unit_test = df_unit_iv
                df_epic_id_test = df_epic_id_iv
            elif isinstance(df_iv, list) or (isinstance(df_iv, pd.DataFrame) and df_iv.empty):
                df_binary_test = df_po
                df_dose_test = df_dose_po
                df_unit_test = df_unit_po
                df_epic_id_test = df_epic_id_po
            else:
                routes_suffixed = True
                df_binary_test = pd.merge(_suffixed(df_iv, 'iv'), _suffixed(df_po, 'po'), on=['date'], how="outer", sort=True).fillna(0)
                df_dose_test = pd.merge(df_dose_po, df_dose_iv, on=['date'], how="outer", sort=True).fillna(0)
                df_unit_test = pd.merge(df_unit_po, df_unit_iv, on=['date'], how="outer", sort=True).fillna('')
                df_epic_id_test = pd.merge(df_epic_id_po, df_epic_id_iv, on=['date'], how="outer", sort=True).fillna('')

            # Variables
            m, _ = df_binary_test.shape
            drugs_all = set(df_binary_test.columns) - set(['date'])
            df_po_pure = df_po.copy()

            # Fill PO orders
            if len(pt_drug_names_order_po) > 0:
                for drug_cur in pt_drug_names_order_po:
                    drug_not_cur = drugs_all - {f'{drug_cur}_po' if routes_suffixed else drug_cur}
                    bool_df = df_po.loc[df_po[drug_cur] == 1, :]
                    bool_test = bool_df.index.tolist()

                    def apply_end_handling(j):
                        stop_loc = min(j + days_after_po_order, m)
                        if drug_not_cur:
                            non_cur_drug_df = df_binary_test.loc[(j - day_buffer_for_next_therapy):(j + 1),
                                              list(drug_not_cur)]
                            m2 = (non_cur_drug_df != 0).any()
                            drugs_left = drug_not_cur - set(m2.index[m2])
                            if drugs_left:
                                non_cur_drug_array = np.array(
                                    df_binary_test.loc[(j + day_buffer_for_next_therapy):, list(drugs_left)])
                                new_first_start = np.where(np.sum(non_cur_drug_array, axis=1) > 0)[0]
                                if len(new_first_start) > 0:
                                    stop_loc = j + day_buffer_for_next_therapy + new_first_start[0] - 1
                                    stop_loc = min(stop_loc, j + max_extension_distance)
                        df_po.loc[j:stop_loc, drug_cur] = 1

                    for j in range(len(bool_test) - 1):
                        gap = bool_test[j + 1] - bool_test[j]
                        if gap <= max_extension_distance:
                            df_po.loc[bool_test[j]:bool_test[j + 1], drug_cur] = 1
                        else:
                            apply_end_handling(bool_test[j])

                    apply_end_handling(bool_test[-1])


                # Merge IV and PO data
                if len(df_iv) > 0:
                    df_pt_full = pd.merge(_suffixed(df_iv, 'iv'), _suffixed(df_po, 'po'), on=['date'], how="outer", sort=True).fillna(0)
                    df_dose_full = pd.merge(df_dose_po, df_dose_iv, on=['date'], how="outer", sort=True).fillna(0)
                    df_unit_full = pd.merge(df_unit_po, df_unit_iv, on=['date'], how="outer", sort=True).fillna('')
                    df_epic_id_full = pd.merge(df_epic_id_po, df_epic_id_iv, on=['date'], how="outer", sort=True).fillna('')
                    df_iv = df_pt_full.loc[:, ['date'] + [f'{drug}_iv' for drug in pt_drug_names_admin_iv]].rename(
                        columns=lambda column: column if column == 'date' else column[:-3])
                    df_po = df_pt_full.loc[:, ['date'] + [f'{drug}_po' for drug in pt_drug_names_order_po]].rename(
                        columns=lambda column: column if column == 'date' else column[:-3])
                    df_pt_full = pd.DataFrame({
                        'date': df_pt_full['date'],
                        **{drug: pd.concat([df_iv.get(drug), df_po.get(drug)], axis=1).max(axis=1)
                           for drug in dict.fromkeys(pt_drug_names_admin_iv + pt_drug_names_order_po)}})
                else:
                    df_pt_full = df_po.fillna(0).sort_values(by=['date'])
                    df_dose_full = df_dose_po.fillna(0).sort_values(by=['date']).reset_index(drop=True)
                    df_unit_full = df_unit_po.fillna('').sort_values(by=['date']).reset_index(drop=True)
                    df_epic_id_full = df_epic_id_po.fillna('').sort_values(by=['date']).reset_index(drop=True)

                df_time = df_pt_full.sort_values(by=['date']).reset_index(drop=True)

            elif len(df_iv) > 0:
                df_pt_full = df_iv.fillna(0).sort_values(by=['date'])
                df_dose_full = df_dose_iv.fillna(0).sort_values(by=['date']).reset_index(drop=True)
                df_unit_full = df_unit_iv.fillna('').sort_values(by=['date']).reset_index(drop=True)
                df_epic_id_full = df_epic_id_iv.fillna('').sort_values(by=['date']).reset_index(drop=True)
                df_time = df_pt_full.sort_values(by=['date']).reset_index(drop=True)

        # Reset indexes if necessary
        if len(df_po) > 0:
            df_po = df_po.reset_index(drop=True)
        if len(df_iv) > 0:
            df_iv = df_iv.reset_index(drop=True)
        if not isinstance(df_time, pd.DataFrame) or df_time.empty:
            df_time = pd.DataFrame()
        if not isinstance(df_iv, pd.DataFrame) or df_iv.empty:
            df_iv = pd.DataFrame()
        if not isinstance(df_po, pd.DataFrame) or df_po.empty:
            df_po = pd.DataFrame()

        logging.info(f"Timeline construction complete. Shape of df_time: {df_time.shape}")

        ### combined dose unit with dose
        drug_cols = [cc for cc in df_dose_iv if 'date' not in cc.lower()]
        for dc in drug_cols:
            df_dose_iv[dc] =  df_dose_iv[dc].astype(str) + ";" + df_unit_iv[dc].astype(str)
        drug_cols = [cc for cc in df_dose_po if 'date' not in cc.lower()]
        for dc in drug_cols:
            df_dose_po[dc] = df_dose_po[dc].astype(str) + ";" + df_unit_po[dc].astype(str)


        return df_time, df_iv, df_po, df_dose_iv,df_dose_po

    def clean_cycle_data(self, dose_matrix_iv,dose_matrix_po,regimen_data = None,
                         start = None,end = None,start_po_adj = 14,drug_subset = None):

        iv_data = self._transform_dose_matrix(dose_matrix_iv,start,end,average = False)
        if regimen_data is not None:
            iv_data = adorn_regimen_info(iv_data,regimen_data,route = 'IV')
        if not iv_data.empty and drug_subset is not None:
            iv_data = iv_data.loc[iv_data['Drug'].isin(drug_subset)]
        iv_data['ROA'] = 'IV'
        po_start = max(0,start - start_po_adj)### looking for orders right before a cycle
        po_data = self._transform_dose_matrix(dose_matrix_po, po_start, end,average = True)
        if regimen_data is not None:
            po_data = adorn_regimen_info(po_data,regimen_data,route = 'PO')
        po_data['ROA'] = 'PO'
        if not po_data.empty and drug_subset is not None:
            po_data = po_data.loc[po_data['Drug'].isin(drug_subset)]
        left_out_po = [c for c in regimen_data['Dose_PO'].columns if
                       (po_data.empty or c not in po_data.Drug.values)]
        extra_po = pd.DataFrame()
        if len(left_out_po) > 0:
            extra_po = pd.DataFrame(columns = ['Drug','regimen_dose','regimen_given',
                                               'date','Relative_Day'])
            extra_po['Drug'] = left_out_po
            extra_po = adorn_regimen_info(extra_po, regimen_data, route='PO')
            extra_po['Dose'] = None
            extra_po['regimen_given'] = False
            extra_po['matched'] = False
            extra_po['status'] = 'missing'
            extra_po['ROA'] = 'PO'
        return pd.concat([iv_data,po_data,extra_po])



    def _transform_dose_matrix(self, dose_matrix,start = None,end = None,
                               average = False,drop_na = False):
        '''
        Take the dose matrix and transform from sparse matrix into flat matrix of drug admins

        Goal output: df with rows administrations, columns: Drug, Day,Dose, Dose unit

        '''
        if not isinstance(dose_matrix, (pd.DataFrame, pd.Series)): return pd.DataFrame()
        if dose_matrix.empty: return dose_matrix

        if start is None:
            dt_sub = dose_matrix
        else:
            dt_sub = dose_matrix.iloc[start:end].copy()
            dt_sub.reset_index(inplace=True,drop = True) #### all relative days will be to cycle start
        if dt_sub.empty: return dt_sub

        drug_cols = [c for c in dt_sub.columns if c!= 'date']
        if len(drug_cols)==0: return pd.DataFrame()
        long_df = (
            dt_sub[drug_cols].replace('0.0;', np.nan).infer_objects(copy=False)
            .stack()
            .reset_index()
            .rename(columns={
                "level_1": "Drug",
                "level_0":"Relative_Day",
                0:'Dose'
            })
        )
        if long_df.empty: return long_df

        # bring absolute_date back as a normal column
        long_df = long_df.merge(
            dt_sub[["date"]].reset_index().rename(columns={"index": "Relative_Day"}),
            on="Relative_Day",
            how="left"
        )

        long_df[['Dose','Dose_Unit']] = long_df['Dose'].str.split(';', expand=True)
        long_df['Dose'] = long_df['Dose'].astype(float)
        if drop_na:
            long_df = long_df.loc[long_df['Dose']>0]

        if average:
            out = (
                long_df.groupby("Drug", as_index=False)
                .agg(
                    Dose=("Dose", "mean"),
                    Relative_Day_min=("Relative_Day", "min"),
                    Relative_Day_max=("Relative_Day", "max"),
                    date_min=("date", "min"),
                    date_max=("date", "max"),
                    **{
                        col: (col, join_unique)
                        for col in long_df.columns
                        if col not in {"Drug", "Dose", "Relative_Day", "date"}
                    }
                )
            )


        long_df['date'] = long_df['date'].astype(str) ### issue for json serialization later
        return long_df




def join_unique(s):
    vals = pd.Series(s).dropna().astype(str).unique()
    return ";".join(vals)


def adorn_regimen_info(observed, regimen,route = 'IV',
                    drug_col="Drug", day_col="Relative_Day", dose_col="Dose"):
    out = []
    if observed.empty: return observed
    if route == "IV":
        for drug, obs_g in observed.groupby(drug_col, sort=False):
            reg_s = regimen['Dose_IV'][drug] if drug in regimen['Dose_IV'].columns \
                else pd.Series(dtype=float, name=drug)
            out.append(match_one_drug(obs_g, reg_s,drug_col = drug_col, day_col = day_col,dose_col = dose_col))
        if len(out)== 0:
            return observed
        else:
            new = pd.concat(out, ignore_index=True)
            return new
    elif route == 'PO':
        observed['regimen_given'] = True
        observed['status'] = 'matched'
        observed['ROA'] = 'PO'
        observed['regimen_dose'] = observed['Drug'].apply(lambda x:
                                    get_ref_average(x,regimen['Dose_PO']))
        good = observed['Drug'].isin(regimen['Binary_PO'].columns.tolist())
        observed.loc[~good,'regimen_given'] = False
        observed.loc[~good,'status'] = "extra"
        new = observed
    else:
        raise(ValueError("Route must be IV or PO"))
    return new

def match_one_drug(
    obs_g,
    reg_s,
    drug_col="drug_name",
    day_col="relative_day",
    dose_col="dose",
    regimen_dose_col="regimen_dose",
    regimen_given_col="regimen_given",
):
    """
    obs_g: observed rows for one drug, with at least [drug_col, day_col, dose_col]
           and any number of extra columns to preserve.
    reg_s: either
           - a Series indexed by relative_day for this one drug, with doses as values, or
           - a DataFrame with one column per drug (in which case this helper selects the drug column).
    """

    obs_g = obs_g.sort_values(day_col).copy()

    # Resolve regimen input to a single per-drug Series
    if isinstance(reg_s, pd.DataFrame):
        drug = obs_g[drug_col].iloc[0]
        if drug not in reg_s.columns:
            reg_s = pd.Series(dtype=float)
        else:
            reg_s = reg_s[drug]

    if hasattr(reg_s, "sparse"):
        reg_s = reg_s.sparse.to_dense()

    # Use only nonzero regimen days as "given" days
    reg_s_str = reg_s.astype(str).str.strip()
    mask = reg_s.notna() & (reg_s_str != "")
    reg_days = reg_s.index[mask].to_numpy()
    reg_days = np.sort(reg_days)

    # No regimen days -> all observed rows are extra
    if len(reg_days) == 0:
        obs_g["matched_day"] = np.nan
        obs_g[regimen_dose_col] = np.nan
        obs_g[regimen_given_col] = False
        obs_g["status"] = "extra"
        return obs_g

    obs_days = obs_g[day_col].to_numpy()

    # Vectorized nearest-day lookup
    pos = np.searchsorted(reg_days, obs_days)

    right = np.clip(pos, 0, len(reg_days) - 1)
    left = np.clip(pos - 1, 0, len(reg_days) - 1)

    left_dist = np.abs(obs_days - reg_days[left])
    right_dist = np.abs(obs_days - reg_days[right])

    choose_right = right_dist < left_dist
    matched_days = np.where(choose_right, reg_days[right], reg_days[left])
    matched_dist = np.minimum(left_dist, right_dist)

    assigned = obs_g.copy()
    assigned["matched_day"] = matched_days
    assigned["offset"] = matched_dist

    # Regimen dose at the matched day
    assigned[regimen_dose_col] = pd.Series(matched_days).map(reg_s).to_numpy()
    assigned[regimen_given_col] = assigned[regimen_dose_col].fillna(0).ne(0)

    # Keep only one observed row per regimen day: the closest one
    assigned = assigned.sort_values(["offset", day_col], kind="mergesort")
    kept = assigned.drop_duplicates(subset=["matched_day"], keep="first").copy()
    kept["status"] = "matched"

    # Rows that lost the competition -> extra
    extra = assigned.loc[~assigned.index.isin(kept.index)].copy()
    if len(extra):
        extra["matched_day"] = np.nan
        extra[regimen_dose_col] = np.nan
        extra[regimen_given_col] = False
        extra["status"] = "extra"

    # Regimen days not used -> missing rows with observed dose = 0
    used_days = set(kept["matched_day"].dropna())
    missing_days = [d for d in reg_days if d not in used_days]

    if missing_days:
        missing = pd.DataFrame(index=range(len(missing_days)), columns=obs_g.columns)
        missing[drug_col] = obs_g[drug_col].iloc[0]
        missing[day_col] = np.nan
        missing[dose_col] = 0
        missing["matched_day"] = missing_days
        missing[regimen_dose_col] = pd.Series(missing_days).map(reg_s).to_numpy()
        missing[regimen_given_col] = False
        missing["status"] = "missing"
        out = pd.concat([kept, extra, missing], ignore_index=True)
    else:
        out = pd.concat([kept, extra], ignore_index=True)

    if "offset" in out.columns:
        out = out.drop(columns="offset")

    return out

def get_ref_average(drug,ref_df):
    if drug not in ref_df.columns:
        return None

    values = ref_df[drug].dropna()
    if values.empty:
        return None

    parsed = values.str.split(';', expand=True)
    parsed.columns = ['dose', 'unit']
    parsed['dose'] = pd.to_numeric(parsed['dose'], errors='coerce')
    parsed = parsed.dropna(subset=['dose'])

    if parsed.empty:
        return None

    units = parsed['unit'].unique()
    mean_dose = parsed['dose'].mean()

    if len(units) > 1:
        return f"{parsed.iloc[0]['dose']};{parsed.iloc[0]['unit']}-mixed"
    else:
        return f"{mean_dose};{units[0]}"