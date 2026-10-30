import numpy as np
import pandas as pd
import logging
from .utils import (
    merge_protocol_segments,
    create_seg_sets_from_array,
    greedy_segment_selection_list,
    calc_sum_score_with_cycle_len,
    calc_sum_score_with_cycle_score,
    calc_mean_score,
    calc_mean_score_squared,
    combine_cycle_scores
)
from .defaults import ALGORITHM

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

class RegimenScorer:
    """
    Calculates the Goodness of Fit (GoF) for a patient's treatment timeline
    against a database of known cancer treatment regimens.
    """

    def __init__(self, data_model):
        """
        Initializes the RegimenScorer with necessary dependencies.

        Args:
            data_model: An instance of the DataModel class.
        """
        self.data_model = data_model
        self.RG_uniq = self.data_model.get_rg_uniq()

    def score_patient_regimens(self, df_time, df_iv, df_po, regimen_group, drug_group):
        """
        Scores all relevant regimens for a single patient and returns
        candidate treatment segments.
        
        Args:
            df_time: The patient's timeline DataFrame.
            df_iv: The patient's IV drug timeline.
            df_po: The patient's PO drug timeline.
            regimen_group: A list of regimen indices for the current diagnosis group.
            drug_group: A list of drugs for the current diagnosis group.
        
        Returns:
            A tuple containing the candidate segments DataFrame and regimen indices.
        """

        #### regimen_group is the index of possible regimens
        RG_pt = self.RG_uniq.loc[regimen_group].reset_index(drop=True)
        
        df_out, seg_array, cycle_info = self._gof_by_seg_greedy(df_time, df_iv, df_po, RG_pt, drug_group)

        if 'actual_st' in df_out.columns and any([xx>df_time.shape[0]
                                                  for yy in df_out.actual_st for xx in yy]):
            pass


        if len(seg_array) > 0:
            seg_array[:, 0] = [regimen_group[int(i)] for i in seg_array[:, 0]]
        
        return df_out, seg_array, cycle_info

    def _gof_by_seg_greedy(self, df_time, df_iv, df_po, RG, in_tx_drugs):
        logging.info("Starting _gof_by_seg_greedy...")
        missing_drug_penalty = 0.5
        n_pt = len(df_time)
        pt_drugs = set(df_time.columns[1:])
        
        off_label_drugs = list(pt_drugs - set(in_tx_drugs))
        on_label_drugs = list(pt_drugs.intersection(set(in_tx_drugs)))
        
        # Keep only on-label drugs (matching original implementation)
        df_time = df_time[['date'] + on_label_drugs]
        if not df_iv.empty:
            iv_on_label = [d for d in on_label_drugs if d in df_iv.columns]
            df_iv = df_iv[['date'] + iv_on_label]
        if not df_po.empty:
            po_on_label = [d for d in on_label_drugs if d in df_po.columns]
            df_po = df_po[['date'] + po_on_label]

        pt_drugs = set(df_time.columns[1:])

        ### selects regimens with drug overlap
        rg_idx = [i for i, row in RG.iterrows() if set(row['Drug_list']).intersection(pt_drugs)]
        
        RG_pt = RG.loc[rg_idx].reset_index(drop=True)
        n_RG = len(RG_pt)

        if n_RG == 0:
            logging.warning("No relevant regimens found for patient. Exiting.")
            return pd.DataFrame(), np.array([]), pd.DataFrame()


        # Get unique drug combinations more efficiently
        drug_by_regimen_list = [set(RG_pt.loc[i,'Drug_list']).intersection(pt_drugs) for i in range(len(RG_pt))]
        unique_drug_combos = list({frozenset(x) for x in drug_by_regimen_list})
        n_combos = len(unique_drug_combos)
        
        # Pre-allocate arrays
        drug_combo_reg_binary = np.zeros((n_combos, n_RG), dtype=bool)
        max_cycle_len = np.zeros(n_combos)
        
        # Create mapping from drug combo to regimens and find max cycle lengths
        combo_to_regimens = {}
        for combo_idx, combo in enumerate(unique_drug_combos):
            # Find regimens with this exact drug combination
            regimen_indices = [j for j, reg_drugs in enumerate(drug_by_regimen_list) 
                            if frozenset(reg_drugs) == combo]
            
            combo_to_regimens[combo_idx] = regimen_indices
            drug_combo_reg_binary[combo_idx, regimen_indices] = True
            
            # Find max cycle length for this combination
            cycle_lengths = RG_pt.loc[regimen_indices, 'Cycle_len']
            finite_lengths = cycle_lengths[np.isfinite(cycle_lengths)]
            max_cycle_len[combo_idx] = finite_lengths.max() if len(finite_lengths) > 0 else 0
        
        # Create drug administration binary arrays
        uniq_combo_binary = np.zeros((n_pt, n_combos), dtype=bool)
        neg_combo_binary = np.zeros((n_pt, n_combos), dtype=bool)
        
        # Vectorized creation of binary arrays
        for combo_idx, combo in enumerate(unique_drug_combos):
            # Drugs in this combination that patient actually received
            combo_drugs = list(pt_drugs.intersection(combo))
            if combo_drugs:
                # Days when any drug in this combo was administered
                admin_days = df_time[combo_drugs].any(axis=1).values
                uniq_combo_binary[:, combo_idx] = admin_days
            # Note: if combo_drugs is empty, uniq_combo_binary[:, combo_idx] stays all False
            # This prevents false segment detection for regimens with no matching drugs
            
            # Drugs NOT in this combination that patient received
            other_drugs = list(pt_drugs - set(combo))
            if other_drugs:
                # Days when any other drug was administered
                other_admin_days = df_time[other_drugs].any(axis=1).values
                neg_combo_binary[:, combo_idx] = other_admin_days

        # Keep original for reference
        uniq_combo_binary_pure = uniq_combo_binary.copy()
        
        # Extend administration periods by 2x cycle length
        max_cycle_len2 = max_cycle_len * 2
        np1 = n_pt - 1
        
        # Vectorized extension of administration periods
        for combo_idx in range(n_combos):
            admin_days = np.where(uniq_combo_binary_pure[:, combo_idx])[0]
            cyc_len = int(max_cycle_len2[combo_idx])
            
            for day in admin_days:
                end_day = min(day + cyc_len, np1)
                uniq_combo_binary[day:end_day, combo_idx] = True
        
        # Get candidate positions for each combo
        pos_k_list_by_combo = [np.where(uniq_combo_binary[:, i])[0] for i in range(n_combos)]
        
        # Helper functions for cleaner segment logic
        def _can_start_segment(day: int, combo_idx: int, cycle_len: int) -> bool:
            """Check if a new segment can start on this day."""
            # New segment must start on actual drug administration day
            if not uniq_combo_binary_pure[day, combo_idx]:
                return False
            
            # Check for incompatible drugs in upcoming cycle
            end_day = min(np1, day + cycle_len)
            has_incompatible_drugs = np.any(neg_combo_binary[day:end_day, combo_idx])

            #### this is the logic. If an oral drug extension continues past a IV admin
            #### then this will not create a segment
            #### idea for fixing: order day vs extension as seperate things
            #### or at the last order only limit extension?
            return not has_incompatible_drugs
        
        def _can_continue_segment(day: int, combo_idx: int, cycle_len: int) -> bool:
            """Check if segment can continue on this day."""
            # Cannot continue if incompatible drugs present
            if np.any(neg_combo_binary[day, combo_idx]):
                return False
            
            # Must have drug administration within reasonable timeframe
            lookback_1cycle = max(0, day - cycle_len)
            lookback_2cycle = max(0, day - 2 * cycle_len)
            lookahead = min(day + cycle_len, np1)
            
            # Recent drug admin (within 1 cycle)
            recent_admin = np.any(uniq_combo_binary_pure[lookback_1cycle:(day + 1), combo_idx])
            
            # Alternative: older admin + current/future admin without conflicts
            older_admin = np.any(uniq_combo_binary_pure[lookback_2cycle:day, combo_idx])
            current_future_admin = np.any(uniq_combo_binary_pure[day:lookahead, combo_idx])
            no_conflicts_ahead = not np.any(neg_combo_binary[day:lookahead, combo_idx])
            valid_continuation = older_admin and current_future_admin and no_conflicts_ahead
            
            return recent_admin or valid_continuation
        
        regimen_binary = np.zeros((n_pt, n_RG))
        # Apply segment logic for each regimen  
        for r in range(len(RG_pt)):
            cycle_len = RG_pt.loc[r, 'Cycle_len']
            combo_idx = np.where(drug_combo_reg_binary[:, r])[0][0]
            
            segment_active = False
            for day in range(n_pt):
                if not segment_active:
                    # Try to start new segment
                    if day in pos_k_list_by_combo[combo_idx] and _can_start_segment(day, combo_idx, cycle_len):
                        regimen_binary[day, r] = 1
                        segment_active = True
                else:
                    # Try to continue existing segment
                    if _can_continue_segment(day, combo_idx, cycle_len):
                        regimen_binary[day, r] = 1
                    else:
                        segment_active = False
        logging.info(f"regimen_binary shape: {regimen_binary.shape}")

        ### regimen_binary is a time x reg matrix, segments are series of 1s
        ### so create stretches of True and then finds long stretches of True

        seg_array = self._extract_segments_from_binary(regimen_binary)
        logging.info(f"Initial seg_array shape: {seg_array.shape}")
        
        if len(seg_array) == 0:
            logging.warning("No segments found after initial extraction. Exiting.")
            return pd.DataFrame(), np.array([]), pd.DataFrame()

        score_list, count_list, ideal_st_list, actual_st_list, diff_list, keep_idx = self._score_all_segments(seg_array, RG_pt, df_iv, df_po)

        seg_array = seg_array[keep_idx]  ### what is keep idx?
        
        cycle_info = self._create_cycle_info_df(score_list, count_list, ideal_st_list, actual_st_list, diff_list, pt_drugs, df_time, seg_array, RG_pt)

        # === OPTIMIZATION G: Pre-compute metadata to avoid repeated lookups ===
        l = len(score_list)

        # Pre-compute all regimen metadata once
        rg_indices = seg_array[:l, 0].astype(int)
        cycle_lengths = np.array([RG_pt.loc[rg_idx, 'Cycle_len'] for rg_idx in rg_indices])
        cycle_scores = np.array([RG_pt.loc[rg_idx,'Cycle_score'] for rg_idx in rg_indices])
        drug_lists = [RG.loc[rg_idx, 'Drug_list'] for rg_idx in rg_indices]

        # Pre-compute drug intersections
        df_time_cols_set = set(df_time.columns)
        drugs_available = [list(set(drug_list).intersection(df_time_cols_set)) for drug_list in drug_lists]
        drugs_missing = [len(set(drug_list) - pt_drugs) > 0 for drug_list in drugs_available]
        sum_scores = []
        mean_scores = []
        sum_counts = []
        cycle_num_list = []
        all_drugs_present = []

        for i in range(l):
            if len(score_list[i]) > 0:
                score_cur = score_list[i]

                # Use pre-computed values
                mean_scores.append(np.mean(score_cur**2))
                #sum_scores.append(np.sum(score_cur) * cycle_lengths[i])
                sum_scores.append(combine_cycle_scores(score_cur,
                                                       cycle_score = cycle_scores[i]))
                sum_counts.append(np.sum(count_list[i]))
                cycle_num_list.append(len(score_cur))

                # === OPTIMIZATION H: Streamlined drug completeness validation ===
                if drugs_missing[i]:
                    # All cycles get penalty if any required drug is missing
                    cur_drug_present = [missing_drug_penalty] * len(score_cur)
                else:
                    cur_drug_present = []
                    drugs_cur_list = drugs_available[i]

                    if len(actual_st_list[i]) == 1:
                        # Single cycle case
                        end_day = min(n_pt, actual_st_list[i][0] + cycle_lengths[i])
                        cycle_data = df_time.loc[actual_st_list[i][0]:end_day, drugs_cur_list]
                        if (cycle_data == 1).any().all():
                            cur_drug_present.append(1)
                        else:
                            cur_drug_present.append(missing_drug_penalty)
                    else:
                        # Multiple cycles case - optimized validation
                        actual_starts = actual_st_list[i]

                        # Process all cycles except the last one
                        for j in range(len(actual_starts) - 1):
                            cycle_data = df_time.loc[actual_starts[j]:actual_starts[j + 1], drugs_cur_list]
                            if (cycle_data == 1).any().all():
                                cur_drug_present.append(1)
                            else:
                                cur_drug_present.append(missing_drug_penalty)

                        # Process last cycle
                        end_day = min(n_pt, actual_starts[-1] + cycle_lengths[i])
                        cycle_data = df_time.loc[actual_starts[-1]:end_day, drugs_cur_list]
                        if (cycle_data == 1).any().all():
                            cur_drug_present.append(1)
                        else:
                            cur_drug_present.append(missing_drug_penalty)

                all_drugs_present.append(cur_drug_present)
            else:
                # Empty score case
                mean_scores.append(0)
                sum_scores.append(0)
                sum_counts.append(0)
                cycle_num_list.append(0)
                all_drugs_present.append([])
########## extra test end

        if len(seg_array) > 0:
            # Add placeholder columns to match the expected 7 columns
            #missing_cols = np.zeros((seg_array.shape[0], 4))
            #seg_array = np.hstack((seg_array, missing_cols))
            ## This merges protocol segments that are separated by a holiday
            #seg_array,cycle_info = merge_protocol_segments(seg_array,cycle_info,drug_combo_reg_binary,neg_combo_binary,RG_pt,n_pt)

            ### extra test
            # === OPTIMIZATION I: Single concatenation operation ===
            l_filtered = len(mean_scores)
            additional_cols = np.column_stack([
                np.array(sum_scores).reshape(l_filtered, 1),
                np.array(mean_scores).reshape(l_filtered, 1),
                np.array(cycle_num_list).reshape(l_filtered, 1),
                np.ones((l_filtered, 1))  # placeholder column
            ])

            seg_array = np.concatenate((seg_array, additional_cols), axis=1)
            seg_array,cycle_info = merge_protocol_segments(seg_array,cycle_info,drug_combo_reg_binary,
                                                           neg_combo_binary,RG_pt,n_pt)

            #### end extra test

        #############use segment level scores to derive MLE at each location
        seg_sets,segment_array_sets = create_seg_sets_from_array(seg_array)
        seg_width = seg_array.shape[1]
        keep_segs_full = np.zeros((0,seg_width+1))
        keep_cycle_full = pd.DataFrame(index=[],columns = cycle_info.columns)
        ### current difference is trailing zeros vs scores

        for s in range(len(seg_sets)):
            s_list = list(seg_sets[s])
            s_segs = seg_array[s_list,:]
            segs_input = s_segs.copy()
            cycle_input = cycle_info.loc[s_list,:].reset_index(drop=True)
            keep_seg,keep_cycle = greedy_segment_selection_list(RG_pt,df_time,segs_input,cycle_input,
                                                                1,calc_sum_score_with_cycle_score,calc_mean_score_squared,
                                                                primary_score_col=4,secondary_score_col=3)
            keep_segs_full = np.concatenate((keep_segs_full,keep_seg),axis=0)
            if not keep_cycle.empty:
                if keep_cycle_full.empty:
                    keep_cycle_full = keep_cycle
                else:
                    keep_cycle_full = pd.concat([keep_cycle_full, keep_cycle], axis=0)

        final_rg_idx = [rg_idx[int(keep_segs_full[i,0])] for i in range(keep_segs_full.shape[0])]
        #keep_cycle_full['Seg_RG'] = final_rg_idx
        keep_cycle_full['Seg_st'] = list(keep_segs_full[:,1].astype(int))
        keep_cycle_full['Seg_ed'] = list(keep_segs_full[:,2].astype(int))
        seg_array[:,0] = [rg_idx[int(seg_array[i,0])] for i in range(seg_array.shape[0])]
        df_out = keep_cycle_full.reindex(columns=['Seg_RG','Seg_st','Seg_ed']+list(cycle_info.columns))
        df_out = df_out.reset_index(drop=True)
        #Clean up segments to remove leading holidays after greedy segmentation
        for i in range(len(df_out)):
            st = None
            if len(df_out.loc[i,'ideal_st'])>0:
                st = df_out.loc[i,'ideal_st'][0]
                if df_out.loc[i,'Seg_st']<st:
                    df_out.loc[i,'Seg_st'] = st
                ed = df_out.loc[i,'actual_st'][-1]+RG_pt.loc[keep_segs_full[i,0],'Cycle_len']
                if (df_out.loc[i,'Seg_ed']>ed) & len(RG_pt.loc[keep_segs_full[i,0],'Binary_IV']):
                    df_out.loc[i,'Seg_ed'] = ed

            if st is not None and len(df_out.loc[i,'Holiday']) > 0:
                lst = df_out.loc[i,'Holiday']
                new_lst = []
                for tup in lst:
                    if isinstance(tup, (list, tuple)) and len(tup) > 1:
                        if not (tup[1] <= st or tup[0] >= ed):
                            new_lst.append(tup)
                df_out.at[i, 'Holiday'] = new_lst
        df_out['Seg_RG'] = final_rg_idx
        return df_out,seg_array,cycle_info


    def _extract_segments_from_binary(self, regimen_binary):
        seg_array = []
        for r in range(regimen_binary.shape[1]):
            starts = np.where(np.diff(np.concatenate(([0], regimen_binary[:, r]))) == 1)[0]
            stops = np.where(np.diff(np.concatenate((regimen_binary[:, r], [0]))) == -1)[0]
            for i in range(len(starts)):
                if stops[i] > starts[i]:
                    seg_array.append([r, starts[i], stops[i]])
        return np.array(seg_array, dtype=int)

    def _score_all_segments(self, seg_array, RG_pt, df_iv, df_po):
        score_list, count_list, ideal_st_list, actual_st_list, diff_list, keep_idx = [], [], [], [], [], []
        
        for s in range(len(seg_array)):
            r, seg_st, seg_end = seg_array[s, 0], seg_array[s, 1], seg_array[s, 2]
            
            tot_score, tot_count, new_locs, ideal_locs, diffs, _, _ = self._score_segment(r, seg_st, seg_end, RG_pt, df_iv, df_po)
            
            if len(new_locs) > 0:
                score_list.append(tot_score)
                count_list.append(tot_count)
                ideal_st_list.append(ideal_locs)
                actual_st_list.append(new_locs)
                diff_list.append(diffs)
                keep_idx.append(s)
        
        return score_list, count_list, ideal_st_list, actual_st_list, diff_list, keep_idx

    def _create_cycle_info_df(self, score_list, count_list, ideal_st_list, actual_st_list, diff_list, pt_drugs, df_time, seg_array, RG_pt):
        """
        Create cycle info DataFrame with proper drug presence validation.
        This matches the original implementation in utils_main.py lines 1050-1100.
        """
        missing_drug_penalty = 0.5
        n_pt = len(df_time)
        drugs_present_list = []
        
        for i in range(len(score_list)):
            r = seg_array[i, 0]  # regimen index
            drugs_cur_list = RG_pt.loc[r, 'Drug_list']
            drugs_cur = set(drugs_cur_list)
            
            # Check if any required drug is missing from patient's drugs
            drugs_missing = len(drugs_cur - pt_drugs) > 0
            
            if drugs_missing:
                # All cycles get penalty if any required drug is missing
                cur_drug_present = [missing_drug_penalty] * len(score_list[i])
            else:
                cur_drug_present = []
                cycle_len = RG_pt.loc[r, 'Cycle_len']
                
                if len(actual_st_list[i]) == 1:
                    # Single cycle case
                    end_day = min(n_pt, actual_st_list[i][0] + cycle_len)
                    cycle_data = df_time.loc[actual_st_list[i][0]:end_day, drugs_cur_list]
                    # Check if all drugs were given at least once during this cycle
                    if (cycle_data == 1).any().all():
                        cur_drug_present.append(1)
                    else:
                        cur_drug_present.append(missing_drug_penalty)
                else:
                    # Multiple cycles case
                    actual_starts = actual_st_list[i]
                    
                    # Process all cycles except the last one
                    for j in range(len(actual_starts) - 1):
                        cycle_data = df_time.loc[actual_starts[j]:actual_starts[j+1], drugs_cur_list]
                        if (cycle_data == 1).any().all():
                            cur_drug_present.append(1)
                        else:
                            cur_drug_present.append(missing_drug_penalty)
                    
                    # Process last cycle
                    end_day = min(n_pt, actual_starts[-1] + cycle_len)
                    cycle_data = df_time.loc[actual_starts[-1]:end_day, drugs_cur_list]
                    if (cycle_data == 1).any().all():
                        cur_drug_present.append(1)
                    else:
                        cur_drug_present.append(missing_drug_penalty)
            
            drugs_present_list.append(cur_drug_present)

        cycle_info = pd.DataFrame({
            'Score': score_list, 'Count': count_list, 'ideal_st': ideal_st_list,
            'actual_st': actual_st_list, 'day_diff': diff_list, 'drugs_present': drugs_present_list,
            'Holiday': [[] for _ in range(len(score_list))]
        })
        return cycle_info

    def _score_segment(self, r,seg_st,seg_end,RG_pt,df_iv,df_po):
        # === OPTIMIZATION A: Single initialization of all variables ===
        cycle_len = RG_pt.loc[r,'Cycle_len']
        if cycle_len == 1:
            cycle_len = 30
        
        # Initialize all variables once
        ideal_loc_list = list()
        diff_list = list()
        score_list = list()
        new_loc_list = list()
        count_list = list()
        tot_score = np.array([0])
        defined_end = seg_end
        l_iv = 0
        l_po = 0
        
        # === OPTIMIZATION A: Efficient drug detection ===
        # Get patient drugs once
        pt_iv_drugs = df_iv.columns[1:] if len(df_iv) > 0 else list()
        pt_po_drugs = df_po.columns[1:] if len(df_po) > 0 else list()
        
        # Initialize drug variables
        iv_drugs_cur = list()
        iv_drugs_found = list()
        po_drugs_found = list()
        
        # === OPTIMIZATION B: Vectorized IV drug processing ===
        if 'Binary_IV' in RG_pt.loc[r]:
            iv_drugs_cur = RG_pt.loc[r, 'Binary_IV'].columns
            iv_drugs_found = list(set(iv_drugs_cur) & set(pt_iv_drugs))
            reg_drugs_missing = list(set(iv_drugs_cur) - set(pt_iv_drugs))
            reg_drugs_missing_sum = np.sum(np.sum(RG_pt.loc[r,'Binary_IV'][reg_drugs_missing].values))
            pt_drugs_missing = list(set(pt_iv_drugs) - set(iv_drugs_cur))

            l_iv = len(iv_drugs_cur)
            
            if iv_drugs_found:
                # Get arrays once and reuse
                iv_array = RG_pt.loc[r, 'Binary_IV'].values
                
                # Vectorized approach for segment end calculation
                days_from_end_iv = np.full(len(iv_drugs_cur), seg_end)
                
                # Create mask for found drugs to avoid repeated lookups
                found_drug_mask = np.array([drug in iv_drugs_found for drug in iv_drugs_cur])
                found_indices = np.where(found_drug_mask)[0]
                
                # Vectorized first non-zero calculation for found drugs
                for d in found_indices:
                    drug = iv_drugs_cur[d]
                    first_non_zero = np.argmax(iv_array[:, d] != 0)
                    len_to_shorten = cycle_len - first_non_zero
                    
                    # Get drug administration indices efficiently
                    drug_hits = np.where(df_iv.loc[seg_st:seg_end, drug])[0]
                    
                    if drug_hits.size > 0:
                        days_from_end_iv[d] = seg_st + drug_hits[-1] + len_to_shorten
                
                # Update segment end efficiently
                seg_end = min(seg_end, int(np.max(days_from_end_iv)))
                df_iv_cur = df_iv.loc[seg_st:seg_end, iv_drugs_found].values
                df_iv_cur_extra = df_iv.loc[seg_st:seg_end,pt_drugs_missing].values

        if len(RG_pt.loc[r,'Binary_PO'])>0:
            po_drugs_cur = RG_pt.loc[r,'Binary_PO'].columns
            po_drugs_found = list(set(po_drugs_cur).intersection(set(pt_po_drugs)))
            l_po = len(po_drugs_cur)
            if len(po_drugs_found)>0:
                po_drugs_idx = [i for i in range(len(po_drugs_cur)) if po_drugs_cur[i] in po_drugs_found]
                l_po = len(po_drugs_cur)
                po_array = np.array(RG_pt.loc[r,'Binary_PO'])
                days_from_end_po = np.array([cycle_len]*l_po)
                for d in range(len(po_drugs_found)):
                    days_from_end_po[d] = cycle_len-np.where(po_array[:,d]!=0)[0].argmax()
                days_from_end_po = [days_from_end_po[i] for i in po_drugs_idx]
                drug_admin_in_segment_loc = np.where(np.any(np.array(df_po.loc[seg_st:seg_end,po_drugs_found]),axis=1))[0]
                if len(drug_admin_in_segment_loc)>0:
                    seg_end_po = min(drug_admin_in_segment_loc[-1]+days_from_end_po)
                    seg_end = min(seg_end,seg_st+seg_end_po)

        if len(iv_drugs_found)>0:
            # === OPTIMIZATION C: Streamlined convolution setup ===
            n_days, l_drugs = df_iv_cur.shape
            
            # Get binary and fuzzy arrays for found drugs efficiently
            bin_array = np.array(RG_pt.loc[r,'Binary_IV'].loc[:,iv_drugs_found])
            bin_scores = np.sum(bin_array,axis = 0)
            iv_array_con = np.array(RG_pt.loc[r,'Binary_fuzzy'].loc[:,iv_drugs_found])
            
            # Calculate key metrics once
            last_non_zero_row = np.unravel_index(np.flatnonzero(bin_array)[-1], bin_array.shape)[0]
            drug_cnt_by_cycle = np.sum(bin_array,axis=0)
            denom_by_loc_rg = np.sum(drug_cnt_by_cycle)
            denom_by_loc_iv = np.sum(df_iv_cur,axis=1)
            l = len(iv_array_con)  # Length of template for later use
            
            # === OPTIMIZATION C: Vectorized start template creation ===
            iv_array_st = np.zeros(iv_array_con.shape)
            # Find first non-zero positions more efficiently
            first_nonzero_indices = np.argmax(bin_array != 0, axis=0)
            # Set start positions using advanced indexing
            iv_array_st[first_nonzero_indices, np.arange(l_drugs)] = 1
            
            # === OPTIMIZATION C: Pre-allocate and vectorize convolution ===
            template_length = len(iv_array_con)
            conv_length = template_length + n_days - 1
            
            # Pre-allocate convolution arrays
            conv_array = np.zeros((conv_length, l_drugs))
            conv_sts = np.zeros((conv_length, l_drugs))
            
            # Vectorized convolution loop
            for i in range(l_drugs):
                conv_array[:,i] = np.correlate(df_iv_cur[:,i], iv_array_con[:,i], 'full')
                conv_sts[:,i] = np.correlate(df_iv_cur[:,i], iv_array_st[:,i], 'full')
            
            # Sum across drugs and trim to valid region
            conv_sum_iv = np.sum(conv_array, axis=1)
            conv_sum_st = np.sum(conv_sts, axis=1)
            
            # Trim arrays efficiently (avoiding redundant calculation)
            conv_sum_iv = conv_sum_iv[(template_length-1):]
            conv_sum_st = conv_sum_st[(template_length-1):]
            
            # === OPTIMIZATION D: Clean while loop setup ===
            l_conv = len(conv_sum_iv) - 1
            step = round(cycle_len * 2)
            offset_real = 0 if cycle_len <= 5 else min(5, cycle_len - last_non_zero_row - 1)
            
            # === OPTIMIZATION D: Simplified while loop variables ===
            cur_loc = 0
            offset = 0
            cycles_found = False
            
            # === OPTIMIZATION E: Optimized while loop with fewer repeated operations ===
            while cur_loc < l_conv:
                # Calculate bounds once per iteration
                start_idx = max(0, cur_loc - offset)
                end_idx = min(len(conv_sum_st), cur_loc + step)
                
                # Get current window data
                test_window = conv_sum_st[start_idx:end_idx]
                score_window = conv_sum_iv[start_idx:end_idx]
                
                # Find cycle start positions
                cycle_starts = np.where(test_window > 0)[0]
                
                if len(cycle_starts) > 0:
                    # Get first valid cycle start
                    local_start = cycle_starts[0] - offset
                    score = score_window[cycle_starts[0]]
                    
                    if score > 0:
                        # Record this cycle
                        score_list.append(score)
                        ideal_loc_list.append(seg_st + cur_loc)
                        new_loc_list.append(cur_loc + local_start)
                        diff_list.append(local_start)
                        
                        # Advance by cycle start + cycle length
                        cur_loc += local_start + cycle_len
                        cycles_found = True
                    else:
                        # No valid score, advance by cycle length
                        cur_loc += cycle_len
                else:
                    # No cycle starts found, advance by cycle length
                    cur_loc += cycle_len
                
                # Set offset for next iteration
                offset = offset_real
                
            if not cycles_found:
              #this means that nothing was found in region and score should be zero
                ideal_loc_list = [seg_st]
                new_loc_list = [0] ### start is relative to 0, seg_st added in next block
                diff_list = np.array([0])
                score_list = np.array([0])
                count_list = np.array([0])        

            drug_denom = []
            drug_num = []
            count_list = []
            end = 0
            for i in range(len(new_loc_list) - 1):
                start = new_loc_list[i]
                end = new_loc_list[i+1]
                l_sum = min(l,end-start)

                ### if more doses of drugs given than in regimen
                extra = np.sum(np.maximum(0,np.sum(df_iv_cur[start:(start+l_sum)],axis = 0)-bin_scores))
                ### if meds outside of regimen given
                outside_regimen = np.sum(np.sum(df_iv_cur_extra[start:(start+l_sum)],axis = 0))
                #drug_denom.append(np.maximum(np.sum(denom_by_loc_iv[start:end]),np.sum(df_iv_cur[start:(start+l_sum),:])))
                drug_denom.append(np.sum(bin_scores)+extra+outside_regimen + reg_drugs_missing_sum)

                drug_num.append(np.sum(df_iv_cur[start:(start+l_sum),:]*iv_array_con[:l_sum,:]))
                count_list.append(np.sum(np.sum(df_iv_cur[start:(start+l_sum),:])))


            end_l = min(len(iv_array_con),len(df_iv_cur[end:,:]))
            count_list.append(np.sum(np.sum(df_iv_cur[end:(end+end_l),:])))
            drug_num.append(np.sum(df_iv_cur[end:(end+end_l),:]*iv_array_con[:end_l,:]))

            #drug_denom.append(np.maximum(np.sum(denom_by_loc_iv[end:]),np.sum(df_iv_cur[end:(end+end_l),:])))
            #drug_denom = np.array(drug_denom)
            #drug_denom = np.maximum(np.sum(np.sum(bin_array)),drug_denom)

            ### these three lines testing a different way to do the denominator
            extra = np.sum(np.maximum(0, np.sum(df_iv_cur[end:(end+end_l)], axis=0) - bin_scores))
            outside_regimen = np.sum(np.sum(df_iv_cur_extra[end:(end+end_l)], axis=0))
            drug_denom.append(np.sum(bin_scores) + extra + outside_regimen + reg_drugs_missing_sum)
            drug_denom = np.array(drug_denom)

            score_list = drug_num/drug_denom

            new_loc_list = new_loc_list+seg_st ### seems like seg_st is being doubled?
            
            
            
            if len(ideal_loc_list)>0:
                defined_end = max(new_loc_list)+cycle_len
            score_list = np.array(score_list)
        #If rg had IV drug but none found in segment, need to score as zero
        elif (len(iv_drugs_found)==0) & (len(iv_drugs_cur)>0):
            ideal_loc_list = [seg_st]
            new_loc_list = [seg_st]
            diff_list = np.array([0])
            score_list = np.array([0])
            count_list = np.array([0])
        
        
        if len(po_drugs_found)>0:
            drug_list = list(po_drugs_found)
            drug_scores = df_po.iloc[seg_st:seg_end][drug_list].sum(axis = 0)
            found_po_drugs = set(drug_scores[drug_scores > 0].index)

            #matched_po_drugs = list(pt_po_drugs.intersection(po_drugs_cur))
            matched_po_drugs = list(found_po_drugs.intersection(po_drugs_cur))

            n_rg_po_drugs = len(po_drugs_cur)
            #total_po_length = float(len(pt_po_drugs.union(po_drugs_cur)))
            total_po_length = float(len(found_po_drugs.union(po_drugs_cur)))

            n_rg_po_drugs = total_po_length #### this is the one modification to make denominator the union
          #if patient has IV drugs as well, score per cycle found
            po_score_list = list()
            if len(new_loc_list)>1:
                for i in range(len(new_loc_list)-1):
                    po_score_cur = np.sum(np.sum(np.array(df_po.loc[new_loc_list[i]:new_loc_list[i+1],matched_po_drugs]),axis=0)>0)
                    po_score_list.append(po_score_cur/n_rg_po_drugs)
                po_score_cur = np.sum(np.sum(np.array(df_po.loc[new_loc_list[i]:,matched_po_drugs]),axis=0)>0)
                po_score_list.append(po_score_cur/n_rg_po_drugs)
            else:
                if len(matched_po_drugs)>0:
                    po_score_list = [np.sum(np.sum(np.array(df_po.loc[seg_st:seg_end,matched_po_drugs]),axis=0)>0)/n_rg_po_drugs]
                else:
                    po_score_list = [0]
            po_score_list = np.array(po_score_list)
        else:
            po_score_list = np.zeros((1,len(score_list)))[0]
        score_list = np.array(score_list)
        if (len(po_drugs_found)>0) & (len(iv_drugs_cur)==0):
            ideal_loc_list = [seg_st]
            new_loc_list = [seg_st]
            diff_list = np.array([0])
            score_list = np.array([1])
            count_list = np.array([1])
        tot_score = (l_iv*(score_list) + l_po*po_score_list)/(l_po+l_iv) ### weighs all PO drugs as 1 IV
        if type(tot_score)==np.float64:
            tot_score = np.array([tot_score])
        return tot_score,count_list,new_loc_list,ideal_loc_list,diff_list,score_list,defined_end
