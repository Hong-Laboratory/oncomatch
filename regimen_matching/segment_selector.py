import logging
import pandas as pd
import numpy as np
from collections import Counter
from .protocol_selector import ProtocolSelector
from .defaults import ALGORITHM
from .utils import (
    calc_sum_score_with_cycle_len,
    calc_mean_score_with_cycle_len,
    calc_mean_score,
    calc_sum_score_with_counts,
    calc_mean_score_with_counts,
    reindex_cycle_col,
    merge_sets,
    create_seg_sets_from_array,
    find_max_idx,
    merge_protocol_segments,
    greedy_segment_selection_list,
)
from .utils_across_dx import greedy_segment_selection_list_across_dx, validate_dx_idx_consistency
from .utils_across_dx2 import greedy_segment_selection_list_across_dx as greedy_segment_selection_list_across_dx2

class SegmentSelector:
    """
    Applies a greedy algorithm to select the best, non-overlapping set of
    treatment segments from a list of candidates.
    """
    def __init__(self, data_model):
        """
        Initializes the SegmentSelector.

        Args:
            regimen_data: The regimen database (e.g., RG_uniq DataFrame).
        """
        self.data_model = data_model
        self.regimen_data = self.data_model.get_rg_uniq()
        self.protocol_selector = ProtocolSelector(self.data_model,cycle_col = 'Cycle_index')

    def select_segments(self, candidate_segments_list, regimen_indices_list, df_time, Dx_group_names=None, patient_id="Unknown"):
        """
        Selects the best, non-overlapping segments from a list of candidates.
        This method is a translation of the legacy `define_best_segs_across_Dx_fits` function.
        
        Args:
            candidate_segments_list: List of candidate segment DataFrames
            regimen_indices_list: List of regimen indices for each disease group
            df_time: Time-series drug administration data
            Dx_group_names: List of disease group names for validation (optional)
            patient_id: Patient identifier for error reporting (optional)
        """
        return self._define_best_segs_across_Dx_fits(candidate_segments_list, self.regimen_data, df_time, regimen_indices_list, Dx_group_names, patient_id)

    ### notes to myself about how this works
    ### creates a set of dataframe of cycles (each diagnosis will be none overlapping but accros dx will not be)
    ### scores the segments (does mean/sum)
    ### combines the cycles into continuous segments
    ### groups by drugs

    def _define_best_segs_across_Dx_fits(self, df_segs_list_input, RG_uniq, df_time, rg_idx_list, Dx_group_names=None, patient_id="Unknown"):
        df_segs_all = list()
        segs_final = list()
        cycles_pre_protocol = pd.DataFrame()
        cycle_final = pd.DataFrame()
        Dx_final = list()

        for i in range(len(df_segs_list_input)):
            if len(df_segs_list_input[i]) > 0:
                segs_cur = df_segs_list_input[i].copy()
                # Assign Dx_idx to track which disease group this segment came from
                # This index will be used later to map back to Dx_group_names

                ### added this line to map to correct regimen
                segs_cur.iloc[:, 0] = [rg_idx_list[i][j] for j in list(segs_cur.iloc[:, 0])]
                segs_cur['Dx_idx'] = int(i)
                
                if len(df_segs_all) > 0:
                    df_segs_all = pd.concat([df_segs_all, segs_cur])
                else:
                    df_segs_all = segs_cur
        
        if len(df_segs_all) > 0:
            df_segs_all = df_segs_all.reset_index(drop=True)
            segs_all = np.zeros((len(df_segs_all), 7))
            segs_all[:, 0:3] = np.array(df_segs_all.iloc[:, 0:3])
            segs_all[:, 3] = [calc_mean_score(df_segs_all.loc[i, 'Score'], RG_uniq.loc[df_segs_all.loc[i, 'Seg_RG'], 'Cycle_len'], df_segs_all.loc[i, 'drugs_present']) for i in range(len(df_segs_all))]
            segs_all[:, 4] = [calc_sum_score_with_counts(df_segs_all.loc[i, 'Score'], 1, df_segs_all.loc[i, 'drugs_present'], df_segs_all.loc[i, 'Count']) for i in range(len(df_segs_all))]
            by_cyc_len = [calc_mean_score_with_counts(df_segs_all.loc[i, 'Score'], RG_uniq.loc[df_segs_all.loc[i, 'Seg_RG'], 'Cycle_len'], df_segs_all.loc[i, 'drugs_present'], df_segs_all.loc[i, 'Count']) for i in range(len(df_segs_all))]
            segs_all[:, 5] = [len(i) for i in df_segs_all['Count'].tolist()]
            segs_all[:, 6] = [i for i in df_segs_all['Dx_idx'].tolist()]
            cycle_info = df_segs_all.iloc[:, 3:].reset_index(drop=True)
            cycle_info = cycle_info.drop(columns=['Dx_idx'])

            ### identifies temporally overlapping segments
            seg_sets, _ = create_seg_sets_from_array(segs_all)

            segs_final = np.zeros((0, segs_all.shape[1]))
            cycle_final = pd.DataFrame(index=[], columns=cycle_info.columns)
            Dx_final = list()

            for k in range(len(seg_sets)):
                seg_set_cur = list(seg_sets[k])
                drug_lists = list()
                segs_cur = segs_all[seg_set_cur, :].copy()
                cycle_cur = cycle_info.loc[seg_set_cur, :].copy().reset_index(drop=True)
                
                # Build drug lists for each segment
                for j in range(len(seg_set_cur)):
                    drug_lists.append(set(RG_uniq.loc[segs_cur[j, 0], 'Drug_list']))
                
                # Create drug-based subdivision: group segments that share drugs
                # This allows segments with non-overlapping drugs to coexist in time
                drug_sets = list()
                for i in range(len(drug_lists)):
                    sets_cur = [i]
                    for j in range(len(drug_lists)):
                        if i != j:
                            intersect_cur = drug_lists[i].intersection(drug_lists[j])
                            if len(intersect_cur) > 0:
                                sets_cur.append(j)
                    drug_sets.append(set(sets_cur))
                drug_sets = merge_sets(drug_sets)
                
                # Process each drug-based subset separately
                for i in range(len(drug_sets)):
                    current_drugs = list(set().union(*drug_lists))
                    drug_set_cur = list(drug_sets[i])
                    segs_input = segs_cur[drug_set_cur, :]
                    cycle_info_input = cycle_cur.loc[drug_set_cur, :].reset_index(drop=True)


                    # Run greedy selection on this drug subset
                    segs_output_mean, cycle_output_mean = self._greedy_segment_selection_list_across_dx(
                        RG_uniq, df_time[current_drugs], segs_input, cycle_info_input, 1,
                        calc_sum_score_with_cycle_len, calc_mean_score_with_counts
                    )

                    #segs_input = segs_input.copy()
                    ### new section

                    og_index = np.array(seg_set_cur)[np.array(drug_set_cur)]
                    def score_weights(x):
                        subset = df_time.loc[int(x[1]):int(x[2])][current_drugs]
                        cols_nonzero = set(subset.columns[(subset != 0).any(axis=0)])
                        if len(cols_nonzero)==0: return 0
                        return len(cols_nonzero.intersection(RG_uniq.loc[x[0], 'Drug_list'])) / float(len(cols_nonzero))
                    segs_input[:, 3] = [calc_mean_score(df_segs_all.loc[j, 'Score'],
                                                      RG_uniq.loc[df_segs_all.loc[j, 'Seg_RG'], 'Cycle_len'],
                                                      df_segs_all.loc[j, 'drugs_present'])*score_weights(segs_all[j,:])
                                      for j in og_index]
                    segs_input[:, 4] = [score_weights(segs_all[j,:])*
                        calc_sum_score_with_counts(df_segs_all.loc[j, 'Score'], 1, df_segs_all.loc[j, 'drugs_present'],
                                                   df_segs_all.loc[j, 'Count']) for j in og_index]
                    ### end new section
                    ### we want to
                    segs_output_adj, cycle_output_adj = greedy_segment_selection_list_across_dx2(
                        RG_uniq, df_time[current_drugs], segs_input, cycle_info_input, 1,
                        calc_sum_score_with_cycle_len, calc_mean_score_with_counts
                    )
                    segs_output_mean = segs_output_adj
                    cycle_output_mean = cycle_output_adj
                    
                    # Also run with cycle-length-based scoring
                    #segs_input[:, 4] = [by_cyc_len[seg_set_cur[drug_set_cur[j]]]
                    #                    for j in range(len(drug_set_cur))]
                    #segs_output_len, cycle_output_len = self._greedy_segment_selection_list_across_dx(
                    #    RG_uniq, df_time[current_drugs], segs_input, cycle_info_input, 1,
                    #    calc_sum_score_with_cycle_len, calc_sum_score_with_counts
                    #)
                    segs_input[:, 4] = [by_cyc_len[seg_set_cur[drug_set_cur[j]]]*score_weights(segs_all[og_index[j], :])
                                        for j in range(len(drug_set_cur))]
                    segs_output_len, cycle_output_len = greedy_segment_selection_list_across_dx2(
                        RG_uniq, df_time[current_drugs], segs_input, cycle_info_input, 1,
                        calc_sum_score_with_cycle_len, calc_sum_score_with_counts
                    )
                    
                    # Choose between mean-based and cycle-length-based scoring
                    equivalent_size = 0
                    len_mean = len(np.unique(segs_output_mean[:, 0]))
                    len_len = len(np.unique(segs_output_len[:, 0]))
                    
                    if len_len > len_mean:
                        segs_output_big = segs_output_len
                        segs_output_small = segs_output_mean
                        cycle_output_big = cycle_output_len
                        cycle_output_small = cycle_output_mean
                        len_big = len_len
                        len_small = len_mean
                    elif len_len < len_mean:
                        segs_output_big = segs_output_mean
                        segs_output_small = segs_output_len
                        cycle_output_big = cycle_output_mean
                        cycle_output_small = cycle_output_len
                        len_small = len_len
                        len_big = len_mean
                    else:
                        equivalent_size = 1
                        segs_output = segs_output_mean
                        cycle_output = cycle_output_mean
                    
                    if equivalent_size == 0:
                        if (len_big - 2) <= len_small:
                            big_score = np.sum([calc_mean_score_with_counts(cycle_output_big.loc[i, 'Score'], 1, cycle_output_big.loc[i, 'drugs_present'], cycle_output_big.loc[i, 'Count']) * len(cycle_output_big.loc[i, 'Score']) for i in range(len(cycle_output_big))])
                            small_score = np.sum([calc_mean_score_with_counts(cycle_output_small.loc[i, 'Score'], 1, cycle_output_small.loc[i, 'drugs_present'], cycle_output_small.loc[i, 'Count']) * len(cycle_output_small.loc[i, 'Score']) for i in range(len(cycle_output_small))])
                            if big_score >= (small_score + 0.1):
                                all_seg_lens = [len(cycle_output_big.loc[i, 'Score']) for i in range(len(cycle_output_big))]
                                if np.min(all_seg_lens) >= 2:
                                    segs_output = segs_output_big
                                    cycle_output = cycle_output_big
                                else:
                                    segs_output = segs_output_small
                                    cycle_output = cycle_output_small
                            else:
                                segs_output = segs_output_small
                                cycle_output = cycle_output_small
                        else:
                            segs_output = segs_output_small
                            cycle_output = cycle_output_small
                    else:
                        segs_output = segs_output_mean
                        cycle_output = cycle_output_mean

                    # Validate Dx_idx consistency before adding to final results
                    if Dx_group_names is not None:
                        validate_dx_idx_consistency(segs_output, Dx_group_names, patient_id)
                    

                    #### easiest place to put
                    ### refine protocols here

                    #### need to redefine the inputs/outputs

                    if len(segs_output) == 0: continue ## no segs to process

                    cycle_output['Cycle_index'] = segs_output[:, 0].astype(int)
                    cycle_output['Segment_start'] = segs_output[:, 1]
                    cycle_output['Segment_end'] = segs_output[:,2]
                    cycle_output['Dx'] = segs_output[:, 6]
                    cycle_output = cycle_output.sort_values(by='Segment_start', ascending=True)
                    if cycles_pre_protocol.empty:
                        cycles_pre_protocol = cycle_output.copy()
                    else:
                        cycles_pre_protocol = pd.concat([cycles_pre_protocol,
                                                         cycle_output],axis = 0).reset_index(drop = True)
        try:
            cycles_pre_protocol = cycles_pre_protocol.sort_values('Segment_start', ascending=True)
        except KeyError:
            x = 1

        for dx,dx_cycles in cycles_pre_protocol.groupby('Dx'):
            groups = (dx_cycles['Segment_start'] - dx_cycles['Segment_end'].shift() >
                      ALGORITHM.PROTOCOL_LIMIT).cumsum()
            for _,subdf in dx_cycles.groupby(groups):
                cycle_array = explode_all_lists(subdf)
                try:
                    protocol_array = self.protocol_selector.assign(cycle_array)
                except Exception as e:
                    raise(e)
                if protocol_array is None:
                    logging.warning("No protocol contains or resembles the cycles of patient %s starting on day %s; "
                                    "they are left unassigned", patient_id, subdf['Segment_start'].iloc[0])
                    continue

                #### we will need to collapse
                ### back to single regimens
                list_cols = ['Score','Count','ideal_st','actual_st','day_diff',
                             'drugs_present','Cycle_index','Dx','Segment_start','Segment_end','protocol_cycle',
                             'protocol_cycle_name','protocol_position']
                append_cols = ['Holiday']
                key_col = 'assigned_protocol'
                max_cols = ['segment_score','segment_id',key_col]
                change = protocol_array[key_col] != protocol_array[key_col].shift()
                group_id = change.cumsum()
                protocol_array['Therapy_line'] = group_id
                agg_dict = {x:list for x in list_cols}
                for x in max_cols: agg_dict[x] = 'max'
                for x in append_cols: agg_dict[x] = lambda x: list(set().union(*x))
                protocol_condensed = protocol_array.groupby('Therapy_line',
                                                            as_index = False).agg(agg_dict)
                protocol_condensed['Protocol_Start'] = protocol_condensed['actual_st'].apply(min)
                protocol_condensed['Protocol_End'] = np.where(
                    protocol_condensed['actual_st'].apply(max).shift(-1).notna(),
                    np.minimum(protocol_condensed['Segment_end'].apply(max),
                               protocol_condensed['actual_st'].apply(max).shift(-1)),
                    protocol_condensed['Segment_end'].apply(max)
                )
                #protocol_condensed['Assigned_Cycle_Index'] =
                protocol_condensed['Diagnosis'] = protocol_condensed['Dx'].apply(
                    lambda x: Counter(x).most_common(1)[0][0] if x else None
                ).astype(int)

                ### combining outputs here
                ### new, just trying to keep input/outputs somewhat static
                Dx_file = Dx_final + [int(j) for j in protocol_condensed['Diagnosis'].values]
                if cycle_final.empty:
                    cycle_final = protocol_condensed.copy()
                else:
                    cycle_final = pd.concat([cycle_final,protocol_condensed],axis = 0).reset_index(drop = True)

        if cycle_final.empty:
            return None, cycle_final, None
        cycle_final['Therapy_line'] = cycle_final.groupby('Diagnosis')['Protocol_Start'].rank(method='first')
        return None,cycle_final,None #### adjusted output with protocols
        #return segs_final, cycle_final, Dx_final

    def _greedy_segment_selection_list_across_dx(self, RG, df_time, seg_array_in, cycle_info_st, cycle_num_cutoff, func3, func4):
        """
        This method delegates to greedy_segment_selection_list_across_dx which handles 4-parameter func4.
        """
        return greedy_segment_selection_list_across_dx(RG, df_time, seg_array_in, cycle_info_st, cycle_num_cutoff, func3, func4)


def is_list_like(x) -> bool:
    return isinstance(x, (list, tuple, np.ndarray))

def explode_all_lists(df,exclude_cols = ['Holiday']):
    list_cols = [col for col in df.columns if df[col].apply(is_list_like).any()
                 and col not in exclude_cols]
    if len(list_cols) == 0: return df.copy()
    try:
        return df.explode(list_cols)
    except ValueError:
        pass

