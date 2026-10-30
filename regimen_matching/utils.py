import numpy as np
import pandas as pd
from math import gcd
from numpy.fft import fft, ifft
from math import log
from .defaults import ALGORITHM

def calc_sum_score_with_cycle_len(val_list,cycle_len,drug_presence_penalty):
    result = [ai * bi for ai, bi in zip(val_list, drug_presence_penalty)]
    return np.sum(result)*cycle_len

def calc_mean_score_with_cycle_len(val_list,cycle_len,drug_presence_penalty):
    result = [ai * bi for ai, bi in zip(val_list, drug_presence_penalty)]
    return np.mean(np.mean(result)*cycle_len)

def calc_sum_score_with_cycle_score(val_list,cycle_score,drug_presence_penalty):
    #base_score = [ai * bi for ai, bi in zip(val_list, drug_presence_penalty)]
    base_score = [ai for ai, bi in zip(val_list, drug_presence_penalty)]
    return combine_cycle_scores(base_score,cycle_score = cycle_score)
    #return np.sum(result)*cycle_score

def calc_mean_score_with_cycle_score(val_list,cycle_score,drug_presence_penalty,use_penalty = False):
    if use_penalty:
        result = [ai**2 * bi for ai, bi in zip(val_list, drug_presence_penalty)]
    else:
        result = [ai ** 2 for ai, bi in zip(val_list, drug_presence_penalty)]
    return np.mean(np.mean(result)*cycle_score)

def calc_mean_score(val_list,multiplier,drug_presence_penalty):
    result = [ai * bi for ai, bi in zip(val_list, drug_presence_penalty)]
    return np.mean(result)*multiplier

def calc_mean_score_squared(val_list,multiplier,drug_presence_penalty,use_penalty = False):
    if use_penalty:
        result = [ai**2 * bi for ai, bi in zip(val_list, drug_presence_penalty)]
    else:
        result = [ai ** 2 for ai, bi in zip(val_list, drug_presence_penalty)]
    return np.mean(result)*multiplier

def calc_sum_score_with_counts(val_list,multiplier,drug_presence_penalty,counts_list):
    result = [ai *bi* ci for ai, bi,ci in zip(val_list, drug_presence_penalty,counts_list)]
    return np.sum(result)

def calc_mean_score_with_counts(val_list,multiplier,drug_presence_penalty,counts_list):
    result = [ai *bi* ci for ai, bi,ci in zip(val_list, drug_presence_penalty,counts_list)]
    return np.mean(result)

def combine_cycle_scores(scores,cycle_score = 1):
    scores = np.array(scores)
    ### intuition, define the score at which adding a cycle should decrease the overall score
    try:
        return np.sum(scores**2*cycle_score - ALGORITHM.ZERO_OFFSET*(1-scores**2)*cycle_score)
    except:
        x = 1




def reindex_cycle_col(Score_cur,Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur,j,idx):
    if j == -1:
        Score_cur = [Score_cur[i] for i in idx]
        Count_cur = [Count_cur[i] for i in idx]
        ideal_st_cur = [ideal_st_cur[i] for i in idx]
        actual_st_cur = [actual_st_cur[i] for i in idx]
        day_diff_cur = [day_diff_cur[i] for i in idx]
        drug_presence_cur = [drug_presence_cur[i] for i in idx]
    else:
        Score_cur[j] = [Score_cur[j][i] for i in idx]
        Count_cur[j] = [Count_cur[j][i] for i in idx]
        ideal_st_cur[j] = [ideal_st_cur[j][i] for i in idx]
        actual_st_cur[j] = [actual_st_cur[j][i] for i in idx]
        day_diff_cur[j] = [day_diff_cur[j][i] for i in idx]
        drug_presence_cur[j] = [drug_presence_cur[j][i] for i in idx]
    return Score_cur,Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur

def merge_sets(lsts):
    sets = [set(lst) for lst in lsts if lst]
    merged = True
    while merged:
        merged = False
        results = []
        while sets:
            common, rest = sets[0], sets[1:]
            sets = []
            for x in rest:
                if x.isdisjoint(common):
                    sets.append(x)
                else:
                    merged = True
                    common |= x
            results.append(common)
        sets = results
    return sets

def create_seg_sets_from_array(segs):
    segment_array_sets = list()
    seg_sets = list()
    for i in range(segs.shape[0]):
        segment_array_sets.append(set(list(range(int(segs[i,1]),int(segs[i,2])))))

    for i in range(len(segment_array_sets)):
        sets_cur = [i]
        for j in range(len(segment_array_sets)):
            if i !=j:
                intersect_cur = segment_array_sets[i].intersection(segment_array_sets[j])
                if len(intersect_cur)>0:
                    sets_cur.append(j)
        seg_sets.append(set(sets_cur))
    seg_sets = merge_sets(seg_sets)
    return seg_sets,segment_array_sets

def find_max_idx(cur_segs_toss,col,bad_rows):
    cur_segs_toss[bad_rows,col] = 0
    max_val = max(cur_segs_toss[:,col])
    if max_val >0:
        max_idx = np.where(cur_segs_toss[:,col]==max_val)[0]
        if len(max_idx)>0:
            max_idx = max_idx[np.argmax(cur_segs_toss[max_idx,3])]
    else:
        max_val = None
        max_idx = None
    return max_idx, max_val

def merge_protocol_segments(seg_array, cycle_info, drug_combo_reg_binary, neg_combo_binary, RG_pt, n_pt):
    holiday_list = []
    new_seg_array = np.zeros((0, 7))
    regimen_ends = np.zeros((n_pt, len(RG_pt)))
    
    # Create new_cycle_info without the 'Holiday' column initially
    cols = [c for c in cycle_info.columns if c != 'Holiday']
    new_cycle_info = pd.DataFrame(columns=cols)
    rg_ends = np.where(np.sum(regimen_ends, axis=1) > 0)[0]
    #### is this all zeros, where is regimen_ends ever defined

    rg_found = np.unique(seg_array[:, 0]).astype(int)

    for r in rg_found:
        drug_combo_idx = np.where(drug_combo_reg_binary[:, r])[0]
        idx = np.where(seg_array[:, 0] == r)[0]
        cur_segs = seg_array[idx, :]
        cur_cycles = cycle_info.loc[idx, :].reset_index(drop=True)
        cur_segs = cur_segs[np.argsort(cur_segs[:, 1]), :]
        
        merge_list = [[0]]
        holiday_list_cur = [[]]
        i_cur = 0

        for s in range(1, cur_segs.shape[0]):
            s_st = int(cur_segs[s-1, 2])
            s_ed = int(cur_segs[s, 1] + 1)
            test_middle_for_exceptions = np.sum(neg_combo_binary[s_st:s_ed, drug_combo_idx])
            not_between = not any(s_st < num < s_ed for num in rg_ends)
            
            if test_middle_for_exceptions == 0 and not_between:
                holiday_list_cur[i_cur].append((s_st, s_ed - 1))
                merge_list[i_cur].append(s)
            else:
                merge_list.append([s])
                holiday_list_cur.append([])
                i_cur += 1

        new_seg_array_cur = np.zeros((0, 7))
        scores, counts, ideal_sts, actual_sts, day_diffs, drugs_presents = [], [], [], [], [], []

        for jj,merge_indices in enumerate(merge_list):
            new_row = np.zeros((1, 7))
            cur_rows = merge_indices

            new_row[0, 0:2] = cur_segs[cur_rows[0], 0:2]
            new_row[0, 2] = cur_segs[cur_rows[-1], 2]
            ### scores gets docked by the number of holidays
            new_row[0, 3] = max(0,cur_segs[cur_rows, 3].sum() -
                                ALGORITHM.HOLIDAY_PENALTY*len(holiday_list_cur[jj]))
            new_row[0, 5] = cur_segs[cur_rows, 5].sum()
            # Fix division by zero
            if new_row[0, 5] > 0:
                new_row[0, 4] = max(0, np.mean(cur_segs[cur_rows, 4]) -
                                    ALGORITHM.HOLIDAY_PENALTY*len(holiday_list_cur[jj]) / new_row[0, 5])
                new_row[0, 4] = max(0, np.mean(cur_segs[cur_rows, 4]) -
                                    ALGORITHM.HOLIDAY_PENALTY*len(holiday_list_cur[jj]) / new_row[0, 5])
            else:
                new_row[0, 4] = 0
            new_row[0, 6] = cur_segs[cur_rows[0], 6]

            for col in ['Score', 'Count', 'ideal_st', 'actual_st', 'day_diff', 'drugs_present']:
                merged_values = [val for idx in cur_rows for val in cur_cycles.loc[idx, col]]
                if col == 'Score':
                    scores.append(merged_values)
                elif col == 'Count':
                    counts.append(merged_values)
                elif col == 'ideal_st':
                    ideal_sts.append(merged_values)
                elif col == 'actual_st':
                    actual_sts.append(merged_values)
                elif col == 'day_diff':
                    day_diffs.append(merged_values)
                elif col == 'drugs_present':
                    drugs_presents.append(merged_values)

            new_seg_array_cur = np.vstack([new_seg_array_cur, new_row])

        if len(scores) > 0:
            new_cycle_info_cur = pd.DataFrame({
                'Score': scores,
                'Count': counts,
                'ideal_st': ideal_sts,
                'actual_st': actual_sts,
                'day_diff': day_diffs,
                'drugs_present': drugs_presents
            })
            new_cycle_info = pd.concat([new_cycle_info, new_cycle_info_cur], axis=0).reset_index(drop=True)
        
        if new_seg_array_cur.size > 0:
            new_seg_array = np.vstack([new_seg_array, new_seg_array_cur])
        holiday_list.extend(holiday_list_cur)

    new_cycle_info['Holiday'] = holiday_list
    return new_seg_array, new_cycle_info

def greedy_segment_selection_list(RG,df_time,seg_array_in,cycle_info_st,cycle_num_cutoff,
                                  func3,func4,func3_column = 'Cycle_score',
                                  primary_score_col = 3,secondary_score_col = 4):
    cur_segs = seg_array_in.copy()

    if primary_score_col == 3:
        overlap_func = func3
    elif primary_score_col == 4:
        overlap_func = func4
    else:
        raise ValueError("Score column must be 3 or 4")
    
    # Add a column to see if all drugs in regimen were at least given once during the segment
    all_drugs_given = np.zeros((len(cur_segs),1))
    given_drugs = set(df_time.columns[1:])
    for i in range(len(cur_segs)):
        drugs_cur_list = RG.loc[cur_segs[i,0],'Drug_list']
        drugs_cur = set(drugs_cur_list)
        if len(drugs_cur-given_drugs)==0:
            test_all = (df_time.loc[cur_segs[i,1]:cur_segs[i,2],drugs_cur_list] == 1).any().all()
            if test_all:
                all_drugs_given[i,0] = 1
    
    cur_segs = np.concatenate((cur_segs, all_drugs_given), axis=1)
    
    # Extract cycle info data - must use tolist() to preserve list-of-lists structure
    Score_cur = cycle_info_st['Score'].tolist()
    Count_cur = cycle_info_st['Count'].tolist()
    ideal_st_cur = cycle_info_st['ideal_st'].tolist()
    actual_st_cur = cycle_info_st['actual_st'].tolist()
    day_diff_cur = cycle_info_st['day_diff'].tolist()
    Holiday_cur = cycle_info_st['Holiday'].tolist()
    drug_presence_cur = cycle_info_st['drugs_present'].tolist()
    
    seg_width = cur_segs.shape[1]
    keep_seg = np.zeros((0,seg_width))
    keep_idx = list()
    fit_idx_list = list()
    fit_cutoff = 0.25
    s = 0
    #initialize for while loop
    segs_list = list(range(cur_segs.shape[0]))
    st_idx = list(range(cur_segs.shape[0]))
    remaining_idx = list(range(cur_segs.shape[0]))
    cycle_info_cur = cycle_info_st
    s=0
    Score_keep = []
    Count_keep = []
    ideal_st_keep = []
    actual_st_keep = []
    day_diff_keep = []
    Holiday_keep = []
    drug_presence_keep = []
    while len(cur_segs) > 0:
        s += 1
        
        # Identify rows that are too small for score testing
        bad_rows = [i for i in range(cur_segs.shape[0]) if len(Score_cur[i]) < cycle_num_cutoff]
        bad_rows1 = [i for i in range(cur_segs.shape[0]) if np.mean(Score_cur[i]) < fit_cutoff]
        bad_rows = list(set(bad_rows).union(set(bad_rows1)))
        #max_idx, max_val = find_max_idx(cur_segs, 4, bad_rows)
        max_idx, max_val = find_max_idx(cur_segs, primary_score_col, bad_rows)

        # At least try to exclude segments that dont have ALL meds within the regimen
        if max_idx == None:
            bad_rows = np.where(cur_segs[:, 7] == 0)
            #max_idx, max_val = find_max_idx(cur_segs, 3, bad_rows)
            max_idx, max_val = find_max_idx(cur_segs, 4, bad_rows)
        
        if max_idx == None:
            max_val = max(cur_segs[:, primary_score_col])
            max_idx = np.where(cur_segs[:, primary_score_col] == max_val)[0]
            if len(max_idx) > 0:
                #max_idx = max_idx[np.argmax(cur_segs[max_idx, 3])]
                max_idx = max_idx[np.argmax(cur_segs[max_idx, secondary_score_col])]
        
        # Break if no valid segment found
        if max_idx is None or (isinstance(max_idx, np.ndarray) and len(max_idx) == 0):
            break

        top_seg = cur_segs[max_idx,:].flatten()
        cur_mean = top_seg[primary_score_col]
        #better_means_idx = list(np.where(cur_segs[:,3]>cur_mean)[0])
        better_means_idx = list(np.where(cur_segs[:,primary_score_col]>(cur_mean))[0])
        left = top_seg[1]
        right = top_seg[2]
        #grab all overlapping segments
        left_overlap = set([i for i in range(len(cur_segs)) if (cur_segs[i,1]<top_seg[1]) & (cur_segs[i,2]>top_seg[1])])
                
        right_overlap = set([i for i in range(len(cur_segs)) if (cur_segs[i,1]<top_seg[2]) & (cur_segs[i,2]>top_seg[2])])
        both_overlap = left_overlap.intersection(right_overlap)
        left_overlap = list(left_overlap-both_overlap)
        right_overlap = list(right_overlap-both_overlap)
        left_subs = list()
        right_subs = list()
        for i in list(left_overlap):
            left_score_list = [Score_cur[i][j] for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j]<top_seg[1]]
            left_drug_presence = [drug_presence_cur[i][j] for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j]<top_seg[1]]
            if len(left_score_list)>0:
                #test_score = overlap_func(left_score_list,RG.loc[cur_segs[i,0],func3_column],left_drug_presence)
                test_score = overlap_func(left_score_list,1,left_drug_presence)
                if test_score>cur_mean:
                    left_subs.append(i)
        for i in list(right_overlap):
            right_scores_list = [Score_cur[i][j] for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j]>top_seg[2]]
            right_drug_presence = [drug_presence_cur[i][j] for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j]>top_seg[2]]
            
            if len(right_scores_list)>0:
                #test_score = overlap_func(right_scores_list,RG.loc[cur_segs[i,0],func3_column],right_drug_presence)
                test_score = overlap_func(right_scores_list,1,right_drug_presence)
                if test_score>cur_mean:
                    right_subs.append(i)

        #if segments are completely contained within longer one, I think this represents a drug that is incompatible with regimen
        #so only considering regimens that are on one side or another. 
        internal_overlap = [i for i in range(len(cur_segs)) if (cur_segs[i,1]>=top_seg[1]) & (cur_segs[i,2]<=top_seg[2])]
        external_overlap = [i for i in range(len(cur_segs)) if (cur_segs[i,1]<top_seg[1]) & (cur_segs[i,2]>top_seg[2])]

        #potential edge substitutes
        sub_right_idx = list()
        sub_left_idx = list()
        right_seg = np.zeros((0,seg_width))
        left_seg = np.zeros((0,seg_width))
        left_subs = list(set(left_overlap).intersection(set(better_means_idx)))
        sub_left_idx = []
        sub_right_idx = []
        if len(left_subs)>0:
            if np.max(cur_segs[left_subs,5])>(top_seg[5]-2):
                left_segs = cur_segs[left_subs,:]
                sub_left_idx = np.argmax(left_segs[:,4])
                sub_left_idx = [left_subs[sub_left_idx]]
        right_subs = list(set(right_overlap).intersection(set(better_means_idx)))
        if len(right_subs)>0:
            if np.max(cur_segs[right_subs,5])>(top_seg[5]-2):
                right_segs = cur_segs[right_subs,:]
                sub_right_idx = np.argmax(right_segs[:,4])
                sub_right_idx = [right_subs[sub_right_idx]]
        #finally, need to check that, if we have found substitutes for either side, that original is not completely abrogated
        if (len(sub_right_idx)>0) or (len(sub_left_idx)>0):
            if (len(sub_left_idx)>0):
                left = cur_segs[sub_left_idx,2]+1
            if (len(sub_right_idx)>0):
                right = cur_segs[sub_right_idx,1]
            kept_idx_from_top_seg = [i for i in range(len(actual_st_cur[max_idx])) if (actual_st_cur[max_idx][i]>=left) 
                                     & (actual_st_cur[max_idx][i]<right)]
        else:
            kept_idx_from_top_seg = range(len(Score_cur[max_idx]))

        if len(kept_idx_from_top_seg)==0:
            Score_cur,Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur=reindex_cycle_col(Score_cur,
                                                                              Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur,max_idx,kept_idx_from_top_seg)
            max_idx = []
        else:
            Score_cur,Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur=reindex_cycle_col(Score_cur,
                                                                               Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur,max_idx,kept_idx_from_top_seg)
            cur_segs[max_idx,1] = left
            cur_segs[max_idx,2] = right
            cur_segs[max_idx,3] = func3(Score_cur[max_idx],RG.loc[cur_segs[max_idx,0],
            func3_column],drug_presence_cur[max_idx])
            cur_segs[max_idx,4] = func4(Score_cur[max_idx],1,drug_presence_cur[max_idx])
            cur_segs[max_idx,5] = len(Count_cur[max_idx])

        if isinstance(max_idx,list):
            keep_all_idx_list =  max_idx+sub_left_idx+sub_right_idx
        else:
            keep_all_idx_list = [max_idx]+sub_left_idx+sub_right_idx
        left_end = np.min(cur_segs[keep_all_idx_list,1])
        right_end = np.max(cur_segs[keep_all_idx_list,2])
        keep_seg = np.concatenate((keep_seg,cur_segs[keep_all_idx_list,:]),axis=0)

        Score_keep = Score_keep+[Score_cur[i] for i in keep_all_idx_list]
        Count_keep = Count_keep+[Count_cur[i] for i in keep_all_idx_list]
        ideal_st_keep = ideal_st_keep+[ideal_st_cur[i] for i in keep_all_idx_list]
        actual_st_keep = actual_st_keep+[actual_st_cur[i] for i in keep_all_idx_list]
        day_diff_keep = day_diff_keep+[day_diff_cur[i] for i in keep_all_idx_list]
        drug_presence_keep = drug_presence_keep+[drug_presence_cur[i] for i in keep_all_idx_list]
        Holiday_keep = Holiday_keep + [Holiday_cur[i] for i in keep_all_idx_list]
        #keep_cycle = pd.concat([keep_cycle,cycle_info_cur.loc[keep_all_idx_list,:].copy()],axis=0).reset_index(drop=True)

        #now remove ALL overlapping segs from this fit
        if isinstance(max_idx,list):
            fit_segs = set.union(both_overlap,set(internal_overlap).union(set(external_overlap).union(set(right_overlap).union(set(left_overlap)))).union(set(max_idx)))
        else:
            fit_segs = set.union(both_overlap,set(internal_overlap).union(set(external_overlap).union(set(right_overlap).union(set(left_overlap)))).union(set([max_idx])))


        #now we have to take segs that were chopped and only keep sections that were not fit.
        bad_overhangs_to_add = list()
        keep_seg_indicies = list()

        for i in left_overlap:
            cur_segs[i,2] = left_end
            idx = [j for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j]<left_end]
            if len(idx)>0:
                Score_cur,Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur=reindex_cycle_col(Score_cur,
                                                                                          Count_cur,ideal_st_cur,actual_st_cur,
                                                                                                                day_diff_cur,drug_presence_cur,i,idx)
                cur_segs[i,3] = func3(Score_cur[i],RG.loc[cur_segs[i,0],func3_column],drug_presence_cur[i])
                cur_segs[i,4] = func4(Score_cur[i],1,drug_presence_cur[i])
                cur_segs[i,5] = len(Count_cur[i])
                #cur_segs[max_idx,3] = func3(Score_cur[i],RG.loc[cur_segs[max_idx,0],func3_column],drug_presence_cur[i])
                #cur_segs[max_idx,4] = func4(Score_cur[i],1,drug_presence_cur[i])
                #cur_segs[max_idx,5] = len(Count_cur[i])
                keep_seg_indicies.append(i)
            else:
                bad_overhangs_to_add.append(i)

        for i in right_overlap:
            cur_segs[i,1] = right_end
            idx = [j for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j]>=right_end]
            if len(idx)>0:
                Score_cur,Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur=reindex_cycle_col(Score_cur,
                                                                                          Count_cur,ideal_st_cur,actual_st_cur,day_diff_cur,drug_presence_cur,i,idx)
                cur_segs[i,3] = func3(Score_cur[i],RG.loc[cur_segs[i,0],func3_column],drug_presence_cur[i])
                cur_segs[i,4] = func4(Score_cur[i],1,drug_presence_cur[i])
                cur_segs[i,5] = len(Count_cur[i])
                #cur_segs[max_idx,3] = func3(Score_cur[i],RG.loc[cur_segs[max_idx,0],func3_column],drug_presence_cur[i])
                #cur_segs[max_idx,4] = func4(Score_cur[i],1,drug_presence_cur[i])
                #cur_segs[max_idx,5] = len(Count_cur[i])
                keep_seg_indicies.append(i)
            else:
                bad_overhangs_to_add.append(i)
        add_segs = np.zeros((0,cur_segs.shape[1]))

        Score_add = []
        Count_add = []
        ideal_st_add = []
        actual_st_add = []
        day_diff_add = []
        Holiday_add = []
        drug_presence_add = []
        for i in external_overlap:
            left_seg = cur_segs[i,:].reshape(1,seg_width).copy()
            right_seg = cur_segs[i,:].reshape(1,seg_width).copy()
            Score_left = Score_cur[i].copy()
            Score_right = Score_cur[i].copy()
            Count_left = Count_cur[i].copy()
            Count_right = Count_cur[i].copy()
            ideal_st_left = ideal_st_cur[i].copy()
            ideal_st_right = ideal_st_cur[i].copy()
            actual_st_left = actual_st_cur[i].copy()
            actual_st_right = actual_st_cur[i].copy()
            day_diff_left = day_diff_cur[i].copy()
            day_diff_right = day_diff_cur[i].copy()
            drug_presence_left = drug_presence_cur[i].copy()
            drug_presence_right = drug_presence_cur[i].copy()
            left_seg[0,2] = left_end
            right_seg[0,1] = right_end
            idx_right = [j for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j]>=right_end]
            idx_left = [j for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j]<left_end]
            if len(idx_left)>0:
                Score_left,Count_left,ideal_st_left,actual_st_left,day_diff_left,drug_presence_left=reindex_cycle_col(Score_left,
                                                                                          Count_left,ideal_st_left,actual_st_left,day_diff_left,drug_presence_left,-1,idx_left)
                left_seg[0,3] = func3(Score_left,RG.loc[cur_segs[i,0],func3_column],drug_presence_left)
                left_seg[0,4] = func4(Score_left,1,drug_presence_left)
                left_seg[0,5] = len(Count_left)
                Score_add = Score_add +[Score_left]
                Count_add = Count_add +[Count_left]
                ideal_st_add = ideal_st_add +[ideal_st_left]
                actual_st_add = actual_st_add +[actual_st_left]
                day_diff_add = day_diff_add + [day_diff_left]
                Holiday_add = Holiday_add + [Holiday_cur[i]]
                drug_presence_add = drug_presence_add + [drug_presence_left]
                add_segs = np.concatenate((add_segs,left_seg))
                #cycle_add = pd.concat([cycle_add,cycle_info_left])
            else:
                bad_overhangs_to_add.append(i)
            if len(idx_right)>0:
                Score_right,Count_right,ideal_st_right,actual_st_right,day_diff_right,drug_presence_right=reindex_cycle_col(Score_right,
                                                                                                          Count_right,ideal_st_right,actual_st_right,day_diff_right,drug_presence_right,-1,idx_right)
                right_seg[0,3] = func3(Score_right,RG.loc[cur_segs[i,0],func3_column],drug_presence_right)
                right_seg[0,4] = func4(Score_right,1,drug_presence_right)
                right_seg[0,5] = len(Score_right)
                Score_add = Score_add +[Score_right]
                Count_add = Count_add +[Count_right]
                ideal_st_add = ideal_st_add +[ideal_st_right]
                actual_st_add = actual_st_add +[actual_st_right]
                day_diff_add = day_diff_add + [day_diff_right]
                Holiday_add = Holiday_add + [Holiday_cur[i]]
                drug_presence_add = drug_presence_add + [drug_presence_right]
                add_segs = np.concatenate((add_segs,right_seg))
            else:
                bad_overhangs_to_add.append(i)
        bad_segs = [i for i in range(len(cur_segs)) if cur_segs[i,1]>=cur_segs[i,2]]

        #first select back out the non-overlapping segments that still have to be fit
        cur_segs_overlap = cur_segs[keep_seg_indicies,:]
        Score_overlap = [Score_cur[i] for i in keep_seg_indicies]
        Count_overlap = [Count_cur[i] for i in keep_seg_indicies]
        ideal_st_overlap = [ideal_st_cur[i] for i in keep_seg_indicies]
        actual_st_overlap = [actual_st_cur[i] for i in keep_seg_indicies]
        day_diff_overlap = [day_diff_cur[i] for i in keep_seg_indicies]
        Holiday_overlap = [Holiday_cur[i] for i in keep_seg_indicies]
        drug_presence_overlap = [drug_presence_cur[i] for i in keep_seg_indicies]
        fit_segs = list(fit_segs.union(bad_segs))
        unfit_idx = sorted(list(set(range(len(Score_cur)))-set(fit_segs)))

        cur_segs = np.delete(cur_segs, fit_segs, axis=0)
        Score_cur = [Score_cur[i] for i in unfit_idx]
        Count_cur = [Count_cur[i] for i in unfit_idx]
        ideal_st_cur = [ideal_st_cur[i] for i in unfit_idx]
        actual_st_cur = [actual_st_cur[i] for i in unfit_idx]
        day_diff_cur = [day_diff_cur[i] for i in unfit_idx]
        Holiday_cur = [Holiday_cur[i] for i in unfit_idx]
        drug_presence_cur = [drug_presence_cur[i] for i in unfit_idx]
        #now add in the segments that were overlapping
        cur_segs = np.concatenate((cur_segs,cur_segs_overlap,add_segs))
        #re identify the segments where all drugs are present
        if len(cur_segs)>0:
            cur_segs[:,7] = 0
            for i in range(len(cur_segs)):
                drugs_cur_list = RG.loc[cur_segs[i,0],'Drug_list']
                drugs_cur = set(drugs_cur_list)
                if len(drugs_cur-given_drugs)==0:
                    test_all = (df_time.loc[cur_segs[i,1]:cur_segs[i,2],drugs_cur_list] == 1).any().all()
                    if test_all:
                        cur_segs[i,7] = 1

        Score_cur = Score_cur + Score_overlap + Score_add
        Count_cur = Count_cur + Count_overlap +Count_add
        ideal_st_cur = ideal_st_cur + ideal_st_overlap +ideal_st_add
        actual_st_cur = actual_st_cur + actual_st_overlap +actual_st_add
        day_diff_cur = day_diff_cur + day_diff_overlap +day_diff_add
        drug_presence_cur = drug_presence_cur + drug_presence_overlap +drug_presence_add
        Holiday_cur = Holiday_cur + Holiday_overlap +Holiday_add
        col4_new = list()
        col3_new = list()
        for i in range(len(Holiday_cur)):
            if len(Holiday_cur[i])>0:
                #first see if we need to remove Holidays based on new endpoints
                keep_holiday = list()
                for j in range(len(Holiday_cur[i])):
                    if (Holiday_cur[i][j][1]<=cur_segs[i,1]) | (Holiday_cur[i][j][0]>=cur_segs[i,2]):
                        do_nothing = True
                    else:
                        keep_holiday.append(j)
                Holiday_cur[i] = [Holiday_cur[i][j] for j in keep_holiday]
                # Fix divide by zero: check if cur_segs[i,5] > 0 before dividing
                if cur_segs[i,5] > 0:
                    col4_new.append(np.maximum(0,func4(Score_cur[i],1,drug_presence_cur[i])-len(Holiday_cur[i])*ALGORITHM.HOLIDAY_PENALTY/cur_segs[i,5]))
                else:
                    col4_new.append(0)

                col3_new.append(func3(Score_cur[i],RG.loc[cur_segs[i,0],func3_column],drug_presence_cur[i]))
            else:
                col4_new.append(func4(Score_cur[i],1,drug_presence_cur[i]))
                col3_new.append(func3(Score_cur[i],RG.loc[cur_segs[i,0],func3_column],drug_presence_cur[i]))
        cur_segs[:,3] = col3_new
        cur_segs[:,4] = col4_new


        if len(cur_segs)!=len(Score_cur):
            print('THIS IS BAD')
        if s>1000:
            print('stuck in loop')
    keep_cycle = pd.DataFrame({'Score':Score_keep,'Count':Count_keep,'ideal_st':ideal_st_keep,
                                      'actual_st':actual_st_keep,'day_diff':day_diff_keep,'Holiday':Holiday_keep,
                              'drugs_present':drug_presence_keep})
    #print(keep_cycle)
    return keep_seg,keep_cycle





# ------------------ schedule helpers ------------------
def lcm(a, b):
    if a == 0 or b == 0:
        return max(a, b)
    return abs(a * b) // gcd(a, b)


def max_circular_cosine(a, b):
    L = len(a)
    corr = np.real(ifft(fft(a) * np.conj(fft(b))))  # cross-correlation for all shifts
    norm = (np.linalg.norm(a) * np.linalg.norm(b)) + 1e-12
    cos_vals = corr / norm
    return float(np.clip(cos_vals.max(), 0.0, 1.0))

def schedule_similarity(fuzzy_vec1,fuzzy_vec2,L_cap=100):
    a = np.asarray(fuzzy_vec1, dtype=float)
    b = np.asarray(fuzzy_vec2, dtype=float)
    lenA = a.shape[0]
    lenB = b.shape[0]

    if lenA == 0 or lenB == 0:
        return 0.0

    # compute target length (LCM) but cap it
    L_true = lcm(lenA, lenB)
    L = min(L_true if L_true > 0 else max(lenA, lenB), L_cap)

    if L % lenA == 0:
        a_up = np.tile(a, L // lenA)
    else:
        a_up = np.resize(a, L)

    if L % lenB == 0:
        b_up = np.tile(b, L // lenB)
    else:
        b_up = np.resize(b, L)

    # normalize to area=1 (density) so duration/frequency don't dominate
    sum_a = a_up.sum()
    sum_b = b_up.sum()
    if sum_a <= 0 or sum_b <= 0:
        return 0.0
    a_up = a_up / sum_a
    b_up = b_up / sum_b

    return max_circular_cosine(a_up, b_up)

def idf_weights_from_regimens(cycles, eps=1e-12):
    counts = {}
    for cl in cycles:
        po_drugs = [c+'_po' for c in cl['Binary_PO'].columns]
        iv_drugs = [c+ '_iv' for c in cl['Binary_IV'].columns]
        for dr in po_drugs + iv_drugs:
            if dr not in counts: counts[dr] = 0
            counts[dr] += 1
    probs = {c:d/float(max(1,len(cycles))) for c,d in counts.items()}
    weights = {c:-np.log(p + eps) for c,p in probs.items()}
    return weights

import itertools
def precompute_schedule_similarity(cycles):
    similarities = {}
    po_drugs = set([c for row in cycles for c in row['Binary_PO'].columns])
    iv_drugs = set([c for row in cycles for c in row['Binary_fuzzy'].columns])
    for drug in po_drugs:
        drug_name = drug + '_po'
        po_hashes = {tuple(row['Binary_PO'][c].values):row['Binary_PO'][c]
            for row in cycles for c in row['Binary_PO'].columns if c == drug}
        similarities[drug_name] = {}
        for base in po_hashes.keys():
            similarities[drug_name][(base,base)] = 1
        keys = po_hashes.keys()
        if len(keys)==1: continue
        combinations_iterator = itertools.combinations(keys, 2)
        for h1,h2 in combinations_iterator:
            sim = schedule_similarity(po_hashes[h1],po_hashes[h2])
            similarities[drug_name][(h1,h2)] = sim
            similarities[drug_name][(h2,h1)] = sim
    for drug in iv_drugs:
        drug_name = drug + '_iv'
        iv_hashes = {tuple(row['Binary_fuzzy'][c].values):row['Binary_fuzzy'][c]
            for row in cycles for c in row['Binary_fuzzy'].columns if c == drug}
        similarities[drug_name] = {}
        for base in iv_hashes.keys():
            similarities[drug_name][(base,base)] = 1
        keys = iv_hashes.keys()
        if len(keys)==1: continue
        combinations_iterator = itertools.combinations(keys, 2)
        for h1,h2 in combinations_iterator:
            sim = schedule_similarity(iv_hashes[h1],iv_hashes[h2])
            similarities[drug_name][(h1,h2)] = sim
            similarities[drug_name][(h2,h1)] = sim
    return similarities


# ------------------ full similarity ------------------
def protocol_similarity(p1,p2,weights = None,cycles = None,
                        admin_similarities = None):
    if weights is None and cycles is None:
        raise ValueError("Weights or Background set must be defined.")
    if weights is None:
        weights = idf_weights_from_regimens(cycles)

    drugs_a = ( [c+'_po' for c in p1['Binary_PO'].columns] +
              [c+ '_iv' for c in p1['Binary_IV'].columns] )
    drugs_b = ( [c+'_po' for c in p2['Binary_PO'].columns] +
              [c+ '_iv' for c in p2['Binary_IV'].columns] )
    common_drugs = set(drugs_a).intersection(set(drugs_b))
    all_drugs = set(drugs_a).union(set(drugs_b))
    if len(common_drugs) == 0: return 0.0
    admin_similarity = {}
    for d in common_drugs:
        if d not in weights: continue
        name,route = d.split('_')
        if route == 'po':
            vec1 = p1['Binary_PO'][name]
            vec2 = p2['Binary_PO'][name]
        elif route == 'iv':
            vec1 = p1['Binary_fuzzy'][name]
            vec2 = p2['Binary_fuzzy'][name]
        else:
            raise(ValueError('Name not parsed'))
        if admin_similarities is None:
            admin_similarity[d] = schedule_similarity(vec1,vec2)
        else:
            try:
                admin_similarity[d] = admin_similarities[d][(tuple(vec1.values),tuple(vec2.values))]
            except KeyError:
                print(admin_similarities[d])
                print(vec1.values)
                print(vec2.values)
                pass
    numerator = sum([weights[d]*admin_similarity[d] for d in common_drugs])
    denom = sum([weights[d] for d in all_drugs])
    if denom == 0: return 0
    return float(numerator/denom)
