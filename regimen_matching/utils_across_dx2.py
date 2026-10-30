import numpy as np
import pandas as pd
from .utils import (
    reindex_cycle_col,
    find_max_idx,
    calc_sum_score_with_cycle_len,
    calc_mean_score_with_counts
)


def validate_dx_idx_consistency(seg_array, Dx_group_names, patient_id="Unknown"):
    """
    Validate that Dx_idx values in column 6 are within valid range.

    Args:
        seg_array: Segment array with Dx_idx in column 6
        Dx_group_names: List of disease group names
        patient_id: Patient identifier for error reporting

    Returns:
        bool: True if validation passes, False otherwise
    """
    if len(seg_array) == 0:
        return True

    max_dx_idx = len(Dx_group_names) - 1
    invalid_indices = []

    for i in range(len(seg_array)):
        dx_idx = int(seg_array[i, 6])
        if dx_idx < 0 or dx_idx > max_dx_idx:
            invalid_indices.append((i, dx_idx))

    if invalid_indices:
        print(f"WARNING: Patient {patient_id} has invalid Dx_idx values:")
        for seg_idx, dx_idx in invalid_indices:
            print(f"  Segment {seg_idx}: Dx_idx={dx_idx} (valid range: 0-{max_dx_idx})")
        return False

    return True


def greedy_segment_selection_list_across_dx(RG, df_time, seg_array_in, cycle_info_st,
                                            cycle_num_cutoff, func3, func4,cycle_score_value = 'Cycle_score'):
    """
    Greedy segment selection for across-diagnosis fits.
    This version uses 4-parameter func4 (includes counts).
    df_time should only include the drug subset being tested

    """
    cur_segs = seg_array_in.copy()

    # Add a column to see if all drugs in regimen were at least given once during the segment
    all_drugs_given = np.zeros((len(cur_segs), 1))
    given_drugs = set(df_time.columns)
    for i in range(len(cur_segs)):
        drugs_cur_list = RG.loc[cur_segs[i, 0], 'Drug_list']
        drugs_cur = set(drugs_cur_list)
        if len(drugs_cur - given_drugs) == 0:
            test_all = (df_time.loc[cur_segs[i, 1]:cur_segs[i, 2], drugs_cur_list] == 1).any().all()
            if test_all:
                all_drugs_given[i, 0] = 1

    cur_segs = np.concatenate((cur_segs, all_drugs_given), axis=1)
    drug_given_col = cur_segs.shape[1]-1

    def score_weights(x):
        subset = df_time.loc[int(x[1]):int(x[2])][list(given_drugs)]
        cols_nonzero = set(subset.columns[(subset != 0).any(axis=0)])
        if len(cols_nonzero) ==0 : return 0
        return len(cols_nonzero.intersection(RG.loc[x[0],'Drug_list']))/float(len(cols_nonzero))
    func3_adj = lambda reg, args: score_weights(reg) * func3(*args)
    func4_adj = lambda reg,args: score_weights(reg) * func4(*args)


    # Extract cycle info data - must use tolist() to preserve list-of-lists structure
    Score_cur = cycle_info_st['Score'].tolist()
    Count_cur = cycle_info_st['Count'].tolist()
    ideal_st_cur = cycle_info_st['ideal_st'].tolist()
    actual_st_cur = cycle_info_st['actual_st'].tolist()
    day_diff_cur = cycle_info_st['day_diff'].tolist()
    Holiday_cur = cycle_info_st['Holiday'].tolist()
    drug_presence_cur = cycle_info_st['drugs_present'].tolist()

    seg_width = cur_segs.shape[1]
    keep_seg = np.zeros((0, seg_width))
    keep_idx = list()
    fit_idx_list = list()
    fit_cutoff = 0.5
    s = 0
    # initialize for while loop
    segs_list = list(range(cur_segs.shape[0]))
    st_idx = list(range(cur_segs.shape[0]))
    remaining_idx = list(range(cur_segs.shape[0]))
    cycle_info_cur = cycle_info_st

    Score_keep = []
    Count_keep = []
    ideal_st_keep = []
    actual_st_keep = []
    day_diff_keep = []
    Holiday_keep = []
    drug_presence_keep = []
    Dx_idx_keep = []  # Track Dx_idx for kept segments

    while len(cur_segs) > 0:
        s += 1

        # Identify rows that are too small for score testing
        bad_rows = [i for i in range(cur_segs.shape[0]) if len(Score_cur[i]) < cycle_num_cutoff]
        bad_rows1 = [i for i in range(cur_segs.shape[0]) if np.mean(Score_cur[i]) < fit_cutoff]
        bad_rows = set(bad_rows).union(set(bad_rows1))

        # At least try to exclude segments that dont have ALL meds within the regimen
        bad_rows = list(bad_rows.union(set(np.where(cur_segs[:, drug_given_col] == 0)[0])))
        max_idx, max_val = find_max_idx(cur_segs, 4, bad_rows)

        #max_idx, max_val = find_max_idx(cur_segs, 4, bad_rows)


        if max_idx == None:
            max_val = max(cur_segs[:, 4])
            max_idx = np.where(cur_segs[:, 4] == max_val)[0]
            if len(max_idx) > 0:
                max_idx = max_idx[np.argmax(cur_segs[max_idx, 3])]

        # Break if no valid segment found
        if max_idx is None or (isinstance(max_idx, np.ndarray) and len(max_idx) == 0):
            break

        top_seg = cur_segs[max_idx, :].flatten()
        cur_mean = top_seg[4]
        better_means_idx = list(np.where(cur_segs[:, 4] > (cur_mean))[0])
        left = top_seg[1]
        right = top_seg[2]

        # grab all overlapping segments
        left_overlap = set(
            [i for i in range(len(cur_segs)) if (cur_segs[i, 1] < top_seg[1]) & (cur_segs[i, 2] > top_seg[1])])
        right_overlap = set(
            [i for i in range(len(cur_segs)) if (cur_segs[i, 1] < top_seg[2]) & (cur_segs[i, 2] > top_seg[2])])
        both_overlap = left_overlap.intersection(right_overlap)
        left_overlap = list(left_overlap - both_overlap)
        right_overlap = list(right_overlap - both_overlap)

        left_subs = list()
        right_subs = list()

        # Check left overlaps with 4-parameter func4
        for i in list(left_overlap):
            left_score_list = [Score_cur[i][j] for j in range(len(actual_st_cur[i])) if
                               actual_st_cur[i][j] < top_seg[1]]
            left_count_list = [Count_cur[i][j] for j in range(len(actual_st_cur[i])) if
                               actual_st_cur[i][j] < top_seg[1]]
            left_drug_presence = [drug_presence_cur[i][j] for j in range(len(actual_st_cur[i])) if
                                  actual_st_cur[i][j] < top_seg[1]]
            if len(left_score_list) > 0:
                #test_score = func4(left_score_list, RG.loc[cur_segs[i, 0], 'Cycle_len'], left_drug_presence)
                test_score = func4_adj(cur_segs[i,:],[left_score_list, RG.loc[cur_segs[i, 0], cycle_score_value], left_drug_presence,
                                                      left_count_list])

                if test_score > cur_mean:
                    left_subs.append(i)

        # Check right overlaps with 4-parameter func4
        for i in list(right_overlap):
            right_scores_list = [Score_cur[i][j] for j in range(len(actual_st_cur[i])) if
                                 actual_st_cur[i][j] > top_seg[2]]
            right_count_list = [Count_cur[i][j] for j in range(len(actual_st_cur[i])) if
                                actual_st_cur[i][j] > top_seg[2]]
            right_drug_presence = [drug_presence_cur[i][j] for j in range(len(actual_st_cur[i])) if
                                   actual_st_cur[i][j] > top_seg[2]]

            if len(right_scores_list) > 0:
                #test_score = func4(right_scores_list, RG.loc[cur_segs[i, 0], 'Cycle_len'], right_drug_presence,
                #                   right_count_list)
                test_score = func4_adj(cur_segs[i, :],
                                       [right_scores_list, RG.loc[cur_segs[i, 0], cycle_score_value], right_drug_presence,
                                   right_count_list])
                if test_score > cur_mean:
                    right_subs.append(i)

        internal_overlap = [i for i in range(len(cur_segs)) if
                            (cur_segs[i, 1] >= top_seg[1]) & (cur_segs[i, 2] <= top_seg[2])]
        external_overlap = [i for i in range(len(cur_segs)) if
                            (cur_segs[i, 1] < top_seg[1]) & (cur_segs[i, 2] > top_seg[2])]

        # potential edge substitutes
        sub_right_idx = list()
        sub_left_idx = list()
        right_seg = np.zeros((0, seg_width))
        left_seg = np.zeros((0, seg_width))
        left_subs = list(set(left_overlap).intersection(set(better_means_idx)))
        sub_left_idx = []
        sub_right_idx = []
        if len(left_subs) > 0:
            if np.max(cur_segs[left_subs, 5]) > (top_seg[5] - 2):
                left_segs = cur_segs[left_subs, :]
                sub_left_idx = np.argmax(left_segs[:, 4])
                sub_left_idx = [left_subs[sub_left_idx]]
        right_subs = list(set(right_overlap).intersection(set(better_means_idx)))
        if len(right_subs) > 0:
            if np.max(cur_segs[right_subs, 5]) > (top_seg[5] - 2):
                right_segs = cur_segs[right_subs, :]
                sub_right_idx = np.argmax(right_segs[:, 4])
                sub_right_idx = [right_subs[sub_right_idx]]

        # finally, need to check that, if we have found substitutes for either side, that original is not completely abrogated
        if (len(sub_right_idx) > 0) or (len(sub_left_idx) > 0):
            if (len(sub_left_idx) > 0):
                left = cur_segs[sub_left_idx, 2] + 1
            if (len(sub_right_idx) > 0):
                right = cur_segs[sub_right_idx, 1]
            kept_idx_from_top_seg = [i for i in range(len(actual_st_cur[max_idx])) if
                                     (actual_st_cur[max_idx][i] >= left)
                                     & (actual_st_cur[max_idx][i] < right)]
        else:
            kept_idx_from_top_seg = range(len(Score_cur[max_idx]))

        if len(kept_idx_from_top_seg) == 0:
            Score_cur, Count_cur, ideal_st_cur, actual_st_cur, day_diff_cur, drug_presence_cur = reindex_cycle_col(
                Score_cur,
                Count_cur, ideal_st_cur, actual_st_cur, day_diff_cur, drug_presence_cur, max_idx, kept_idx_from_top_seg)
            max_idx = []
        else:
            Score_cur, Count_cur, ideal_st_cur, actual_st_cur, day_diff_cur, drug_presence_cur = reindex_cycle_col(
                Score_cur,
                Count_cur, ideal_st_cur, actual_st_cur, day_diff_cur, drug_presence_cur, max_idx, kept_idx_from_top_seg)
            cur_segs[max_idx, 1] = left
            cur_segs[max_idx, 2] = right
            #cur_segs[max_idx, 3] = func3(Score_cur[max_idx], RG.loc[cur_segs[max_idx, 0], 'Cycle_len'],
            #                             drug_presence_cur[max_idx])
            cur_segs[max_idx, 3] = func3_adj(cur_segs[max_idx,:],[Score_cur[max_idx], RG.loc[cur_segs[max_idx, 0], cycle_score_value],
                                         drug_presence_cur[max_idx]])
            # Use 4-parameter func4 with Count_cur
            #cur_segs[max_idx, 4] = func4(Score_cur[max_idx], 1, drug_presence_cur[max_idx], Count_cur[max_idx])
            cur_segs[max_idx, 4] = func4_adj(cur_segs[max_idx,:],[Score_cur[max_idx], 1, drug_presence_cur[max_idx], Count_cur[max_idx]])
            cur_segs[max_idx, 5] = len(Count_cur[max_idx])

        if isinstance(max_idx, list):
            keep_all_idx_list = max_idx + sub_left_idx + sub_right_idx
        else:
            keep_all_idx_list = [max_idx] + sub_left_idx + sub_right_idx
        left_end = np.min(cur_segs[keep_all_idx_list, 1])
        right_end = np.max(cur_segs[keep_all_idx_list, 2])
        keep_seg = np.concatenate((keep_seg, cur_segs[keep_all_idx_list, :]), axis=0)

        Score_keep = Score_keep + [Score_cur[i] for i in keep_all_idx_list]
        Count_keep = Count_keep + [Count_cur[i] for i in keep_all_idx_list]
        ideal_st_keep = ideal_st_keep + [ideal_st_cur[i] for i in keep_all_idx_list]
        actual_st_keep = actual_st_keep + [actual_st_cur[i] for i in keep_all_idx_list]
        day_diff_keep = day_diff_keep + [day_diff_cur[i] for i in keep_all_idx_list]
        drug_presence_keep = drug_presence_keep + [drug_presence_cur[i] for i in keep_all_idx_list]
        Holiday_keep = Holiday_keep + [Holiday_cur[i] for i in keep_all_idx_list]
        Dx_idx_keep = Dx_idx_keep + [cur_segs[i, 6] for i in keep_all_idx_list]  # Preserve Dx_idx

        # now remove ALL overlapping segs from this fit
        if isinstance(max_idx, list):
            fit_segs = set.union(both_overlap, set(internal_overlap).union(
                set(external_overlap).union(set(right_overlap).union(set(left_overlap)))).union(set(max_idx)))
        else:
            fit_segs = set.union(both_overlap, set(internal_overlap).union(
                set(external_overlap).union(set(right_overlap).union(set(left_overlap)))).union(set([max_idx])))

        # now we have to take segs that were chopped and only keep sections that were not fit.
        bad_overhangs_to_add = list()
        keep_seg_indicies = list()

        for i in left_overlap:
            cur_segs[i, 2] = left_end
            idx = [j for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j] < left_end]
            if len(idx) > 0:
                Score_cur, Count_cur, ideal_st_cur, actual_st_cur, day_diff_cur, drug_presence_cur = reindex_cycle_col(
                    Score_cur,
                    Count_cur, ideal_st_cur, actual_st_cur,
                    day_diff_cur, drug_presence_cur, i, idx)
                #cur_segs[max_idx, 3] = func3(Score_cur[i], RG.loc[cur_segs[max_idx, 0], 'Cycle_len'],
                #                             drug_presence_cur[i])
                cur_segs[max_idx, 3] = func3_adj(cur_segs[max_idx,:],[Score_cur[i], RG.loc[cur_segs[max_idx, 0], cycle_score_value],
                                             drug_presence_cur[i]])
                # Use 4-parameter func4
                #cur_segs[max_idx, 4] = func4(Score_cur[i], 1, drug_presence_cur[i], Count_cur[i])
                cur_segs[max_idx, 4] = func4_adj(cur_segs[max_idx,:],[Score_cur[i], 1, drug_presence_cur[i], Count_cur[i]])
                cur_segs[max_idx, 5] = len(Count_cur[i])
                keep_seg_indicies.append(i)
            else:
                bad_overhangs_to_add.append(i)

        for i in right_overlap:
            cur_segs[i, 1] = right_end
            idx = [j for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j] >= right_end]
            if len(idx) > 0:
                Score_cur, Count_cur, ideal_st_cur, actual_st_cur, day_diff_cur, drug_presence_cur = reindex_cycle_col(
                    Score_cur,
                    Count_cur, ideal_st_cur, actual_st_cur, day_diff_cur, drug_presence_cur, i, idx)
                cur_segs[max_idx, 3] = func3_adj(cur_segs[max_idx,:],[Score_cur[i], RG.loc[cur_segs[max_idx, 0], cycle_score_value],
                                             drug_presence_cur[i]])
                #cur_segs[max_idx, 3] = func3(Score_cur[i], RG.loc[cur_segs[max_idx, 0], 'Cycle_len'],
                #                             drug_presence_cur[i])
                # Use 4-parameter func4
                #cur_segs[max_idx, 4] = func4(Score_cur[i], 1, drug_presence_cur[i], Count_cur[i])
                cur_segs[max_idx, 4] = func4_adj(cur_segs[max_idx,:],[Score_cur[i], 1, drug_presence_cur[i], Count_cur[i]])
                cur_segs[max_idx, 5] = len(Count_cur[i])
                keep_seg_indicies.append(i)
            else:
                bad_overhangs_to_add.append(i)

        add_segs = np.zeros((0, cur_segs.shape[1]))
        Score_add = []
        Count_add = []
        ideal_st_add = []
        actual_st_add = []
        day_diff_add = []
        Holiday_add = []
        drug_presence_add = []
        Dx_idx_add = []  # Track Dx_idx for added segments

        for i in external_overlap:
            left_seg = cur_segs[i, :].reshape(1, seg_width).copy()
            right_seg = cur_segs[i, :].reshape(1, seg_width).copy()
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
            left_seg[0, 2] = left_end
            right_seg[0, 1] = right_end
            idx_right = [j for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j] >= right_end]
            idx_left = [j for j in range(len(actual_st_cur[i])) if actual_st_cur[i][j] < left_end]
            if len(idx_left) > 0:
                Score_left, Count_left, ideal_st_left, actual_st_left, day_diff_left, drug_presence_left = reindex_cycle_col(
                    Score_left,
                    Count_left, ideal_st_left, actual_st_left, day_diff_left, drug_presence_left, -1, idx_left)
                #left_seg[0, 3] = func3(Score_left, RG.loc[cur_segs[i, 0], 'Cycle_len'], drug_presence_left)
                left_seg[0, 3] = func3_adj(cur_segs[i,:],[Score_left, RG.loc[cur_segs[i, 0], cycle_score_value], drug_presence_left])

                # Use 4-parameter func4
                #left_seg[0, 4] = func4(Score_left, 1, drug_presence_left, Count_left)
                left_seg[0, 4] = func4_adj(cur_segs[i,:],[Score_left, 1, drug_presence_left, Count_left])
                left_seg[0, 5] = len(Count_left)
                Score_add = Score_add + [Score_left]
                Count_add = Count_add + [Count_left]
                ideal_st_add = ideal_st_add + [ideal_st_left]
                actual_st_add = actual_st_add + [actual_st_left]
                day_diff_add = day_diff_add + [day_diff_left]
                Holiday_add = Holiday_add + [Holiday_cur[i]]
                drug_presence_add = drug_presence_add + [drug_presence_left]
                Dx_idx_add = Dx_idx_add + [cur_segs[i, 6]]  # Preserve Dx_idx from parent segment
                add_segs = np.concatenate((add_segs, left_seg))
            else:
                bad_overhangs_to_add.append(i)
            if len(idx_right) > 0:
                Score_right, Count_right, ideal_st_right, actual_st_right, day_diff_right, drug_presence_right = reindex_cycle_col(
                    Score_right,
                    Count_right, ideal_st_right, actual_st_right, day_diff_right, drug_presence_right, -1, idx_right)
                #right_seg[0, 3] = func3(Score_right, RG.loc[cur_segs[i, 0], 'Cycle_len'], drug_presence_right)
                right_seg[0, 3] = func3_adj(cur_segs[i,:],[Score_right, RG.loc[cur_segs[i, 0], cycle_score_value], drug_presence_right])
                # Use 4-parameter func4
                #right_seg[0, 4] = func4(Score_right, 1, drug_presence_right, Count_right)
                right_seg[0, 4] = func4_adj(cur_segs[i,:],[Score_right, 1, drug_presence_right, Count_right])
                right_seg[0, 5] = len(Score_right)
                Score_add = Score_add + [Score_right]
                Count_add = Count_add + [Count_right]
                ideal_st_add = ideal_st_add + [ideal_st_right]
                actual_st_add = actual_st_add + [actual_st_right]
                day_diff_add = day_diff_add + [day_diff_right]
                Holiday_add = Holiday_add + [Holiday_cur[i]]
                drug_presence_add = drug_presence_add + [drug_presence_right]
                Dx_idx_add = Dx_idx_add + [cur_segs[i, 6]]  # Preserve Dx_idx from parent segment
                add_segs = np.concatenate((add_segs, right_seg))
            else:
                bad_overhangs_to_add.append(i)

        bad_segs = [i for i in range(len(cur_segs)) if cur_segs[i, 1] >= cur_segs[i, 2]]

        # first select back out the non-overlapping segments that still have to be fit
        cur_segs_overlap = cur_segs[keep_seg_indicies, :]
        Score_overlap = [Score_cur[i] for i in keep_seg_indicies]
        Count_overlap = [Count_cur[i] for i in keep_seg_indicies]
        ideal_st_overlap = [ideal_st_cur[i] for i in keep_seg_indicies]
        actual_st_overlap = [actual_st_cur[i] for i in keep_seg_indicies]
        day_diff_overlap = [day_diff_cur[i] for i in keep_seg_indicies]
        Holiday_overlap = [Holiday_cur[i] for i in keep_seg_indicies]
        drug_presence_overlap = [drug_presence_cur[i] for i in keep_seg_indicies]
        Dx_idx_overlap = [cur_segs[i, 6] for i in keep_seg_indicies]  # Preserve Dx_idx
        fit_segs = list(fit_segs.union(bad_segs))
        unfit_idx = sorted(list(set(range(len(Score_cur))) - set(fit_segs)))

        cur_segs = np.delete(cur_segs, fit_segs, axis=0)
        Score_cur = [Score_cur[i] for i in unfit_idx]
        Count_cur = [Count_cur[i] for i in unfit_idx]
        ideal_st_cur = [ideal_st_cur[i] for i in unfit_idx]
        actual_st_cur = [actual_st_cur[i] for i in unfit_idx]
        day_diff_cur = [day_diff_cur[i] for i in unfit_idx]
        Holiday_cur = [Holiday_cur[i] for i in unfit_idx]
        drug_presence_cur = [drug_presence_cur[i] for i in unfit_idx]

        # now add in the segments that were overlapping
        cur_segs = np.concatenate((cur_segs, cur_segs_overlap, add_segs))

        # re identify the segments where all drugs are present
        if len(cur_segs) > 0:
            cur_segs[:, 7] = 0
            for i in range(len(cur_segs)):
                drugs_cur_list = RG.loc[cur_segs[i, 0], 'Drug_list']
                drugs_cur = set(drugs_cur_list)
                if len(drugs_cur - given_drugs) == 0:
                    test_all = (df_time.loc[cur_segs[i, 1]:cur_segs[i, 2], drugs_cur_list] == 1).any().all()
                    if test_all:
                        cur_segs[i, 7] = 1

        Score_cur = Score_cur + Score_overlap + Score_add
        Count_cur = Count_cur + Count_overlap + Count_add
        ideal_st_cur = ideal_st_cur + ideal_st_overlap + ideal_st_add
        actual_st_cur = actual_st_cur + actual_st_overlap + actual_st_add
        day_diff_cur = day_diff_cur + day_diff_overlap + day_diff_add
        drug_presence_cur = drug_presence_cur + drug_presence_overlap + drug_presence_add
        Holiday_cur = Holiday_cur + Holiday_overlap + Holiday_add

        # Reconstruct Dx_idx tracking for cur_segs after concatenation
        # Order: unfit_idx segments, then overlap segments, then added segments
        Dx_idx_cur = [cur_segs[i, 6] for i in range(len(cur_segs) - len(cur_segs_overlap) - len(add_segs))]
        Dx_idx_cur = Dx_idx_cur + Dx_idx_overlap + Dx_idx_add

        # Update column 6 in cur_segs with preserved Dx_idx values
        for i in range(len(cur_segs)):
            if i < len(Dx_idx_cur):
                cur_segs[i, 6] = Dx_idx_cur[i]

        col4_new = list()
        col3_new = list()
        for i in range(len(Holiday_cur)):
            if len(Holiday_cur[i]) > 0:
                # first see if we need to remove Holidays based on new endpoints
                keep_holiday = list()
                for j in range(len(Holiday_cur[i])):
                    if (Holiday_cur[i][j][1] <= cur_segs[i, 1]) | (Holiday_cur[i][j][0] >= cur_segs[i, 2]):
                        do_nothing = True
                    else:
                        keep_holiday.append(j)
                Holiday_cur[i] = [Holiday_cur[i][j] for j in keep_holiday]
                # Use 4-parameter func4
                #value = func4(Score_cur[i], 1, drug_presence_cur[i], Count_cur[i]) - len(
                #    Holiday_cur[i]) / cur_segs[i, 5]
                value = func4_adj(cur_segs[i,:],[Score_cur[i], 1, drug_presence_cur[i], Count_cur[i]]) - len(
                    Holiday_cur[i]) / cur_segs[i, 5]
                col4_new.append(np.maximum(0,value) )
                #col3_new.append(func3(Score_cur[i], RG.loc[cur_segs[i, 0], 'Cycle_len'], drug_presence_cur[i]))
                col3_new.append(func3_adj(cur_segs[i,:],[Score_cur[i], RG.loc[cur_segs[i, 0], cycle_score_value], drug_presence_cur[i]]))
            else:
                # Use 4-parameter func4
                #value = func4(Score_cur[i], 1, drug_presence_cur[i], Count_cur[i])
                value = func4_adj(cur_segs[i,:],[Score_cur[i], 1, drug_presence_cur[i], Count_cur[i]])
                col4_new.append(value)
                #col3_new.append(func3(Score_cur[i], RG.loc[cur_segs[i, 0], 'Cycle_len'], drug_presence_cur[i]))
                col3_new.append(func3_adj(cur_segs[i,:],[Score_cur[i], RG.loc[cur_segs[i, 0], cycle_score_value], drug_presence_cur[i]]))

        cur_segs[:, 3] = col3_new
        cur_segs[:, 4] = col4_new

        if len(cur_segs) != len(Score_cur):
            print('THIS IS BAD')
        if s > 1000:
            print('stuck in loop')
            break

    keep_cycle = pd.DataFrame({'Score': Score_keep, 'Count': Count_keep, 'ideal_st': ideal_st_keep,
                               'actual_st': actual_st_keep, 'day_diff': day_diff_keep, 'Holiday': Holiday_keep,
                               'drugs_present': drug_presence_keep})

    # Restore Dx_idx to keep_seg column 6 from tracked values
    if len(keep_seg) > 0 and len(Dx_idx_keep) == len(keep_seg):
        keep_seg[:, 6] = Dx_idx_keep

    return keep_seg, keep_cycle
