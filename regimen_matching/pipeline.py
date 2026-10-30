import pandas as pd
from .data_model import DataModel
from .timeline_builder import TimelineBuilder
from .regimen_scorer import RegimenScorer
from .segment_selector import SegmentSelector
from .protocol_selector import ProtocolSelector
from .defaults import INPUT, DATA_DIR

class Pipeline:
    """
    Manages the execution flow of the analysis pipeline.
    """
    def __init__(self, config=None, data_model=None):
        """
        Initializes the Pipeline.
        """
        self.config = config or {}
        self.db_dir = self.config.get('db_dir', DATA_DIR)
        self.pt_dir = self.config.get('pt_dir')
        self.results = {}
        if data_model:
            self.data_model = data_model
        else:
            self.data_model = DataModel(pt_data_path=self.pt_dir,db_data_path=self.db_dir)
        self.timeline_builder = TimelineBuilder(self.data_model)
        self.regimen_scorer = RegimenScorer(self.data_model)
        self.segment_selector = SegmentSelector(self.data_model)
        #### might want to fix which aspect of the data model is here
        self.protocol_selector = ProtocolSelector(self.data_model)

    def run(self, patient_ids):
        """
        Executes the analysis pipeline for a list of patient IDs.
        """
        print(f"Pipeline starting for patients: {patient_ids}")
        for patient_id in patient_ids:

            ### filter here
            print(f"--- Processing Patient: {patient_id} ---")
            
            # Check if patient has diagnosis data
            pt_dx_rows = self.data_model.pt_dxs[self.data_model.pt_dxs[INPUT.PATIENT_ID_COLUMN] == patient_id]
            if len(pt_dx_rows) == 0:
                print(f"  WARNING: Patient {patient_id} not found in diagnosis data - skipping")
                continue
            
            # Build the patient's timeline
            df_time, df_iv, df_po,df_iv_dose,df_po_dose = self.timeline_builder.build(patient_id)

            # Check if patient has any drug data
            if len(df_time) == 0 or df_time.shape[1]==1: ### if shape[1]==1, just date
                print(f"  WARNING: Patient {patient_id} has no drug administration data - skipping")
                continue
            
            # Get patient diagnoses
            pt_dxs_cur = pt_dx_rows[INPUT.DIAGNOSES_COLUMN].iloc[0]
            #dx_cur = list(set(pt_dxs_cur).intersection(set(self.data_model.Dx_RG['Disease'])))
            #### we should check why this isnt working after
            ### we make sure the scoring is ok


            # Create diagnosis groupings
            Dx_group_names, Dx_group_rg, Dx_group_drugs = self._create_Dx_groupings(
                self.data_model.get_rg_uniq(),
                self.data_model.get_dx_rg(),
                self.data_model.get_drug_df_ref(),
                pt_dxs_cur,
                self.data_model.all_drugs_list,
                set(df_time.columns[1:])
            )

            # Score regimens for each diagnosis group
            df_segs_list = []
            seg_array_list = []
            cycle_info_list = []
            for i in range(len(Dx_group_names)):
                df_out, seg_array, cycle_info = self.regimen_scorer.score_patient_regimens(
                    df_time, df_iv, df_po, Dx_group_rg[i], Dx_group_drugs[i]
                )
                if not df_out.empty:
                    df_out['Seg_RG_mapped'] = df_out['Seg_RG'].apply(lambda x: Dx_group_rg[i][x])
                    df_out['Seg_RG_name'] = df_out['Seg_RG_mapped'].apply(lambda x: self.data_model.RG_uniq.loc[x,'Common_name'])

                df_segs_list.append(df_out)
                seg_array_list.append(seg_array)
                cycle_info_list.append(cycle_info)
                ### question: are the segments guaranteed to be non-overlapping within a diagnosis
                ### believe they will be non-overlapping because of greedy_segment_selection
                if cycle_info.empty: continue

                total_cycles = sum(df_out.actual_st.apply(lambda x: len(x)))
                cycle_array = pd.DataFrame(0.0,index = ['Regimen_index','Day','Score'],
                                           columns = range(total_cycles))

                cycle_array.loc['Regimen_index'] = [xx for r in df_out.index
                                    for xx in [Dx_group_rg[i][df_out.loc[r,'Seg_RG']]]*len(df_out.loc[r,'actual_st'])]
                cycle_array.loc['Day'] = [xx for r in df_out.index for xx in df_out.loc[r,'actual_st']]
                cycle_array.loc['Score'] = [xx.astype(float) for r in df_out.index for xx in df_out.loc[r,'Score']]


            if all([x.empty for x in df_segs_list]):
                print(f"  WARNING: Patient {patient_id} has no regimens found")
                continue

            # Select the best segments (with validation)
            ### we are going to want to adjust the selection
            ### to account for protocols
            final_segs, cycles_keep, Dx_final = self.segment_selector.select_segments(
                df_segs_list,
                Dx_group_rg,
                df_time,
                Dx_group_names=Dx_group_names,
                patient_id=patient_id
            )

            ### adjust the format of how it is saved
            if cycles_keep.shape[0] > 0:
                Dx_for_each_seg = [Dx_group_names[i] for i in cycles_keep['Diagnosis']]
                pnames = [self.data_model.Protocol_RG.loc[i,'Common_Name'] for i in cycles_keep['assigned_protocol']]
                cycles_keep['RG_name'] = pnames
                cycles_keep['Cycle_names'] = cycles_keep['Cycle_index'].apply(lambda x:
                                [self.data_model.RG_uniq.loc[i,'Common_name'] for i in x])
                cycles_keep['Cycle_index'] = cycles_keep['Cycle_index'].apply(lambda x: [i for i in x])
                cycles_keep['Seg_RG'] = cycles_keep['assigned_protocol']
                cycles_keep['Seg_st'] = cycles_keep['Protocol_Start'].astype(int)
                cycles_keep['Seg_ed'] = cycles_keep['Protocol_End'].astype(int)
                cycles_keep['Dx_for_rg'] = Dx_for_each_seg
                cycles_keep['actual_end'] = cycles_keep.apply(lambda x: x.actual_st[1:] + [x.Protocol_End],
                axis = 1)

                drug_data = cycles_keep.apply(lambda row: [self.timeline_builder.clean_cycle_data(df_iv_dose,
                                                    df_po_dose,start = int(row.actual_st[_]),end = int(row.actual_end[_]),
                                                    regimen_data = self.data_model.RG_uniq.loc[row.protocol_cycle[_]],
                                                    drug_subset = Dx_group_drugs[int(row.Dx[_])])
                                                        for _ in range(len(row.actual_st)) if not pd.isnull(row.protocol_cycle[_])],
                                                            axis = 1)
                cycles_keep['Drug_doses'] = drug_data
                df_out = cycles_keep.reindex(columns=cycles_keep.columns.tolist())
            else:
                df_out = pd.DataFrame()

            self.results[patient_id] = {
                'df_time': df_time,
                'df_iv': df_iv,
                'df_po': df_po,
                'df_po_dose': df_po_dose,
                'df_iv_dose': df_iv_dose,
                'df_segs': df_out,
                'pt_Dxs': pt_dxs_cur,
                'Pt_ID': patient_id
            }
        
        return self.results

    def _create_Dx_groupings(self, RG_uniq, Dx_RG, drug_df_ref,
                             cur_dxs, all_drugs_list, pt_drugs):
        '''
        processes patient drugs/diagnoses and outputs
        possible regimens (if any drugs are present) for each diagnosis
        '''
        # Sort diagnoses for consistent ordering
        cur_dxs = sorted(cur_dxs)
        # Get sets of drugs for each regimen
        rg_drug_sets = [set(drugs) for drugs in RG_uniq['Drug_list'].tolist()]
        # Identify regimen indices where patient drugs match regimen drugs
        kept_rg_idx = set([idx for idx, drugs in enumerate(rg_drug_sets)
                           if drugs.issubset(pt_drugs)])

        # Initialize collections for diagnostic groupings
        Dx_group_names = []
        Dx_group_rg = []
        Dx_group_drugs = []
        rg_list = []

        Dx_group_names_horm = []
        Dx_group_rg_horm = []
        Dx_group_drugs_horm = []

        all_in_drugs = set()
        concurrent_regs = set()
        all_diseases = set(Dx_RG['Disease'].values)

        ## Process hormonal therapies
        concurrent_dx = {'Hormonal':self.data_model.hormone_regimens,
                         'ADT/OS': self.data_model.GnRH_regimens,
                         'Supportive': self.data_model.supportive_regimens}
        for key in ['ADT/OS','Hormonal','Supportive']:
            ### order is somewhat hierarchical: ADT/OS drugs not considered in hormonal
            frame = concurrent_dx.get(key)
            possible_regimens = list(kept_rg_idx.intersection(frame.index))
            if len(possible_regimens) > 0:
                cur_drugs = set([xx for yy in RG_uniq.loc[possible_regimens]['Drug_list'].tolist()
                                 for xx in yy if xx not in all_in_drugs])
                Dx_group_names.append(key)
                Dx_group_rg.append(possible_regimens)
                Dx_group_drugs.append(sorted(cur_drugs))
                rg_list.append(set(possible_regimens))
                all_in_drugs.update(cur_drugs)
                concurrent_regs.update(possible_regimens)
        separate_drugs = all_in_drugs.copy()

        # Process each diagnosis
        for dx in cur_dxs:
            if dx in all_diseases:
                rg_cur = set(Dx_RG.loc[Dx_RG['Disease'] == dx, 'RG_uniq_idx'].tolist()[0])
                rg_cur = rg_cur.difference(concurrent_regs)
            else:
                rg_cur = set([])

            #### case where cancer w/ specific mutations are given a different diagnosis
            ### want to collect regmins if not specific, otherwise keep the specified dx
            if dx in self.data_model.Dx_hierarchy:
                sub_diseases = self.data_model.Dx_hierarchy[dx]
            else:
                sub_diseases = [x for x in all_diseases if self.data_model.dx_hierarchy_lambda(x,dx)]
                self.data_model.Dx_hierarchy[dx] = sub_diseases

            if not any([ss in sub_diseases for ss in cur_dxs]):
                for sub_dx in sub_diseases:
                    rg_cur = rg_cur.union(Dx_RG.loc[Dx_RG['Disease'] == sub_dx, 'RG_uniq_idx'].tolist()[0])

            # Intersection with kept regimen indices
            rg_cur = list(set(rg_cur).intersection(kept_rg_idx))

            cur_drugs = set(drug_df_ref.loc[drug_df_ref['Disease'] == dx, 'Drug'].tolist())

            #### potential fix here, get from RG_uniq
            cur_drugs = set([xx for yy in RG_uniq.iloc[rg_cur]['Drug_list'].tolist()
                             for xx in yy])
            ### if no regimens, skip
            if len(rg_cur)==0:
                continue

            if len(cur_drugs.intersection(separate_drugs)):  ### hormonal therapy used for cancer
                Dx_group_names_horm.append(dx + '_hormonal')
                Dx_group_rg_horm.append(rg_cur)
                Dx_group_drugs_horm.append(sorted(cur_drugs.union(separate_drugs)))


            cur_drugs = cur_drugs.difference(separate_drugs) ## take out hormonal, addressing separately
            all_in_drugs.update(cur_drugs)

            # Store current diagnostics drugs and regimens
            Dx_group_names.append(dx)
            Dx_group_rg.append(rg_cur)
            Dx_group_drugs.append(sorted(cur_drugs))
            rg_list.append(set(rg_cur))

        # Determine overlaps between different diagnosis groups
        for i in range(len(rg_list)):
            for j in range(i + 1, len(rg_list)):
                intersection = rg_list[i].intersection(rg_list[j])
                if intersection:
                    combined_name = f"{Dx_group_names[i]} or {Dx_group_names[j]}"
                    Dx_group_names.append(combined_name)
                    Dx_group_rg.append(list(intersection))
                    combined_drugs = sorted(list(set(Dx_group_drugs[i]).union(set(Dx_group_drugs[j]))))
                    Dx_group_drugs.append(combined_drugs)

        # Add off-label groupings
        if len(rg_list)>0:
            off_label_rg = list(set(kept_rg_idx) - set.union(*rg_list))
        else:
            off_label_rg = list(kept_rg_idx) ### all regimens with the relavent drugs
        Dx_group_names.extend(['Off Label_in_drugs', 'Off Label all drugs'])
        Dx_group_rg.extend([off_label_rg, off_label_rg])
        Dx_group_drugs.extend([list(all_in_drugs), all_drugs_list.copy()])

        #Dx_group_names.extend(Dx_group_names_horm)
        #Dx_group_rg.extend(Dx_group_rg_horm)
        #Dx_group_drugs.extend(Dx_group_drugs_horm)

        return Dx_group_names, Dx_group_rg, Dx_group_drugs
