"""
This module contains the OutputGenerator class, which is responsible for
generating the final outputs of the analysis pipeline.
"""
import pandas as pd
import numpy as np
import json
from datetime import datetime
import os
import matplotlib.dates as mdates
#from google import genai

# Columns of a cycle's drug table that fix the order of its rows in the JSON, most important first.
DRUG_ROW_ORDER = ['ROA', 'Drug', 'Relative_Day', 'matched_day', 'date', 'status', 'Dose', 'Dose_Unit', 'regimen_dose']


def stable_rows(frame):
    """The rows of a cycle's drug table in a fixed order, so the JSON is the same from run to run.

    The order the rows are built in depends on the order Python iterates sets in, which changes between runs.
    """
    keys = [c for c in DRUG_ROW_ORDER if c in frame.columns]
    if not keys or len(frame) < 2:
        return frame
    try:
        ordered = frame.sort_values(keys, kind='mergesort', na_position='last')
    except TypeError:  # a column mixes numbers and text
        ordered = frame.loc[frame[keys].astype(str).sort_values(keys, kind='mergesort').index]
    return ordered.reset_index(drop=True)


class OutputGenerator:
    """
    Generates outputs from the processed pipeline results.

    This class will take the final data structure from the Pipeline and
    create visualizations and structured data files (e.g., JSON, CSV).
    """
    def __init__(self, config=None):
        """
        Initializes the OutputGenerator.

        Args:
            config (dict, optional): A configuration dictionary. Defaults to None.
        """
        self.config = config or {}
        self.output_dir = self.config.get('output_dir', 'outputs')
        
        # Create output directory if it doesn't exist
        if not os.path.exists(self.output_dir):
            os.makedirs(self.output_dir)

    def generate(self, results):
        """
        Generates all outputs.

        This method will contain the logic for creating plots and saving
        data files.

        Args:
            results (dict): The final results from the Pipeline.
        """
        print("Generating outputs...")
        #pt_df = pd.DataFrame(list(results.values()))

        for pt_id,pt_dict in results.items():
            df_missed_list = self._create_missed_drug_df(pt_dict)
            pt_dict['df_missed'] = df_missed_list
        
        return results

    
    def plot_timeline_from_json(self, json_filepath, save_path=None):
        """
        Creates a matplotlib timeline visualization from a JSON file with enhanced features:
        - Cancer diagnosis labels for each regimen
        - Goodness-of-fit scores displayed
        - AI-generated description at bottom
        
        Args:
            json_filepath (str): Path to the patient JSON file
            save_path (str, optional): Path to save the PNG file. If None, uses default naming.
            
        Returns:
            str: Path to the saved PNG file
        """
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches
        from matplotlib.dates import DateFormatter, DayLocator, MonthLocator
        
        # Load JSON data
        with open(json_filepath, 'r') as f:
            data = json.load(f)
        
        patient_id = data['patient_id']
        segments = data['treatment_segments']
        timeline = data['timeline']
        
        if not segments:
            print(f"No treatment segments found for patient {patient_id}")
            return None
        
        # Static score explanation text
        score_explanation = (
            "Goodness-of-Fit Score: Measures how well the patient's actual drug administration matched the expected protocol. "
            "1.0 = perfect match, 0.8-0.9 = excellent adherence, 0.6-0.7 = good, 0.4-0.5 = fair, <0.4 = poor match."
        )
        
        # Parse dates
        start_date = pd.to_datetime(timeline['start_date'])
        end_date = pd.to_datetime(timeline['end_date'])
        total_days = timeline['total_days']
        
        # Create figure and axis with better scaling
        num_segments = len(segments)
        
        # Calculate optimal figure dimensions based on Context7 best practices
        # For many segments: use wider figure with better aspect ratio
        # Width: Scale with timeline duration for better readability
        # Height: 1.2 inches per segment for comfortable spacing
        if num_segments > 10:
            # For complex timelines: wider figure, more height per segment
            fig_width = 20
            fig_height = max(12, min(24, num_segments * 1.2))
        elif num_segments > 5:
            # Medium complexity
            fig_width = 18
            fig_height = max(10, num_segments * 1.0)
        else:
            # Simple timelines
            fig_width = 16
            fig_height = max(8, num_segments * 0.8)
        
        # Use constrained_layout for better automatic spacing
        fig, ax = plt.subplots(figsize=(fig_width, fig_height), layout='constrained')
        
        # Sort segments by start_day (earliest first) for chronological display
        sorted_segments = sorted(enumerate(segments), key=lambda x: x[1]['start_day'])
        
        # Color palette for different regimens
        colors = plt.cm.Set3(np.linspace(0, 1, num_segments))
        
        # Plot each segment
        y_labels = []
        y_positions = []
        
        for display_idx, (orig_idx, segment) in enumerate(sorted_segments):
            y_pos = display_idx  # Bottom to top: earliest (0) at bottom, latest at top
            y_positions.append(y_pos)
            
            # Calculate average goodness-of-fit score for this segment
            cycles = segment.get('cycles', [])
            avg_score = np.mean([c['score'] for c in cycles]) if cycles else 0.0
            
            # Create label with regimen name, diagnosis, and score
            diagnosis = segment.get('diagnosis', 'Unknown')
            label = f"{segment['regimen_name']}\n[{diagnosis}]\nScore: {avg_score:.2f}"
            y_labels.append(label)
            
            # Plot cycles as bars
            cycles = segment.get('cycles', [])
            if cycles:
                for cycle in cycles:
                    cycle_start_day = cycle['actual_start_day']
                    
                    # Calculate cycle duration (estimate as distance to next cycle or end of segment)
                    cycle_idx = cycle['cycle_number'] - 1
                    if cycle_idx < len(cycles) - 1:
                        next_cycle_start = cycles[cycle_idx + 1]['actual_start_day']
                        cycle_duration = next_cycle_start - cycle_start_day
                    else:
                        # Last cycle: use remaining days in segment
                        cycle_duration = segment['end_day'] - cycle_start_day + 1
                    
                    # Convert day numbers to dates
                    cycle_start_date = start_date + pd.Timedelta(days=cycle_start_day)
                    
                    # Plot cycle as a bar
                    ax.broken_barh(
                        [(cycle_start_date, pd.Timedelta(days=cycle_duration))],
                        (y_pos - 0.4, 0.8),
                        facecolors=colors[display_idx],
                        edgecolors='black',
                        linewidth=1.5,
                        alpha=0.8
                    )
                    
                    # Add cycle number annotation
                    cycle_mid_date = cycle_start_date + pd.Timedelta(days=cycle_duration / 2)
                    ax.text(
                        cycle_mid_date, y_pos,
                        str(cycle['cycle_number']),
                        ha='center', va='center',
                        fontsize=9, fontweight='bold',
                        color='black'
                    )
                    
                    # Add marker for cycle timing
                    day_diff = cycle['day_difference']
                    if day_diff == 0:
                        marker_color = 'green'
                        marker = 'o'
                    elif day_diff > 0:
                        marker_color = 'red'
                        marker = 'v'
                    else:
                        marker_color = 'blue'
                        marker = '^'
                    
                    ax.plot(
                        cycle_start_date, y_pos + 0.5,
                        marker=marker,
                        markersize=8,
                        color=marker_color,
                        markeredgecolor='black',
                        markeredgewidth=1
                    )
            
            # Highlight holidays
            holidays = segment.get('holidays', [])
            for holiday in holidays:
                holiday_start = holiday['start_day']
                holiday_duration = holiday['duration_days']
                
                # Convert day numbers to dates
                holiday_start_date = start_date + pd.Timedelta(days=holiday_start)
                
                # Add semi-transparent red overlay for holidays
                ax.broken_barh(
                    [(holiday_start_date, pd.Timedelta(days=holiday_duration))],
                    (y_pos - 0.4, 0.8),
                    facecolors='red',
                    alpha=0.3,
                    edgecolors='red',
                    linewidth=2,
                    linestyle='--'
                )
        
        # Configure axes
        ax.set_ylim(-0.5, num_segments - 0.5)
        ax.set_xlim(start_date, end_date)
        
        ax.set_yticks(y_positions)
        ax.set_yticklabels(y_labels, fontsize=10)
        
        # Format x-axis to show dates
        ax.xaxis.set_major_formatter(DateFormatter('%Y-%m-%d'))
        ax.xaxis.set_major_locator(MonthLocator())
        ax.xaxis.set_minor_locator(DayLocator(interval=7))  # Show week markers
        plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha='right')
        
        ax.set_xlabel('Date', fontsize=12, fontweight='bold')
        ax.set_ylabel('Treatment Regimen', fontsize=12, fontweight='bold')
        
        # Add title
        title = f'Treatment Timeline for Patient {patient_id}\n'
        title += f'{start_date.strftime("%Y-%m-%d")} to {end_date.strftime("%Y-%m-%d")} ({total_days} days)'
        ax.set_title(title, fontsize=14, fontweight='bold', pad=20)
        
        # Add grid
        ax.grid(True, axis='x', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        # Add annotation lines pointing from regimens to their diagnosis labels
        for display_idx, (orig_idx, segment) in enumerate(sorted_segments):
            y_pos = display_idx
            diagnosis = segment.get('diagnosis', 'Unknown')
            
            # Get segment start and end dates
            seg_start_date = start_date + pd.Timedelta(days=segment['start_day'])
            seg_end_date = start_date + pd.Timedelta(days=segment['end_day'])
            seg_mid_date = seg_start_date + (seg_end_date - seg_start_date) / 2
            
            # Add subtle annotation line from segment to diagnosis label
            ax.annotate(
                '',
                xy=(-0.02, y_pos), xycoords=('axes fraction', 'data'),
                xytext=(seg_mid_date, y_pos),
                arrowprops=dict(arrowstyle='-', color='gray', lw=0.5, alpha=0.3, linestyle='--')
            )
        
        # Create main legend positioned to the right of the chart
        legend_elements = [
            mpatches.Patch(facecolor='gray', edgecolor='black', label='Treatment Cycle', alpha=0.8),
            mpatches.Patch(facecolor='red', alpha=0.3, edgecolor='red', linestyle='--', label='Holiday (Gap)'),
            plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='green', 
                      markeredgecolor='black', markersize=8, label='On-time Cycle'),
            plt.Line2D([0], [0], marker='v', color='w', markerfacecolor='red',
                      markeredgecolor='black', markersize=8, label='Delayed Cycle'),
            plt.Line2D([0], [0], marker='^', color='w', markerfacecolor='blue',
                      markeredgecolor='black', markersize=8, label='Early Cycle')
        ]
        
        # Create main legend
        legend1 = ax.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(1.02, 1.0), 
                           fontsize=9, framealpha=0.9, borderaxespad=0, title='Legend')
        
        # Add the first legend back to the axes (matplotlib removes it when creating a second legend)
        ax.add_artist(legend1)
        
        # Create separate score interpretation legend
        score_legend_elements = [
            plt.Line2D([0], [0], color='none', label='1.0 = Perfect match', 
                      markerfacecolor='none', markersize=0),
            plt.Line2D([0], [0], color='none', label='0.8-0.9 = Excellent', 
                      markerfacecolor='none', markersize=0),
            plt.Line2D([0], [0], color='none', label='0.6-0.7 = Good', 
                      markerfacecolor='none', markersize=0),
            plt.Line2D([0], [0], color='none', label='0.4-0.5 = Fair', 
                      markerfacecolor='none', markersize=0),
            plt.Line2D([0], [0], color='none', label='<0.4 = Poor', 
                      markerfacecolor='none', markersize=0)
        ]
        
        # Create second legend for score interpretation
        ax.legend(handles=score_legend_elements, loc='lower left', bbox_to_anchor=(1.02, 0.0), 
                 fontsize=9, framealpha=0.9, borderaxespad=0, title='Score Interpretation')
        
        # Add score explanation at the bottom of the chart
        fig.text(0.5, 0.02, score_explanation, 
                ha='center', va='bottom', fontsize=9,
                wrap=True, bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.3))
        
        # Adjust layout to accommodate legend on the right and description at bottom
        plt.tight_layout(rect=[0, 0.05, 1, 1])  # Leave space at bottom for score explanation
        
        # Save figure
        if save_path is None:
            save_path = os.path.join(self.output_dir, f'timeline_{patient_id}.png')

        max_pixels = 2**15
        dpi = min(150, max_pixels/max(fig_width,fig_height))
        dpi = int(dpi)
        try:
            plt.savefig(save_path, dpi=dpi, bbox_inches='tight',pad_inches = 0.2)
        except ValueError:
            plt.savefig(save_path, dpi=dpi, pad_inches=0.2)
        plt.close()
        
        print(f"Timeline visualization saved to: {save_path}")
        return save_path

    def to_json(self, patient_result, save_path=None):
        """
        Exports patient treatment journey to JSON format.
        
        Args:
            patient_result (dict): Single patient result from pipeline
            save_path (str, optional): Path to save JSON file. If None, uses default naming.
            
        Returns:
            dict: The JSON-serializable dictionary
        """
        patient_id = f"{patient_result['Pt_ID']}"
        df_segs = patient_result['df_segs']
        df_time = patient_result['df_time']
        
        # Build JSON structure
        output = {
            'patient_id': patient_id,
            'diagnoses': patient_result.get('pt_Dxs', []),
            'unassigned_drugs': patient_result['df_missed'].to_dict(orient="records"),
            'timeline': {
                'start_date': df_time['date'].min().isoformat() if not df_time.empty else None,
                'end_date': df_time['date'].max().isoformat() if not df_time.empty else None,
                'total_days': len(df_time) if not df_time.empty else 0
            },
            'treatment_segments': []
        }
        
        # Add treatment segments
        if not df_segs.empty:
            for idx, row in df_segs.iterrows():
                if row['Seg_st'] not in df_time['date'].index or row['Seg_ed'] not in df_time['date'].index:
                    print(df_segs)
                    pass
                segment = {
                    'regimen_name': row['RG_name'],
                    'regimen_index': int(row['Seg_RG']),
                    'regimen_cycles': row['protocol_cycle_name'],
                    'regimen_cycles_index': row['protocol_cycle'],
                    'dose_reference': (row.get('Dose_Reference') or {}).get('variant'),
                    'diagnosis': row.get('Dx_for_rg', 'Unknown'),
                    'start_day': int(row['Seg_st']),
                    'end_day': int(row['Seg_ed']),
                    'start_date': df_time['date'].iloc[row['Seg_st']].isoformat() if not df_time.empty else None,
                    'end_date': df_time['date'].iloc[row['Seg_ed']].isoformat() if not df_time.empty else None,
                    'duration_days': int(row['Seg_ed'] - row['Seg_st'] + 1),
                    'cycles': [],
                    'holidays': []
                }
                
                # Add cycle information if available (using actual_st and ideal_st)
                if 'actual_st' in row and row['actual_st'] is not None and len(row['actual_st']) > 0:
                    actual_starts = row['actual_st'] if isinstance(row['actual_st'], list) else [row['actual_st']]
                    ideal_starts = row['ideal_st'] if isinstance(row['ideal_st'], list) else [row['ideal_st']]
                    scores = row['Score'] if isinstance(row['Score'], list) else [row['Score']]
                    counts = row['Count'] if isinstance(row['Count'], list) else [row['Count']]
                    day_diffs = row['day_diff'] if isinstance(row['day_diff'], list) else [row['day_diff']]
                    #cycle_names = row['Cycle_names'] if isinstance(row['Cycle_names'], list) else [row['Cycle_names']]
                    #cycle_keys = row['Cycle_index'] if isinstance(row['Cycle_index'], list) else [row['Cycle_index']]
                    cycle_names = row['protocol_cycle_name'] if isinstance(row['protocol_cycle_name'], list) else [row['protocol_cycle_name']]
                    cycle_keys = row['protocol_cycle'] if isinstance(row['protocol_cycle'], list) else [row['protocol_cycle']]
                    cycle_names = [x for x in cycle_names if not pd.isnull(x)]
                    cycle_keys = [x for x in cycle_keys if not pd.isnull(x)]
                    cycle_drug = row['Drug_doses'] if isinstance(row['Drug_doses'], list) else [row['Drug_doses']]

                    for cycle_num, (cycle_name,cycle_key,actual_st, ideal_st, score, count, day_diff,cycle_drug) in enumerate(zip(cycle_names,cycle_keys,actual_starts, ideal_starts, scores, counts, day_diffs,cycle_drug), 1):
                        cycle_data = {
                            'cycle_name': cycle_name,
                            'cycle_index': cycle_key,
                            'cycle_number': cycle_num,
                            'actual_start_day': int(actual_st),
                            'ideal_start_day': int(ideal_st),
                            'day_difference': int(day_diff),
                            'score': float(score),
                            'drug_count': int(count),
                            'drug_matrix': stable_rows(cycle_drug).replace({np.nan: None}).to_dict(orient="records")
                        }
                        
                        # Add dates if timeline is available
                        if not df_time.empty and actual_st < len(df_time):
                            cycle_data['actual_start_date'] = df_time['date'].iloc[actual_st].isoformat()
                        if not df_time.empty and ideal_st < len(df_time):
                            cycle_data['ideal_start_date'] = df_time['date'].iloc[ideal_st].isoformat()
                        
                        segment['cycles'].append(cycle_data)
                
                # Add holiday information if available
                if 'Holiday' in row and row['Holiday'] is not None and len(row['Holiday']) > 0:
                    holidays = row['Holiday'] if isinstance(row['Holiday'], list) else [row['Holiday']]
                    for holiday in holidays:
                        if isinstance(holiday, (list, tuple)) and len(holiday) >= 2:
                            holiday_data = {
                                'start_day': int(holiday[0]),
                                'end_day': int(holiday[1]),
                                'duration_days': int(holiday[1] - holiday[0] + 1)
                            }
                            
                            # Add dates if timeline is available
                            if not df_time.empty and holiday[0] < len(df_time):
                                holiday_data['start_date'] = df_time['date'].iloc[holiday[0]].isoformat()
                            if not df_time.empty and holiday[1] < len(df_time):
                                holiday_data['end_date'] = df_time['date'].iloc[holiday[1]].isoformat()
                            
                            segment['holidays'].append(holiday_data)
                
                output['treatment_segments'].append(segment)
        
        # Add metadata
        output['metadata'] = {
            'generated_at': datetime.now().isoformat(),
            'total_segments': len(df_segs) if not df_segs.empty else 0
        }
        
        # Save to file
        if save_path is None:
            save_path = os.path.join(self.output_dir, f'patient_{patient_id}.json')
        
        with open(save_path, 'w') as f:
            json.dump(output, f, indent=2)
        
        print(f"JSON output saved to: {save_path}")
        
        return output

    def export_all(self, results, format='both'):
        """
        Export all patient results to specified format(s).
        
        Args:
            results (dict): All patient results from pipeline
            format (str): Export format - 'json', 'png', or 'both'
            
        Returns:
            dict: Paths to generated files
        """
        exported_files = {'json': [], 'png': []}
        
        for patient_id, patient_result in results.items():
            if format in ['json', 'both']:
                json_path = os.path.join(self.output_dir, f'patient_{patient_id}.json')
                self.to_json(patient_result, json_path)
                exported_files['json'].append(json_path)
            
            if format in ['png', 'both']:
                # Generate PNG from JSON file
                json_path = os.path.join(self.output_dir, f'patient_{patient_id}.json')
                png_path = os.path.join(self.output_dir, f'timeline_{patient_id}.png')
                self.plot_timeline_from_json(json_path, png_path)
                exported_files['png'].append(png_path)
        
        print(f"\nExported {len(exported_files['json'])} JSON files and {len(exported_files['png'])} PNG timeline charts")
        return exported_files

    def _create_missed_drug_df_old(self, pt_df):
        ### this only finds drugs at gaps in regimens. Doesnt
        ## find drugs that overlap with regimen but aren't in the assigned regimen
        df_missed_list = list()

        df_segs_cur = pt_df['df_segs']#pt_df.loc[p,'df_segs']
        df_iv = pt_df['df_iv']#pt_df.loc[p,'df_iv']
        df_po =  pt_df['df_po']#pt_df.loc[p,'df_po']
        cur_days = list()
        missed_drugs = []
        missed_counts = []
        missed_route = []
        if not df_segs_cur.empty:
            for i in range(len(df_segs_cur)):
                cur_days = cur_days+list(range(df_segs_cur.loc[i,'Seg_st'],df_segs_cur.loc[i,'Seg_ed']+1))

        if not df_iv.empty:
            left_days = list(set(list(range(len(df_iv))))-set(cur_days))
            if len(df_iv.columns)>1:
                df_iv_left = df_iv.iloc[left_days,1:]
                m2 = (df_iv_left != 0).any()
                missed_drugs_iv = df_iv_left.columns[m2].tolist()
                missed_counts_iv = list(np.sum(np.array(df_iv_left.loc[:,missed_drugs_iv]),axis=0))
                missed_drugs=missed_drugs+missed_drugs_iv
                missed_counts=missed_counts+missed_counts_iv
                missed_route=missed_route+['IV']*len(missed_drugs_iv)

        if not df_po.empty:
            left_days = list(set(list(range(len(df_po))))-set(cur_days))
            if len(df_po.columns)>1:
                df_po_left = df_po.iloc[left_days,1:]
                m2 = (df_po_left != 0).any()
                missed_drugs_po = df_po_left.columns[m2].tolist()
                missed_counts_po = list(np.sum(np.array(df_po_left.loc[:,missed_drugs_po]),axis=0))
                missed_drugs=missed_drugs+missed_drugs_po
                missed_counts=missed_counts+missed_counts_po
                missed_route = missed_route + ['PO'] * len(missed_drugs_po)

        df_missed = pd.DataFrame({'Drug':missed_drugs,'Count':missed_counts,'Route':missed_route})
        #df_missed_list.append(df_missed)
        return df_missed

    def _create_missed_drug_df(self, pt_df):
        ### this only finds drugs at gaps in regimens. Doesnt
        ## find drugs that overlap with regimen but aren't in the assigned regimen
        df_missed_list = list()

        df_segs_cur = pt_df['df_segs']

        df_iv = pt_df['df_iv']
        df_po =  pt_df['df_po']
        cur_days = list()
        missed_drugs = set([])
        matched_drugs = set([])
        missed_counts = []
        missed_route = []
        if not df_segs_cur.empty:
            for i in range(len(df_segs_cur)):
                drug_data = df_segs_cur.loc[i,'Drug_doses']
                try:
                    missed_drugs.update([(row.Drug,row.date,row.ROA) for x in drug_data for indx,row in x.iterrows()
                                         if row.status == 'extra'])
                    matched_drugs.update([(row.Drug,row.date,row.ROA) for x in drug_data for indx,row in x.iterrows()
                                         if row.status == 'matched'])
                    missed_drugs = missed_drugs.difference([(row.Drug,row.date,row.ROA) for x in drug_data for indx,row in x.iterrows()
                                                            if row.status == 'matched'])
                except Exception as e:
                    x = 1

        names = ['IV','PO']
        for ii,df in enumerate([pt_df['df_iv_dose'],pt_df['df_po_dose']]):
            for drug in df:
                if drug == 'date': continue
                all_drugs = set([(drug,pd.to_datetime(x).strftime("%Y-%m-%d"),names[ii]) for x in df.loc[df[drug]!='0.0;']['date'].values])
                missed_drugs.update(all_drugs.difference(matched_drugs))


        df = pd.DataFrame(missed_drugs, columns=['Drug', 'Date', 'ROA'])

        result = (
            df.groupby(['Drug', 'ROA'])
            .size()
            .reset_index(name='Count')
        )
        return result
