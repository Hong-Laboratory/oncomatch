from .pipeline import Pipeline
from .outputs import OutputGenerator
from .defaults import DATA_DIR
from . import __version__
import os,argparse,logging

def main(input,output = 'outputs',db_dir = DATA_DIR,
         output_format = 'json'):
    """
    Main function to run the cancer treatment journey reconstruction pipeline.
    
    This demonstrates the complete workflow:
    1. Load data and initialize pipeline
    2. Process patient treatment journeys
    3. Generate human-readable visualizations
    4. Export machine-readable JSON data
    """
    print("=" * 80)
    print("Cancer Treatment Journey Reconstruction Pipeline")
    print("=" * 80)
    
    # Initialize the main components of the pipeline
    pipeline = Pipeline(config = {'pt_dir':input,'db_dir':db_dir})
    output_generator = OutputGenerator(config={'output_dir': output})

    # Process all patients in the dataset
    patient_ids = pipeline.data_model.get_patient_ids()
    
    print(f"\nProcessing {len(patient_ids)} patient(s)...")
    print(f"Patient IDs: {patient_ids}")
    
    # Run the pipeline
    results = pipeline.run(patient_ids)

    # Generate basic outputs (DataFrame with missed drugs)
    print("\n" + "=" * 80)
    print("Generating Outputs")
    print("=" * 80)
    final_pt_df = output_generator.generate(results)

    # Print summary
    print("\n--- Pipeline Results Summary ---")
    for patient_id, result in results.items():
        print(f"\nPatient ID: {patient_id}")
        print(f"  Diagnoses: {result['pt_Dxs']}")
        print(f"  Timeline days: {len(result['df_time'])}")
        print(f"  Treatment segments: {len(result['df_segs'])}")
        
        if not result['df_segs'].empty:
            print(f"  Regimens identified:")
            for idx, row in result['df_segs'].iterrows():
                print(f"    - {row['RG_name']} (Days {row['Seg_st']}-{row['Seg_ed']})")

    # Generate visualizations and JSON exports
    print("\n" + "=" * 80)
    print("Exporting Visualizations and Data")
    print("=" * 80)


    exported_files = output_generator.export_all(results, format=output_format)


    print("\n--- Export Summary ---")
    print(f"JSON files created: {len(exported_files['json'])}")
    print(f"PNG Gantt charts created: {len(exported_files['png'])}")
    print(f"\nAll outputs saved to: {output_generator.output_dir}/")
    
    # Display sample JSON structure
    if exported_files['json']:
        import json
        sample_json_path = exported_files['json'][0]
        print(f"\n--- Sample JSON Structure ({os.path.basename(sample_json_path)}) ---")
        with open(sample_json_path, 'r') as f:
            sample_json = json.load(f)
        print(json.dumps(sample_json, indent=2)[:500] + "...")
    
    print("\n" + "=" * 80)
    print("Pipeline Complete!")
    print("=" * 80)


def parse_args():
    parser = argparse.ArgumentParser(
        prog="regimen-matching",
        description="Process input and output folders with defaults."
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    cwd = os.getcwd()

    parser.add_argument(
        "--input_dir",
        "-i",
        required=True,
        help="Folder with the patient files pt_cohort.csv, drug_admins.csv, drug_orders.csv"
    )

    parser.add_argument(
        "--output_dir",
        "-o",
        default=os.path.join(cwd, "outputs"),
        help="Output folder (default: ./outputs)"
    )

    parser.add_argument(
        "--database_dir",
        "-db",
        default=DATA_DIR,
        help="Folder with the HemOnc reference files (RG_uniq.pkl, ...) "
             "(default: the reference data shipped with the package)"
    )

    parser.add_argument(
        "--output_png",
        "-p",
        default=False,
        action="store_true",
        help="Flag to output png files of output"
    )

    args = parser.parse_args()

    # Ensure paths are absolute
    args.input_dir = os.path.abspath(args.input_dir)
    args.output_dir = os.path.abspath(args.output_dir)
    args.database_dir = os.path.abspath(args.database_dir)

    os.makedirs(args.output_dir, exist_ok=True)

    return args

def cli():
    logging.basicConfig(level=logging.WARNING, format='%(asctime)s - %(levelname)s - %(message)s')
    args = parse_args()
    if args.output_png:
        output_format = 'both'
    else:
        output_format = 'json'
    main(input = args.input_dir,output = args.output_dir,
         db_dir = args.database_dir,output_format=output_format)

