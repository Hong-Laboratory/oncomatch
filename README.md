# Regimen Matching

Reconstructs cancer treatment regimens from medication administration and order data.
Given a cohort with diagnoses plus drug administrations and drug orders, the pipeline
works out which [HemOnc](https://hemonc.org) regimens each patient received, when each
cycle was given, the gaps between cycles, and which drugs could not be explained.

Output is one JSON file per patient (and, optionally, a timeline plot).

## Quick start

Requires Python 3.10 or newer .

The package does not include the HemOnc reference data. Download the HemOnc tables from HemOnc.org (follow their terms
of use), then build the reference data once (this step needs Python 3.12 or newer):

```bash
git clone https://github.com/Hong-Laboratory/oncomatch.git
cd oncomatch
pip install -e ".[build]"
regimen-matching-data build --hemonc-tables /path/to/HemOnc/Tables --out reference_data
regimen-matching -i data/synthetic -o outputs --database_dir reference_data
```

This runs the pipeline on a tiny synthetic cohort and writes `outputs/patient_<id>.json`.

The first run on a new reference data folder takes a few minutes longer than later runs: it computes a
regimen-similarity matrix and caches it as `protocol.similarity.csv` in that folder (about 55 MB; if the folder is
read-only it goes to `~/.cache/regimen_matching/`).

To run it on your own data:

```bash
regimen-matching --input_dir /path/to/your/cohort --output_dir /path/to/results --database_dir reference_data
```

`python -m regimen_matching ...` accepts the same options.

| Option | Meaning | Default |
|---|---|---|
| `--input_dir`, `-i` | Folder containing `pt_cohort.csv`, `drug_admins.csv`, `drug_orders.csv` | required |
| `--output_dir`, `-o` | Where results are written (created if missing) | `./outputs` |
| `--database_dir`, `-db` | Folder with the reference data written by `regimen-matching-data build` | required |
| `--output_png`, `-p` | Also draw a timeline plot per patient (slow) | off |

## Your input data

You need three CSV files in one folder. Column names are configurable in
[regimen_matching/defaults.py](regimen_matching/defaults.py).

| File | Required columns |
|---|---|
| `pt_cohort.csv` | `person_id`, `Diagnoses` |
| `drug_admins.csv` | `person_id`, `Drug`, `MedicationName`, `AdministrationRoute`, `AdministrationDateKeyValue`, `minimumdose`, `doseunit` |
| `drug_orders.csv` | `person_id`, `Drug`, `MedicationName`, `AdministrationRoute`, `StartDateKeyValue`, `minimumdose`, `doseunit` |

`Drug` must already be mapped to HemOnc drug names. See [docs/inputs.md](docs/inputs.md)
for the full specification, how administrations and orders are treated, and how to adapt the
column names. [data/make_synthetic.py](data/make_synthetic.py) generates a working example.

## Outputs

See [docs/outputs.md](docs/outputs.md) for the JSON format. [docs/pipeline.md](docs/pipeline.md)
explains how the pipeline works and which constants tune it.

## Rebuilding the reference data

The regimen tables the pipeline matches against are built from a HemOnc release that you download yourself, with
(Python 3.12 or newer):

```bash
pip install "regimen-matching[build]"
regimen-matching-data build --hemonc-tables /path/to/HemOnc/Tables --out my_reference_data
regimen-matching --input_dir my_cohort --output_dir results --database_dir my_reference_data
```

Build again with a newer HemOnc release to pick up new regimens.

See [docs/reference-data.md](docs/reference-data.md) for what you need, what it writes and the choices it makes.

## Using it from Python

```python
from regimen_matching.pipeline import Pipeline
from regimen_matching.outputs import OutputGenerator

pipeline = Pipeline(config={'pt_dir': 'my_cohort'})
results = pipeline.run(pipeline.data_model.get_patient_ids())   # {patient_id: {...}}
OutputGenerator(config={'output_dir': 'outputs'}).export_all(results, format='json')
```

## Repository layout

```
regimen_matching/       the Python package
  cli.py                command-line entry point (regimen-matching)
  build/                rebuilds the reference data from HemOnc tables (regimen-matching-data)
  defaults.py           file names, column names, algorithm constants, drug lists
  data_model.py         loads reference + patient data
  timeline_builder.py   per-patient day-by-day drug timeline
  regimen_scorer.py     scores candidate regimens against the timeline
  segment_selector.py   chooses the final non-overlapping regimen segments
  protocol_selector.py  assigns multi-cycle protocols to the chosen cycles
  pipeline.py           ties the steps together
  outputs.py            JSON / plot output
  data/                 HemOnc reference files (regimens, protocols, drugs)
data/                   patient data: the synthetic example (other contents are git-ignored)
docs/                   input, output, pipeline and reference-data documentation
tests/                  smoke, input-validation and build tests
helper_scripts/         example OMOP extraction scripts (not part of the package)
```

## Tests

```bash
pip install -e ".[test]"
pytest
```

The tests run the whole pipeline on the synthetic cohort and need no patient data.

## Notes and limitations

- The reference `.pkl` files are pandas pickles. Use pandas 2.x (see `pyproject.toml`) or
  they may fail to load.
- Drug names must match HemOnc drug names after `str.capitalize()` (see docs/inputs.md).
- Oral data is less certain than infused data: an order is not proof of a taken dose, so
  oral orders are extended forward in time.
- Plot visualizations are in testing and may not render well for every patient.


## License

This project is released under the [Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International license](https://creativecommons.org/licenses/by-nc-sa/4.0/)
(CC BY-NC-SA 4.0), the same license as HemOnc.org content. The reference data you build from HemOnc tables is derived from
HemOnc.org content, so the same terms apply to it: give attribution, do not use it commercially, and share adaptations
under the same license. The full license text is in [LICENSE](LICENSE).
