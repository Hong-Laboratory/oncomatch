Target folder for patient and regimen data


synthetic/ | A tiny fully synthetic cohort (`pt_cohort.csv`, `drug_admins.csv`, `drug_orders.csv`).
make_synthetic.py | Regenerates `synthetic/`.

Use your own cohort by creating a folder here (or anywhere else) with the three files described
in [docs/inputs.md](../docs/inputs.md) and passing it with `regimen-matching -i <folder>`.

The HemOnc reference data (regimens, protocols, doses) is not distributed as part of the package. 
Build it from a HemOnc download with `regimen-matching-data build` (see [docs/reference-data.md](../docs/reference-data.md)) and pass the folder with `--database_dir`.
