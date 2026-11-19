# Patient data

Example and working patient data for the pipeline. **Only `synthetic/` is committed**; everything
else placed in this folder is ignored by git so real patient data cannot be committed by accident.

| Item | Content |
|---|---|
| `synthetic/` | A tiny fully synthetic cohort (`pt_cohort.csv`, `drug_admins.csv`, `drug_orders.csv`). |
| `make_synthetic.py` | Regenerates `synthetic/`. Run `python data/make_synthetic.py`. |

Use your own cohort by creating a folder here (or anywhere else) with the three files described
in [docs/inputs.md](../docs/inputs.md) and passing it with `regimen-matching -i <folder>`.

The HemOnc reference data (regimens, protocols, doses) is not part of the package. Build it from a HemOnc download with
`regimen-matching-data build` (see [docs/reference-data.md](../docs/reference-data.md)) and pass the folder with `--database_dir`.
