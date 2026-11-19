# Changelog

All notable changes to this project are recorded here. The format follows

## [Unreleased]

### Changed

- The package no longer ships the HemOnc reference data. Build it from a HemOnc download with `regimen-matching-data build` and pass
  the folder with `--database_dir`, which is now required; a missing or incomplete folder gives an error that says how to build it.
  The tests build a small reference data set from a hand-written snapshot.
- `drug2disease_hemonc.csv` is no longer used or shipped. A drug's route now comes from the regimens themselves (`iv_drug` and
  `po_drug` of `RG_uniq`), which adds the drugs that were missing from the file (newer ones), and the drugs of a diagnosis already
  came from its regimens. A drug that regimens give both ways is now read from both the administration records (IV) and the orders
  (oral); before, it was read as IV only and its oral orders were ignored.

### Added

- `regimen-matching-data build` rebuilds the reference data from a local copy of the HemOnc tables, writing a manifest
  with it. Install with `pip install "regimen-matching[build]"` (Python 3.12 or newer). See `docs/reference-data.md`.
- The build also writes `Dose_RG.pkl` (every distinct dose frame once) and gives `Protocol_RG` a `Dose_Options` column, so variants
  that share day grids keep their own doses. The pipeline uses them when present: each matched protocol is compared with the doses of the
  variant that fits the observed doses best, whose name is reported as `dose_reference` for every segment of the JSON output
  (`docs/design-dose-matrices.md`). Reference data without `Dose_RG.pkl` behaves as before.

## [1.0.0] - 2026-10-30

First packaged release.
