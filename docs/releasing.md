# Versioning and releases

The project uses [Semantic Versioning](https://semver.org/): `MAJOR.MINOR.PATCH`.

The version is written in **one place**: `version` in [pyproject.toml](../pyproject.toml).
`regimen_matching.__version__` and `regimen-matching --version` read it from the installed package
(re-run `pip install -e .` after changing it).

## What each level means

| Bump | When | Examples |
|---|---|---|
| **MAJOR** | Anything that breaks existing users | A change to the JSON output format; renaming or adding a required input column; changing default file names; dropping a supported Python version |
| **MINOR** | New behaviour that does not break users, or a change that alters results | A new option or output field; new HemOnc reference data; a scoring or algorithm change that can change which regimens are assigned |
| **PATCH** | Fixes that do not change intended results | Bug fixes, performance work, documentation, tests |

Because the output is used for research, a change that alters which regimens a patient gets is
never a patch: record it as a minor (or major) release and say so in the changelog.

## Making a release

1. Make sure `main` is up to date and `pytest` passes.
2. Edit `CHANGELOG.md`: move the items under `[Unreleased]` into a new `## [X.Y.Z] - YYYY-MM-DD` section
   and update the comparison links at the bottom.
3. Set `version = "X.Y.Z"` in `pyproject.toml`.
4. Commit: `git commit -am "Release X.Y.Z"`.
5. Tag and push:

   ```bash
   git tag -a vX.Y.Z -m "Version X.Y.Z"
   git push origin main
   git push origin vX.Y.Z
   ```

6. On GitHub, create a Release from the tag and paste in the changelog section.

Tags are always `v` plus the version (`v1.0.0`) and are never moved or reused; fix a bad release
with a new patch version.
