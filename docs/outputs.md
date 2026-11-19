# Outputs

The command-line tool writes one file per patient into `--output_dir`:

- `patient_<person_id>.json` - always
- `timeline_<person_id>.png` - only with `--output_png`

Patients for whom no regimen was found, or who have no usable drug records, produce no file.

## JSON format

```json
{
  "patient_id": "SYN_FOLFOX",
  "diagnoses": ["Colorectal cancer"],
  "unassigned_drugs": [{"Drug": "Capecitabine", "ROA": "PO", "Count": 1}],
  "timeline": {"start_date": "2024-01-01T00:00:00", "end_date": "2024-05-10T00:00:00", "total_days": 131},
  "treatment_segments": [ ... ],
  "metadata": {"generated_at": "2026-10-29T20:26:54", "total_segments": 1}
}
```

| Field | Meaning |
|---|---|
| `patient_id` | The `person_id` from your input. |
| `diagnoses` | Diagnoses from the cohort file. |
| `unassigned_drugs` | Drug administrations / oral order days not explained by any returned regimen, counted per drug and route (`IV` or `PO`). |
| `timeline` | Span of the patient's drug data. Days are numbered from 0 at `start_date`. The timeline includes the oral-order extension after the last order, so `end_date` can be later than the last record. |
| `treatment_segments` | The identified regimens, in order. See below. |
| `metadata` | Time of generation and number of segments. |

Segments are chosen to be non-overlapping where regimens share drugs, but a patient can
have overlapping segments when the regimens use different drugs (concurrent therapy).

### Treatment segment

A segment is one protocol (a regimen given for one or more cycles) over a span of days.

| Field | Meaning |
|---|---|
| `regimen_name` | Name of the matched protocol. |
| `regimen_index` | Row of the protocol in `Protocol_RG.pkl`. |
| `regimen_cycles` | Name of each cycle template used, one per cycle. |
| `regimen_cycles_index` | Row in `RG_uniq.pkl` of each cycle template. |
| `dose_reference` | Name of the HemOnc variant whose doses the cycles were compared with (variant number, regimen and disease, as in `Protocol_RG.pkl` names), chosen as the variant of the matched protocol whose doses best fit the observed ones. `null` for reference data without dose options. Observed and reference doses are compared only when their units are equal. |
| `diagnosis` | The diagnosis the regimen was matched under. Either a diagnosis from the cohort (`"Colorectal cancer"`), a combination (`"A or B"`), a group (`"Hormonal"`, `"ADT/OS"`, `"Supportive"`) or off-label: `"Off Label_in_drugs"` (drugs used in the patient's other diagnosis groups) or `"Off Label all drugs"`. The regimen is not listed under a diagnosis of the patient in HemOnc when it is off-label. |
| `start_day`, `end_day` | First and last day of the segment (0-based, inclusive). |
| `start_date`, `end_date` | The same as ISO timestamps. |
| `duration_days` | `end_day - start_day + 1`. |
| `cycles` | One entry per cycle, below. |
| `holidays` | Planned gaps inside the segment: `start_day`, `end_day`, `duration_days`, `start_date`, `end_date`. |

### Cycle

| Field | Meaning |
|---|---|
| `cycle_name`, `cycle_index` | Name and `RG_uniq.pkl` row of the cycle template. |
| `cycle_number` | 1, 2, 3, ... within the segment. |
| `actual_start_day`, `actual_start_date` | Where the cycle was seen to start. |
| `ideal_start_day`, `ideal_start_date` | Where it would have started if every cycle ran on schedule. |
| `day_difference` | Actual minus ideal start, in days. Positive means the cycle was late. |
| `score` | Goodness of fit of this cycle to the template, up to 1.0 for a perfect match. |
| `drug_count` | Number of drug administrations counted for the cycle by the scorer. |
| `drug_matrix` | Per drug-day detail, below. Rows are sorted by route, drug, day and status, so the same input gives the same JSON. |

### Drug matrix entry

| Field | Meaning |
|---|---|
| `Drug`, `date`, `Relative_Day` | Drug, calendar date and day within the cycle (0 = cycle start). |
| `Dose`, `Dose_Unit` | Observed dose. |
| `ROA` | `IV` or `PO`. |
| `status` | `matched` (observed and expected), `extra` (observed but not expected), `missing` (expected but not observed). |
| `matched_day` | The expected day within the cycle that an observation was matched to (IV only). |
| `regimen_dose` | Expected dose as `"dose;unit"` (mean across the cycle for oral drugs). |
| `regimen_given` | Whether the regimen calls for the drug on this day. |

Oral drugs are listed for every day of the cycle that the oral-order extension covers; days
without an order of their own have `Dose` 0.

## Python results

`Pipeline.run()` returns a dictionary keyed by patient id. Each value has:

| Key | Content |
|---|---|
| `Pt_ID`, `pt_Dxs` | Patient id and diagnosis list. |
| `df_time` | Day-by-drug 0/1 timeline (`date` plus one column per drug). |
| `df_iv`, `df_po` | The IV and oral parts of the timeline. |
| `df_iv_dose`, `df_po_dose` | Doses on the same grid, as `"dose;unit"` text. |
| `df_segs` | One row per selected segment, with the same information as the JSON. |
| `df_missed` | Added by `OutputGenerator.generate()`: the unassigned-drug table. |
