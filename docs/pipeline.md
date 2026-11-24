# How the pipeline works

For every patient in the cohort the pipeline runs these steps (see `Pipeline.run` in
[regimen_matching/pipeline.py](../regimen_matching/pipeline.py)).

## 1. Load (`DataModel`)

`DataModel` loads the HemOnc reference files and the patient CSVs, validates the required
columns, and cleans the patient data:

- Drug names are mapped with `str.capitalize()`; rows for drugs that are not in any regimen are removed.
- Supportive-care drugs (`BAD_DRUGS`) are removed from both the patient data and the regimen templates, so
  regimens can match without them. Regimens that lost a drug are marked `Removed_Drugs` and slightly
  disfavoured against otherwise identical complete ones.
- Intrathecal methotrexate and intrathecal-route rows are removed.
- Drug routes come from the regimens: a drug that any regimen gives IV (`iv_drug`) is read from the administration records, and a
  drug that any regimen gives orally (`po_drug`) is read from the orders. A drug given both ways is read from both and kept as
  separate IV and oral records, so an oral order never matches a regimen's IV entry and the reverse. The combined timeline has one
  column per drug, present on any day the drug was given by either route.
- The regimen-similarity matrix is loaded from `protocol.similarity.csv` in the reference data folder (or `~/.cache/regimen_matching/`), or
  computed and saved there if missing or if it does not match the reference data (a different number of cycle templates).
- When several protocols score exactly the same, the simplest wins: fewest distinct cycle templates, then fewest cycles, then lowest index.
- Regimens flagged as GnRH, hormone or supportive are grouped separately from disease regimens.

## 2. Timeline (`TimelineBuilder`)

Builds a table with one row per calendar day from the patient's first to last record and one
column per drug, 1 when the drug was recorded that day.

- Administrations become 1s on their dates.
- Oral orders are extended forward (`PO_EXTEND` = 60 days) and filled in between consecutive orders
  of the same drug when they are less than `PO_BREAK_LIMIT` (183 days) apart. The extension stops
  early if a different drug starts after the order.
- The doses and units are stored on the same grid.

Patients with no drug data after cleaning are skipped.

## 3. Diagnosis groups (`Pipeline._create_Dx_groupings`)

Only regimens whose drugs are all present in the patient's timeline are candidates. They are
sorted into groups:

1. Concurrent therapy groups: `ADT/OS`, `Hormonal` and `Supportive` regimens (hormone drugs
   are used for several cancers, so they are scored apart from disease regimens).
2. One group per patient diagnosis, using the regimens HemOnc lists for that condition and its more specific
   subtypes.
3. Groups for regimens shared by two diagnoses (`"A or B"`).
4. Two off-label groups: `Off Label_in_drugs` (regimens not tied to a diagnosis group, using drugs that
   belong to the diagnosis groups) and `Off Label all drugs` (using any drug).

## 4. Scoring (`RegimenScorer`)

Within each group the scorer slides each candidate regimen's expected schedule along the
timeline to find where cycles of that regimen start, scores how well each cycle fits (drugs present,
timing, IV vs. oral certainty), and joins repeating cycles into candidate segments. Missed drugs and
cycle delays reduce the score; gaps are penalised by `HOLIDAY_PENALTY` and `ZERO_CYCLE` / `ZERO_OFFSET` control when
extra cycles raise rather than lower the segment score.

## 5. Selection (`SegmentSelector`, `ProtocolSelector`)

`SegmentSelector` chooses among the candidate segments from all groups. Segments that share
drugs compete, with the best score winning; segments with no drugs in common may overlap, which
represents concurrent therapy. Consecutive segments of the same regimen split by a gap are merged and
the gap is recorded as a holiday.

`ProtocolSelector` then maps the chosen cycles to multi-cycle protocols from `Protocol_RG.pkl`
(for example induction followed by maintenance) by aligning the cycle sequence to each protocol
with gap, insertion and protocol-switch penalties. Cycles more than `PROTOCOL_LIMIT` days apart belong to
different protocols.

Finally, the observed doses are matched to the expected doses day by day for each cycle (statuses
`matched`, `extra`, `missing`).

## 6. Output (`OutputGenerator`)

Builds the table of unassigned drugs and writes the JSON (and, optionally, plots) described in
[outputs.md](outputs.md).

## Tunable constants

All in [regimen_matching/defaults.py](../regimen_matching/defaults.py) unless noted.

| Constant | Default | Meaning |
|---|---|---|
| `PO_EXTEND` | 60 | Days an oral order is assumed to continue. |
| `PO_BREAK_LIMIT` | 183 | Largest gap over which repeat orders of one drug are joined. |
| `PROTOCOL_LIMIT` | 183 | Gap that starts a new protocol. |
| `HOLIDAY_PENALTY` | 0.2 | Score penalty for treatment gaps. |
| `ZERO_CYCLE`, `ZERO_OFFSET` | 0.55, 1.1 | Score at which adding cycles stops lowering the segment score. |
| `BAD_DRUGS` | list | Supportive drugs ignored. |
| `DISEASE_RESTRICTED_DRUGS` | list | Drugs only matched for the diseases HemOnc lists them for. |
| `ORAL_ROUTES`, `IV_ROUTES` | lists | Route values that mean oral or infused. |
| `ProtocolSelector` arguments | see class | Penalties for gaps, insertions and protocol switches. |

## Interpreting results

- Treat the score as a relative measure of fit, not a probability.
- `"Off Label"` diagnoses mean the regimen is not listed for the patient's recorded diagnoses in
  HemOnc; the regimen may still be right.
- Oral data are less certain than infused data.
- Segments can overlap in time when they use different drugs.
- Delayed cycles are real timing variation and are reported, not corrected.
