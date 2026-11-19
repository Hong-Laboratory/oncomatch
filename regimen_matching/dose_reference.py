"""Choosing which variant's doses a matched protocol is compared with.

Several HemOnc variants can share the same cycle order and day grids but differ in dose.
Since matching is based on presence/absence this chooses the protocol with the closest doses
to what the patient received
"""

import re

import pandas as pd

BASIS_DOSE_FIT = 'observed doses'
BASIS_NO_DOSES = 'no comparable observed doses'
BASIS_DEFAULT = 'reference data without dose options'

_TIE = 1e-9


def normalize_unit(unit):
    """Unit text in a comparable form: lower case, no spaces or carets (mg/m^2 and mg/m2 are the same)."""
    return re.sub(r'[\s^]', '', str(unit)).lower()


def parse_dose(text):
    """(dose, unit) from "dose;unit" text, or None if it holds no usable number or is a mixed-unit average."""
    if not isinstance(text, str) or ';' not in text:
        return None
    number, unit = text.split(';', 1)
    if unit.endswith('-mixed'):
        return None
    try:
        return float(number), unit
    except ValueError:
        return None


def dose_fit(frame):
    """How far the observed doses in one cycle's table are from the reference doses.

    `frame` is the table clean_cycle_data returns. Only matched drug-days are compared, and only when the
    observed unit equals the reference unit, so doses per body size (mg/m^2, mg/kg) are not compared with
    absolute observed doses. Returns (sum of relative differences, number of drug-days compared).
    """
    if frame is None or len(frame) == 0 or not {'status', 'regimen_dose', 'Dose', 'Dose_Unit'} <= set(frame.columns):
        return 0.0, 0
    total, count = 0.0, 0
    for observed, unit, reference, status in zip(frame['Dose'], frame['Dose_Unit'], frame['regimen_dose'], frame['status']):
        if status != 'matched' or pd.isnull(observed):
            continue
        parsed = parse_dose(reference)
        if parsed is None or parsed[0] <= 0 or normalize_unit(unit) != normalize_unit(parsed[1]):
            continue
        total += abs(float(observed) - parsed[0]) / parsed[0]
        count += 1
    return total, count


def _signature_groups(options):
    """Options grouped by the dose frames they use: {dose_ids: [names]} in the order of first appearance."""
    groups = {}
    for option in options:
        groups.setdefault(tuple(option['dose_ids']), []).append(option['name'])
    return groups


def cycle_tables(data_model, timeline_builder, row, df_iv_dose, df_po_dose, drugs_by_diagnosis):
    """The per-cycle dose tables of one therapy line, and the dose reference they were built with.

    `row` is one row of the per-line table (lists per cycle: actual_st, actual_end, protocol_cycle,
    protocol_position, Dx; scalar assigned_protocol). Returns (tables, reference): `tables` has one table
    for every cycle that is aligned to a protocol cycle, exactly as before; `reference` is a dict saying
    which variant's doses were used and why.
    """
    regimens = data_model.RG_uniq
    cycles = [i for i in range(len(row.actual_st)) if not pd.isnull(row.protocol_cycle[i])]
    cache = {}

    def table(i, dose_id=None):
        key = (i, dose_id)
        if key not in cache:
            regimen = regimens.loc[row.protocol_cycle[i]]
            if dose_id is not None:  # the cycle's row with this variant's dose frames (only item access is used)
                regimen = regimen.to_dict()
                regimen['Dose_IV'], regimen['Dose_PO'] = data_model.dose_frames[dose_id]
            result = timeline_builder.clean_cycle_data(
                df_iv_dose, df_po_dose, start=int(row.actual_st[i]), end=int(row.actual_end[i]),
                regimen_data=regimen, drug_subset=drugs_by_diagnosis[int(row.Dx[i])])
            cache[key] = (result, dose_fit(result))
        return cache[key]

    options = None
    if data_model.dose_frames:
        options = data_model.Protocol_RG.loc[row.assigned_protocol].get('Dose_Options')
    if options is None or len(options) == 0:
        return [table(i)[0] for i in cycles], {'variant': None, 'basis': BASIS_DEFAULT}

    groups = _signature_groups(options)

    def doses_at(signature, i):
        position = row.protocol_position[i]
        if pd.isnull(position) or int(position) >= len(signature):
            return ()
        return tuple(d for d in signature[int(position)] if d in data_model.dose_frames)

    def best_for(signature, i):
        """The dose frame that fits cycle i best among those the signature lists for its position."""
        scored = [(d, table(i, d)[1]) for d in doses_at(signature, i)]
        comparable = [(d, fit) for d, fit in scored if fit[1] > 0]
        if comparable:
            return min(comparable, key=lambda item: item[1][0] / item[1][1])
        return (scored[0] if scored else (None, (0.0, 0)))

    scores, chosen = {}, {}
    for signature in groups:
        chosen[signature] = {i: best_for(signature, i)[0] for i in cycles}
        total = sum(best_for(signature, i)[1][0] for i in cycles)
        count = sum(best_for(signature, i)[1][1] for i in cycles)
        scores[signature] = total / count if count else None

    def order(signature):  # most variants sharing the doses first, then the alphabetically first name
        return (-len(groups[signature]), min(groups[signature]))

    scored = [s for s in groups if scores[s] is not None]
    if scored:
        best = min(scores[s] for s in scored)
        winner = min((s for s in scored if scores[s] <= best + _TIE), key=order)
        basis = BASIS_DOSE_FIT
    else:
        winner, basis = min(groups, key=order), BASIS_NO_DOSES
    names = sorted(groups[winner])
    reference = {'variant': names[0], 'variants_with_same_doses': len(names) - 1, 'basis': basis,
                 'mean_relative_difference': scores[winner], 'candidates': len(groups)}
    return [table(i, chosen[winner][i])[0] for i in cycles], reference
