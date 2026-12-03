"""Summarize a solved portfolio on the model grid.

The first axis of the selection and cost arrays follows the eight actions in
model_inputs.R. Recharge follows the last four actions and is measured in
acre-feet per year. The area grids in d give retired land (ret), agricultural
land (ag), and intermittently cultivated land (ica), in hectares.
"""
import numpy as np


def retirement_components(chosen: np.ndarray, d: dict) -> dict:
    """Partition permanent retirement; OFRS and CSLA both retain agriculture."""
    if chosen.shape[0] != 8 or (chosen.sum(axis=0) > 1).any():
        raise ValueError('Eight exclusive action masks are required')
    baseline = float(np.nansum(d['ret']))
    active = float(d['ag'][chosen[[0, 3, 6]].any(axis=0)].sum())
    retained = float(d['ret'][chosen[[2, 7]].any(axis=0)].sum())
    if not np.isfinite([baseline, active, retained]).all():
        raise ValueError('Missing agricultural area in retirement components')
    return dict(baseline_retirement_ha=baseline, active_retirement_ha=active,
                retained_agriculture_ha=retained,
                permanent_retirement_ha=baseline+active-retained)


def summarize(chosen: np.ndarray, costs: np.ndarray, recharge: np.ndarray, d: dict) -> dict:
    if chosen.shape != costs.shape or chosen.shape[0] != 8 or recharge.shape != chosen[4:].shape:
        raise ValueError('Action/grid shape mismatch')
    if (chosen.sum(axis=0) > 1).any() or (chosen & ~np.isfinite(costs)).any():
        raise ValueError('Multiple or ineligible selected actions')
    areas = np.stack([d['ret'], d['ica'], d['ag'], d['ret']])
    if not np.isfinite(areas[chosen[4:]]).all() or not np.isfinite(recharge[chosen[4:]]).all():
        raise ValueError('Missing selected area or recharge')
    retirement = retirement_components(chosen, d)['permanent_retirement_ha']
    return dict(candidate_cells=int(np.isfinite(costs[4:]).any(axis=0).sum()),
                MAR_actual_ha=float(areas[chosen[4:]].sum()),
                permanent_retirement_ha=float(retirement),
                recharge_AF_year=float(recharge[chosen[4:]].sum()),
                action_cost_USD_year=float(costs[chosen].sum()))


def changes(before: dict, after: dict) -> dict:
    result = {}
    for field in ['candidate_cells', 'MAR_actual_ha', 'permanent_retirement_ha',
                  'recharge_AF_year', 'action_cost_USD_year']:
        if field not in before or field not in after:
            continue
        result[field+'_change'] = after[field]-before[field]
        if field != 'action_cost_USD_year' and before[field] > 0:
            result[field+'_change_pct'] = (after[field]/before[field]-1)*100
    return result
