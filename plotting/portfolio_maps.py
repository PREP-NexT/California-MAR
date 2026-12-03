"""Read R model outputs and calculate the quantities used in the paper figures."""
from pathlib import Path

import numpy as np
import rasterio

ACTIONS = ("ARRH", "RSLH", "CSLA", "ARCW", "WIBS", "OFRC", "WIBC", "OFRS")
DEFAULTS = ("s1270", "s1273")
DIMENSIONS = ("WAFR_source", "HQ_hab_targ_GS", "WFR_bas_targ",
              "level_cost_coef", "infiltration_rate_coef")
AF_TO_MILLION_M3 = 0.0012334818375475


class ModelGrid:
    """Read co-registered rasters from a study input directory and a solved run."""

    def __init__(self, inputs, run):
        layers = Path(inputs) / "inputs_preprocessed"
        baseline = Path(inputs) / "outputs"
        self.rasters = Path(run) / "raster"
        region_path = layers / "regions_rast_1080.tif"
        with rasterio.open(region_path) as src:
            self.shape, self.transform, self.crs = src.shape, src.transform, src.crs
        self.regions = self.read(region_path, 1)
        self.domain = np.isfinite(self.regions)
        land = baseline / "lod_HIGH IMPACT_j20190315_1080_dsf401.tif"
        self.ica, self.ag = self.read(land, [1, 4])
        self.ret = self.read(baseline / "BAU_ret_area_HIGH IMPACT_1080_j20190315_dsf401.tif", 1)
        base_ag = self.read(baseline / "lod_BASE_j20190315_1080_dsf401.tif", 4)
        share = self.read(layers / "gw_percent_by_reg_rast_1080.tif", 1)
        self.saved = share * self.read(baseline / "obj_brick_HIGH IMPACT_1080_j20190315_dsf401.tif", 2)
        base_water = self.read(baseline / "obj_brick_BASE_1080_j20190315_dsf401.tif", 2)
        with np.errstate(invalid="ignore", divide="ignore"):
            self.retired_pumping = base_water * share * self.ret / base_ag

    def read(self, path, bands=None):
        with rasterio.open(path) as src:
            if (src.shape, src.transform, src.crs) != (self.shape, self.transform, self.crs):
                raise ValueError(f"Raster grid does not match the model regions: {path}")
            return src.read(bands, masked=True).astype("float64").filled(np.nan)

    def selection(self, sid):
        chosen = self.read(self.rasters / f"soln_{sid}_GWR5.tif") > 0.5
        if len(chosen) != len(ACTIONS) or np.any(chosen.sum(axis=0) > 1):
            raise ValueError(f"Expected eight mutually exclusive actions in {sid}")
        locked = self.read(self.rasters / f"locked_in_{sid}.tif", 2) > 0
        visible = chosen.copy()
        visible[1] &= ~locked & (self.ret > 0)
        codes = np.where(self.domain & visible.any(axis=0), visible.argmax(axis=0) + 1, 0)
        return chosen, codes.astype("uint8")


def default_statistics(grid, sid, chosen, codes):
    """Split permanent retirement and groundwater gains by source (Figs. 2–4)."""
    recharge = grid.read(grid.rasters / f"mar_recharge_{sid}.tif")
    total = grid.read(grid.rasters / f"net_ret_rast_{sid}_GWR5.tif", 1)
    restored = np.where(chosen[0], grid.ag, 0) + np.where(codes == 2, grid.ret, 0)
    basins = np.where(chosen[4], grid.ret, 0) + np.where(chosen[6], grid.ag, 0)
    volume = np.where(chosen[4:], recharge, 0).sum(axis=0)
    mar = volume + np.where(chosen[6], grid.saved, 0)
    habitat = np.where(chosen[0], grid.saved, 0) + np.where(codes == 2, grid.retired_pumping, 0)
    net = (grid.retired_pumping + np.where(chosen[[0, 3, 6]].any(axis=0), grid.saved, 0)
           - np.where(chosen[2] | chosen[7], grid.retired_pumping, 0) + volume)
    fields = [basins / 100, restored / 100, (total - restored - basins) / 100,
              mar * AF_TO_MILLION_M3, habitat * AF_TO_MILLION_M3, (net - habitat - mar) * AF_TO_MILLION_M3]
    regional = np.array([[np.nansum(x[grid.regions == r]) for x in fields] for r in range(1, 11)])
    classes = np.select([chosen[2] | chosen[7], chosen[0] | (codes == 2) | chosen[4] | chosen[6],
                         grid.ret > 0], [3, 2, 1], default=0)
    return regional, classes


def modal_statistics(codes):
    # Zero denotes no selected action. It contributes to the denominator only.
    counts = np.stack([(codes == k).sum(axis=0) for k in range(1, 9)])
    first = counts.max(axis=0)
    second = np.sort(counts, axis=0)[-2]
    mode = np.where(first > 0, counts.argmax(axis=0) + 1, 0)
    margin = np.divide(first - second, first, out=np.full(first.shape, np.nan), where=second > 0)
    return mode, first / len(codes), margin, (first > 0) & (second == 0), counts / len(codes)


def matched_codes(codes, design, dimension):
    """Match low and high scenarios on the four other design dimensions."""
    keys = [d for d in DIMENSIONS if d != dimension]
    values = design[dimension]
    lo, hi = (("flood_min", "flood_max") if dimension == "WAFR_source" else (values.min(), values.max()))
    low = design.loc[values == lo, keys].reset_index(names="position")
    high = design.loc[values == hi, keys].reset_index(names="position")
    pairs = low.merge(high, on=keys, suffixes=("_low", "_high"), validate="one_to_one")
    expected = 81 if dimension == "WAFR_source" else 54
    if len(pairs) != expected:
        raise ValueError(f"Expected {expected} matched scenario pairs for {dimension}")
    return codes[pairs.position_low], codes[pairs.position_high]


def transition_statistics(before, after):
    counts = np.stack([((before == after) & (before > 0)).sum(axis=0),
                       ((before != after) & (before > 0) & (after > 0)).sum(axis=0),
                       ((before == 0) & (after > 0)).sum(axis=0),
                       ((before > 0) & (after == 0)).sum(axis=0)])
    top = counts.max(axis=0)
    return np.where(top > 0, counts.argmax(axis=0) + 1, 0), top / len(before)
