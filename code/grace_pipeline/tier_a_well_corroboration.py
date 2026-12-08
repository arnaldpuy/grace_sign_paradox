"""Does processing disagreement identify groundwater assessments that need
corroboration? Inputs of the comparison of GRACE with wells and with known truth.

This script only prepares the tables; the comparisons themselves are computed in
the R notebook (chunks wc-load, wc-rule, wc-truth and wc-indus).

Steps
  wells   join wells to the 276-aquifer polygons; per-well Theil-Sen trends of
          depth to water in each window; per-aquifer well evidence class
  grace   per-recipe OLS trends (stamped time, >= 60 valid months) of TWS,
          GWS-GLDAS and GWS-ERA5 in each window; per-aquifer diagnostics
  truth   control-Earth assessments: per-recipe full-record trends of the
          balanced planets, matched and mismatched groundwater corrections,
          planted truth signs

Inputs (not distributed): the well records and aquifer polygons of Jasechko et
al. (2024, doi:10.5281/zenodo.10003697) under datasets/jasechko_2024/
(groundwater_levels/, aquifers_shp/); the per-aquifer monthly series
monthly_<centre>.npz (tier_a_window_trends.py --emit-monthly) and the monthly
auxiliary series (gws_aux_aquifer.py); the per-recipe tables of the control
Earths under control_earth/datasets/output/tier_a_synth_<planet>/.

Usage
    cd grace_sign_paradox/code
    python -m grace_pipeline.tier_a_well_corroboration --step wells --out_dir <dir>
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

from . import config as cfg

REPO = cfg.REPO_ROOT
JAS = REPO / "datasets" / "jasechko_2024"
NPZ_DIR = REPO / "datasets" / "output" / "tier_a_windows"
AUX_DIR = REPO / "datasets" / "output" / "tier_a"
COHORT = JAS / "cohort_10K_n276.csv"
MASKS = JAS / "cell_masks_0p5deg_276.csv"
CONTROL = REPO / "control_earth"
WELLS_RAW = cfg.DATA_ROOT / "raw" / "wells"    # third-party well records, not distributed
CENTRES = ("csr", "jpl", "gfz")
WINDOWS = {"matched": (2003, 2022), "policy": (2003, 2016)}
MIN_VALUES, MIN_SPAN, MIN_WELLS, MIN_MONTHS = 10, 10, 10, 60
PLANETS = ("graded_balanced_v1", "graded_balanced_v2", "graded_balanced_v3",
           "graded_balanced_v3_noise2")


def system_of(study_area: str) -> str:
    m = re.search(r"\(([^()]*)\)\s*$", study_area)
    return m.group(1) if m else study_area


# WELLS ########################################################################

def join_wells(cohort: pd.DataFrame) -> pd.DataFrame:
    import geopandas as gpd
    wells = pd.read_csv(JAS / "groundwater_levels" / "AnnualDepthToGroundwater.csv",
                        usecols=["StnID", "Lat", "Lon"]).drop_duplicates("StnID")
    shp = gpd.read_file(JAS / "aquifers_shp" / "jasechko_et_al_2024_aquifers.shp")
    shp["combo_key"] = [a if (b is None or (isinstance(b, float) and np.isnan(b))
                              or str(b).strip() in ("", "-")) else f"{a} ({b})"
                        for a, b in zip(shp["Aquifer"], shp["Broader"])]
    key = {s.lower(): s for s in cohort.Study_area}
    shp = shp[shp.combo_key.str.lower().isin(key)].copy()
    shp["Study_area"] = shp.combo_key.str.lower().map(key)
    print(f"[wells] cohort polygons matched: {shp.Study_area.nunique()} of {len(cohort)}")
    g = gpd.GeoDataFrame(wells, geometry=gpd.points_from_xy(wells.Lon, wells.Lat), crs="EPSG:4326")
    j = gpd.sjoin(g, shp[["Study_area", "geometry"]].to_crs("EPSG:4326"), how="inner",
                  predicate="within")
    j = j.drop_duplicates(["StnID", "Study_area"])
    print(f"[wells] {len(j):,} well-aquifer pairs, {j.StnID.nunique():,} wells")
    return pd.DataFrame(j[["StnID", "Study_area"]])


def theil_sen(years: np.ndarray, y: np.ndarray) -> float:
    i, k = np.triu_indices(len(years), 1)
    return float(np.median((y[k] - y[i]) / (years[k] - years[i])))


def step_wells(out_dir: Path):
    cohort = pd.read_csv(COHORT)
    jw = join_wells(cohort)
    jw.to_csv(out_dir / "wells_in_cohort_276.csv", index=False)
    dtw = pd.read_csv(JAS / "groundwater_levels" / "AnnualDepthToGroundwater.csv",
                      usecols=["StnID", "IntegerYear", "DepthToWater_m"])
    dtw = dtw[dtw.StnID.isin(jw.StnID.unique())]
    dtw = dtw.groupby(["StnID", "IntegerYear"], as_index=False).DepthToWater_m.mean()
    per_well, per_aq = [], []
    for wid, (y0, y1) in WINDOWS.items():
        d = dtw[(dtw.IntegerYear >= y0) & (dtw.IntegerYear <= y1)].sort_values(["StnID", "IntegerYear"])
        rows = []
        for sid, g in d.groupby("StnID", sort=False):
            yrs = g.IntegerYear.to_numpy(float)
            if len(yrs) < MIN_VALUES or yrs[-1] - yrs[0] < MIN_SPAN:
                continue
            rows.append((sid, len(yrs), theil_sen(yrs, g.DepthToWater_m.to_numpy(float))))
        w = pd.DataFrame(rows, columns=["StnID", "n_years", "dtw_slope_m_yr"])
        w["storage_sign"] = -np.sign(w.dtw_slope_m_yr)
        w = jw.merge(w, on="StnID", how="inner")
        w["window"] = wid
        per_well.append(w)
        s = w[w.storage_sign != 0]
        a = s.groupby("Study_area").agg(n_wells=("StnID", "size"),
                                        p_loss=("storage_sign", lambda x: float((x < 0).mean())),
                                        median_dtw_slope=("dtw_slope_m_yr", "median")).reset_index()
        a["window"] = wid
        a["eligible"] = a.n_wells >= MIN_WELLS
        a["evidence"] = np.select([a.p_loss >= 2 / 3, a.p_loss <= 1 / 3],
                                  ["clear_loss", "clear_gain"], "uncertain")
        a["well_sign"] = np.select([a.evidence == "clear_loss", a.evidence == "clear_gain"], [-1, 1], 0)
        per_aq.append(a)
        print(f"[wells] {wid}: {len(w):,} qualifying wells; "
              f"{int(a.eligible.sum())} eligible aquifers", flush=True)
    pd.concat(per_well).to_csv(out_dir / "well_trends_per_well.csv.gz", index=False)
    out = pd.concat(per_aq)
    out["system"] = out.Study_area.map(system_of)
    out.to_csv(out_dir / "well_evidence.csv", index=False)


# GRACE ########################################################################

def ols_slopes(Y: np.ndarray, t: np.ndarray, sel: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Y (aquifers, recipes, months); slope over each series' valid months in sel."""
    Ys = Y[..., sel]
    ts = np.broadcast_to(t[sel], Ys.shape)
    v = np.isfinite(Ys)
    n = v.sum(-1)
    tm = np.where(v, ts, 0).sum(-1) / np.maximum(n, 1)
    ym = np.where(v, Ys, 0).sum(-1) / np.maximum(n, 1)
    dt = np.where(v, ts - tm[..., None], 0)
    dy = np.where(v, Ys - ym[..., None], 0)
    slope = (dt * dy).sum(-1) / np.where((dt ** 2).sum(-1) > 0, (dt ** 2).sum(-1), np.nan)
    return np.where(n >= MIN_MONTHS, slope, np.nan), n


def diagnostics(tr: np.ndarray) -> dict:
    ok = np.isfinite(tr)
    n = ok.sum(-1)
    med = np.nanmedian(np.where(ok, tr, np.nan), axis=-1)
    pos = np.where(ok, tr > 0, False).sum(-1) / np.maximum(n, 1)
    neg = np.where(ok, tr < 0, False).sum(-1) / np.maximum(n, 1)
    return dict(n_eligible=n, median_trend=med, frac_pos=pos, consensus=np.maximum(pos, neg))


def step_grace(out_dir: Path):
    z = {c: np.load(NPZ_DIR / f"monthly_{c}.npz", allow_pickle=True) for c in CENTRES}
    sa = [str(s) for s in z["csr"]["study_area"]]
    for c in CENTRES:
        assert np.array_equal(z[c]["dates_jd"], z["csr"]["dates_jd"])
        assert [str(s) for s in z[c]["study_area"]] == sa
    t = 1970.0 + np.asarray(z["csr"]["dates_jd"], float) / 365.25
    dates = pd.to_datetime(z["csr"]["dates_jd"], unit="D", origin="1970-01-01")
    Y = np.concatenate([z[c]["series"].astype(np.float64) for c in CENTRES], axis=1)  # (276, 1920, t)
    assert Y.shape[1] == 1920
    reps = {"TWS": Y}
    for name, f in (("GWS_GLDAS", "gws_aux_gldas_monthly.csv"),
                    ("GWS_ERA5", "gws_aux_era5land_monthly.csv")):
        a = pd.read_csv(AUX_DIR / f)
        wide = a.pivot(index="month", columns="Study_area", values="aux_cm")
        wide = wide.reindex([f"{d.year:04d}-{d.month:02d}" for d in dates])[sa].to_numpy(float).T
        assert np.isfinite(wide).all()
        reps[name] = Y - wide[:, None, :]
    rows = []
    for wid, (y0, y1) in WINDOWS.items():
        sel = (dates.year >= y0) & (dates.year <= y1)
        for r, Yr in reps.items():
            tr, n = ols_slopes(Yr, t, np.asarray(sel))
            d = diagnostics(tr)
            rows.append(pd.DataFrame(dict(Study_area=sa, window=wid, representation=r, **d)))
        print(f"[grace] {wid}: {int(sel.sum())} calendar months", flush=True)
    out = pd.concat(rows, ignore_index=True)
    out["system"] = out.Study_area.map(system_of)
    out.to_csv(out_dir / "grace_assessments.csv", index=False)


# TRUTH ########################################################################

def step_truth(out_dir: Path):
    era5 = pd.read_csv(CONTROL / "datasets" / "truth" / "truth_gw_aux_trends_crossed_era5_v1.csv")
    era5.columns = era5.columns.str.lower()
    era5 = era5[["aquifer_idx", "aux_era5_cm_yr"]]
    rows = []
    for planet in PLANETS:
        truth_planet = planet.replace("_noise2", "")   # the noise draw shares the truth of _v3
        tr = pd.read_csv(CONTROL / "datasets" / "truth" / f"truth_gw_aux_trends_{truth_planet}.csv")
        tr.columns = tr.columns.str.lower()
        tr = tr[["aquifer_idx", "study_area", "tau_true_cm_yr", "tau_gw_cm_yr", "aux_gldas_cm_yr"]]
        tr = tr.merge(era5, on="aquifer_idx", validate="1:1")
        assert len(tr) == 73
        files = sorted((CONTROL / "datasets" / "output" / f"tier_a_synth_{planet}").rglob(
            "jasechko_per_recipe_trends*.csv"))
        assert len(files) == 3, files
        rec = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        rec.columns = rec.columns.str.lower()
        rec = rec.merge(tr, on="aquifer_idx", validate="m:1")
        assert rec.groupby("aquifer_idx").size().eq(1920).all()
        rec["TWS"] = rec.trend_cm_yr
        rec["GWS_GLDAS"] = rec.trend_cm_yr - rec.aux_gldas_cm_yr
        rec["GWS_ERA5"] = rec.trend_cm_yr - rec.aux_era5_cm_yr
        for r in ("TWS", "GWS_GLDAS", "GWS_ERA5"):
            g = rec.groupby("aquifer_idx")[r]
            d = pd.DataFrame(dict(n_eligible=g.count(), median_trend=g.median(),
                                  frac_pos=g.apply(lambda x: float((x > 0).mean())),
                                  frac_neg=g.apply(lambda x: float((x < 0).mean())))).reset_index()
            d["consensus"] = d[["frac_pos", "frac_neg"]].max(axis=1)
            d = d.merge(tr[["aquifer_idx", "study_area", "tau_true_cm_yr", "tau_gw_cm_yr"]],
                        on="aquifer_idx")
            d["truth_sign"] = np.sign(d.tau_true_cm_yr if r == "TWS" else d.tau_gw_cm_yr)
            d["planet"], d["representation"] = planet, r
            rows.append(d)
        print(f"[truth] {planet} done", flush=True)
    out = pd.concat(rows, ignore_index=True).rename(columns={"study_area": "Study_area"})
    out["system"] = out.Study_area.map(system_of)
    out.to_csv(out_dir / "truth_assessments.csv", index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", choices=("wells", "grace", "truth"), required=True)
    ap.add_argument("--out_dir", type=Path, required=True)
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    {"wells": step_wells, "grace": step_grace, "truth": step_truth}[a.step](a.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
