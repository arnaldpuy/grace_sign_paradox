"""India wells against GRACE: sign comparison for the Indian units of the cohort.

The class and flag rules are those of tier_a_well_corroboration.py; this script
only replaces the well records and the per-well trend.

Wells: Kuruva et al. (2025), Scientific Data 12, 1609,
doi:10.1038/s41597-025-05899-5; figshare doi:10.6084/m9.figshare.29293877.v3
(CC BY 4.0). Depth to groundwater in metres below ground level, read in
January, May, August and November. The records are not distributed here: place
the folder "Quality_controlled_groundwater_levels_over_India" of the figshare
deposit under $GRACE_DATA_ROOT/raw/wells/kuruva_2025/.

Steps
  wells    join the wells to the 276-aquifer polygons; qualifying rule and
           seasonal Theil-Sen trend of depth to water in each window; evidence
           class per unit under the primary rule and the six sensitivities
  grace    assessment of the union of the three Indo-Gangetic units, from the
           same monthly series and estimator as the unit assessments
  compare  well evidence against the GRACE verdict, with diagnostics and
           flags; the fixed-rule table with the Indian units added

Usage
    cd grace_sign_paradox/code
    python -m grace_pipeline.tier_a_well_india --step wells --out_dir <dir>/india
"""
from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd

from .tier_a_well_corroboration import (AUX_DIR, CENTRES, COHORT, JAS, MASKS, MIN_SPAN,
                                        MIN_VALUES, MIN_WELLS, NPZ_DIR, WELLS_RAW, WINDOWS,
                                        diagnostics, ols_slopes, system_of, theil_sen)

IN_DIR = (WELLS_RAW / "kuruva_2025"
          / "Quality_controlled_groundwater_levels_over_India" / "Output")
FILES = {
    "primary": ("4_India_GWLs_2000_2024_after_3sigma.csv",
                "c5226c1ca946f703de93d12bf4347cf62262c6bfcf59be809f87b327bc32ae54"),
    "final_product": ("CGWB_India_filtered_GWLs_ref_sy_2000_2022.csv",
                      "be8120e339cc97ca86f8b02b13a5afe3211e6c3bef50846e5d9c812ea44e14fc"),
}
SEASONS = ("Jan", "May", "Aug", "Nov")
CASE = ("Trans Gangetic Plain (Indo-Gangetic Plain)", "Upper Gangetic Plain (Indo-Gangetic Plain)",
        "Middle Gangetic Plain (Indo-Gangetic Plain)")
UNION = "Indo-Gangetic Plain union (3 units)"
BORDER = ("Rechna Doab (Indus Basin)", "Bari Doab (Indus Basin)",
          "Eastside Middle Indus Plain (Indus Basin)")
DEEP = ("Tube well", "Bore well", "Piezometer")
BOUND = {"TWS": 0.35, "GWS_GLDAS": 0.30, "GWS_ERA5": 0.39}
STRICT_YEARS, STRICT_READINGS, MIN_CELLS = 15, 40, 3


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def role_of(study_area: str) -> str:
    if study_area == UNION:
        return "union"
    if study_area in CASE:
        return "case"
    return "border" if study_area in BORDER else "other"


# WELLS ########################################################################

def load_wells(which: str) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray]:
    """Station table, readings (wells, slots), and the year and season of each slot."""
    name, digest = FILES[which]
    assert sha256(IN_DIR / name) == digest, \
        f"{name}: digest differs from the copy used in the paper"
    d = pd.read_csv(IN_DIR / name, low_memory=False)
    obs = [c for c in d.columns if re.match(r"^(Jan|May|Aug|Nov)-\d{2}$", c)]
    n_rows = len(d)
    d = d[d["Station Type"] == "Ground water"]
    n_gw = len(d)
    d = d.drop_duplicates(subset=["Latitude", "Longitude"] + obs).reset_index(drop=True)
    print(f"[wells] {which}: {n_rows:,} rows, {n_gw:,} groundwater stations, "
          f"{n_gw - len(d)} exact duplicates removed, {len(d):,} wells", flush=True)
    year = np.array([2000 + int(c.split("-")[1]) for c in obs])
    season = np.array([SEASONS.index(c.split("-")[0]) for c in obs])
    order = np.lexsort((season, year))                      # chronological slots
    V = d[obs].apply(pd.to_numeric, errors="coerce").to_numpy(float)[:, order]
    st = pd.DataFrame(dict(well=[f"{which}_{i:05d}" for i in range(len(d))],
                           Lat=d.Latitude.to_numpy(float), Lon=d.Longitude.to_numpy(float),
                           well_type=d["Type of Well"].astype(str).to_numpy(),
                           aquifer_type=d["Aquifer Type"].astype(str).to_numpy()))
    st["lat_idx"] = np.floor((st.Lat + 85) / 0.5).astype(int)
    st["lon_idx"] = np.floor((st.Lon + 180) / 0.5).astype(int)
    return st, V, year[order], season[order]


def join_polygons(st: pd.DataFrame) -> pd.DataFrame:
    """Well-aquifer pairs by point in polygon, as in tier_a_well_corroboration.join_wells."""
    import geopandas as gpd
    cohort = pd.read_csv(COHORT)
    shp = gpd.read_file(JAS / "aquifers_shp" / "jasechko_et_al_2024_aquifers.shp")
    shp["combo_key"] = [a if (b is None or (isinstance(b, float) and np.isnan(b))
                              or str(b).strip() in ("", "-")) else f"{a} ({b})"
                        for a, b in zip(shp["Aquifer"], shp["Broader"])]
    key = {s.lower(): s for s in cohort.Study_area}
    shp = shp[shp.combo_key.str.lower().isin(key)].copy()
    shp["Study_area"] = shp.combo_key.str.lower().map(key)
    assert shp.Study_area.nunique() == len(cohort)
    g = gpd.GeoDataFrame(st[["well"]].copy(), geometry=gpd.points_from_xy(st.Lon, st.Lat),
                         crs="EPSG:4326")
    j = gpd.sjoin(g, shp[["Study_area", "geometry"]].to_crs("EPSG:4326"), how="inner",
                  predicate="within")
    j = j.drop_duplicates(["well", "Study_area"])
    return pd.DataFrame(j[["well", "Study_area"]])


def repeated(v: np.ndarray) -> bool:
    """A value repeated in three consecutive readings; a missing reading restarts the count
    (criterion 5 of Kuruva et al., as coded in their notebook)."""
    count, prev = 1, None
    for a in v:
        if np.isnan(a):
            count, prev = 1, None
            continue
        if prev is not None and a == prev:
            count += 1
            if count > 2:
                return True
        else:
            count, prev = 1, a
    return False


def seasonal_sen(year: np.ndarray, season: np.ndarray, y: np.ndarray) -> float:
    """Seasonal Theil-Sen slope (Hirsch et al. 1982): median over all pairs of readings
    from the same season in different years of difference / years apart."""
    s = []
    for m in range(len(SEASONS)):
        k = season == m
        if k.sum() < 2:
            continue
        i, j = np.triu_indices(int(k.sum()), 1)
        s.append((y[k][j] - y[k][i]) / (year[k][j] - year[k][i]))
    return float(np.median(np.concatenate(s))) if s else np.nan


def long_enough(years: np.ndarray, n_min: int = MIN_VALUES) -> bool:
    """The record-length rule of tier_a_well_corroboration.step_wells on a sorted year vector."""
    return len(years) >= n_min and years[-1] - years[0] >= MIN_SPAN


def well_trends(V: np.ndarray, year: np.ndarray, season: np.ndarray, y0: int,
                y1: int) -> pd.DataFrame:
    """Per well, in one window: coverage, the repeated-value screen and the depth-to-water
    slopes (m/yr) of the primary rule and of the season and annual-value sensitivities."""
    w = (year >= y0) & (year <= y1)
    yr, se = year[w], season[w]
    rows = []
    for v in V[:, w]:
        ok = np.isfinite(v)
        r = dict(n_readings=int(ok.sum()), n_years=0, length_ok=False, repeated=False,
                 slope=np.nan, slope_may=np.nan, slope_november=np.nan, slope_annual=np.nan)
        if ok.sum() >= 2:
            years = np.unique(yr[ok])
            r["n_years"] = len(years)
            r["length_ok"] = long_enough(years)
            r["repeated"] = repeated(v)
            if not r["repeated"]:
                if long_enough(years):
                    r["slope"] = seasonal_sen(yr[ok], se[ok], v[ok])
                for name, m in (("may", 1), ("november", 3)):
                    k = ok & (se == m)
                    if long_enough(yr[k]):
                        r[f"slope_{name}"] = theil_sen(yr[k].astype(float), v[k])
                full = np.array([y for y in np.unique(yr) if ok[yr == y].sum() == len(SEASONS)])
                if long_enough(full):
                    ann = np.array([v[yr == y].mean() for y in full])
                    r["slope_annual"] = theil_sen(full.astype(float), ann)
        rows.append(r)
    return pd.DataFrame(rows)


def classify(p_loss: float) -> str:
    return "clear_loss" if p_loss >= 2 / 3 else "clear_gain" if p_loss <= 1 / 3 else "uncertain"


def evidence(w: pd.DataFrame, slope_col: str, rule: str) -> pd.DataFrame:
    """Evidence class per unit (the two-thirds rule) from the signed wells of one rule."""
    s = w[np.isfinite(w[slope_col]) & (w[slope_col] != 0)]
    rows = []
    for unit, g in s.groupby("Study_area"):
        loss = (g[slope_col] > 0).to_numpy()                # depth increasing = storage loss
        p = float(loss.mean())
        rows.append(dict(Study_area=unit, rule=rule, n_wells=len(g),
                         n_cells=g[["lat_idx", "lon_idx"]].drop_duplicates().shape[0],
                         p_loss=p, median_dtw_slope=float(g[slope_col].median()),
                         eligible=len(g) >= MIN_WELLS, evidence=classify(p)))
    return pd.DataFrame(rows)


def evidence_cells(w: pd.DataFrame) -> pd.DataFrame:
    """Spatially balanced class: loss indicator averaged within each 0.5-degree cell, the
    unit share as the mean over cells, with a leave-one-cell check (at least 3 cells)."""
    s = w[np.isfinite(w.slope) & (w.slope != 0)].assign(loss=lambda x: (x.slope > 0).astype(float))
    rows = []
    for unit, g in s.groupby("Study_area"):
        c = g.groupby(["lat_idx", "lon_idx"]).loss.mean().to_numpy()
        share = float(c.mean())
        ok = len(g) >= MIN_WELLS and len(c) >= MIN_CELLS
        ev = "uncertain"
        if ok:
            loco = np.array([np.delete(c, i).mean() for i in range(len(c))])
            if share >= 2 / 3 and (loco > 0.5).all():
                ev = "clear_loss"
            elif share <= 1 / 3 and (loco < 0.5).all():
                ev = "clear_gain"
        rows.append(dict(Study_area=unit, rule="cell_balanced", n_wells=len(g), n_cells=len(c),
                         p_loss=share, median_dtw_slope=float(g.slope.median()), eligible=ok,
                         evidence=ev))
    return pd.DataFrame(rows)


def with_union(w: pd.DataFrame) -> pd.DataFrame:
    return pd.concat([w, w[w.Study_area.isin(CASE)].assign(Study_area=UNION)], ignore_index=True)


def step_wells(out_dir: Path) -> None:
    mk = pd.read_csv(MASKS)[["Study_area", "lat_idx", "lon_idx"]]
    mk = pd.concat([mk, mk[mk.Study_area.isin(CASE)].assign(Study_area=UNION)], ignore_index=True)
    masks = mk.groupby("Study_area").size().rename("cells_in_mask")
    per_well, ev, cov = [], [], []
    for which in FILES:
        st, V, year, season = load_wells(which)
        jw = join_polygons(st)
        print(f"[wells] {which}: {len(jw):,} well-aquifer pairs, {jw.well.nunique():,} wells in "
              f"{jw.Study_area.nunique()} cohort aquifers", flush=True)
        idx = st.set_index("well").index.get_indexer(jw.well.unique())
        sub = st.iloc[idx].reset_index(drop=True)
        for wid, (y0, y1) in WINDOWS.items():
            t = pd.concat([sub, well_trends(V[idx], year, season, y0, y1)], axis=1)
            w = with_union(jw.merge(t, on="well"))
            w["window"], w["well_set"] = wid, which
            if which == "final_product":
                e = [evidence(w, "slope", "final_product")]
            else:
                per_well.append(w)
                q = w[np.isfinite(w.slope)]
                strict = q[(q.n_years >= STRICT_YEARS) & (q.n_readings >= STRICT_READINGS)]
                e = [evidence(w, "slope", "primary"), evidence(w, "slope_may", "may"),
                     evidence(w, "slope_november", "november"),
                     evidence(w, "slope_annual", "annual"),
                     evidence(q[q.well_type == "Dug well"], "slope", "dug"),
                     evidence(q[q.well_type.isin(DEEP)], "slope", "deep"),
                     evidence_cells(w), evidence(strict, "slope", "strict")]
                c = w.groupby("Study_area").agg(
                    wells=("well", "size"), record_length=("length_ok", "sum"),
                    qualifying=("slope", lambda x: int(np.isfinite(x).sum())),
                    signed=("slope", lambda x: int((np.isfinite(x) & (x != 0)).sum())))
                c["cells"] = q.groupby("Study_area").apply(
                    lambda g: g[["lat_idx", "lon_idx"]].drop_duplicates().shape[0])
                c["median_readings"] = q.groupby("Study_area").n_readings.median()
                c["dug"] = q[q.well_type == "Dug well"].groupby("Study_area").size()
                c["deep"] = q[q.well_type.isin(DEEP)].groupby("Study_area").size()
                held = q[["Study_area", "lat_idx", "lon_idx"]].drop_duplicates().merge(
                    mk, on=["Study_area", "lat_idx", "lon_idx"])
                c["mask_cells_with_wells"] = held.groupby("Study_area").size()
                c = c.fillna(0).reset_index()
                c["cells_in_mask"] = c.Study_area.map(masks)
                c["cell_share"] = c.mask_cells_with_wells / c.cells_in_mask
                c["window"] = wid
                cov.append(c)
            e = pd.concat(e, ignore_index=True)
            e["window"] = wid
            ev.append(e)
            p = e[(e.rule.isin(["primary", "final_product"])) & e.eligible]
            print(f"[wells] {which} {wid}: {int(np.isfinite(t.slope).sum()):,} qualifying wells; "
                  f"{len(p[p.Study_area != UNION])} eligible aquifers", flush=True)
    ev = pd.concat(ev, ignore_index=True)
    ev["well_sign"] = np.select([ev.evidence == "clear_loss", ev.evidence == "clear_gain"],
                                [-1, 1], 0)
    ev["system"] = ev.Study_area.map(system_of)
    ev["role"] = ev.Study_area.map(role_of)
    ev.to_csv(out_dir / "india_well_evidence.csv", index=False)
    cov = pd.concat(cov, ignore_index=True)
    cov["role"] = cov.Study_area.map(role_of)
    cov.to_csv(out_dir / "india_coverage.csv", index=False)
    pw = pd.concat(per_well, ignore_index=True)
    pw = pw[pw.Study_area != UNION]
    pw["storage_sign"] = -np.sign(pw.slope)
    pw.to_csv(out_dir / "india_well_trends_per_well.csv.gz", index=False)


# GRACE ########################################################################

def step_grace(out_dir: Path) -> None:
    """Union of the three case units: per recipe, the cell-count-weighted mean of the units'
    trends; verdict and diagnostics as for a unit. The unit assessments themselves are
    those of grace_assessments.csv and are only checked here."""
    z = {c: np.load(NPZ_DIR / f"monthly_{c}.npz", allow_pickle=True) for c in CENTRES}
    sa = [str(s) for s in z["csr"]["study_area"]]
    k = [sa.index(u) for u in CASE]
    t = 1970.0 + np.asarray(z["csr"]["dates_jd"], float) / 365.25
    dates = pd.to_datetime(z["csr"]["dates_jd"], unit="D", origin="1970-01-01")
    Y = np.concatenate([z[c]["series"][k].astype(np.float64) for c in CENTRES], axis=1)
    assert Y.shape[:2] == (3, 1920)
    reps = {"TWS": Y}
    for name, f in (("GWS_GLDAS", "gws_aux_gldas_monthly.csv"),
                    ("GWS_ERA5", "gws_aux_era5land_monthly.csv")):
        a = pd.read_csv(AUX_DIR / f)
        wide = a.pivot(index="month", columns="Study_area", values="aux_cm")
        wide = wide.reindex([f"{d.year:04d}-{d.month:02d}" for d in dates])[list(CASE)]
        wide = wide.to_numpy(float).T
        assert np.isfinite(wide).all()
        reps[name] = Y - wide[:, None, :]
    wgt = pd.read_csv(MASKS).groupby("Study_area").size().reindex(list(CASE)).to_numpy(float)
    frozen = pd.read_csv(out_dir.parent / "grace_assessments.csv").set_index(
        ["Study_area", "window", "representation"])
    rows = []
    for wid, (y0, y1) in WINDOWS.items():
        sel = np.asarray((dates.year >= y0) & (dates.year <= y1))
        for r, Yr in reps.items():
            tr, _ = ols_slopes(Yr, t, sel)
            d = diagnostics(tr)
            for i, u in enumerate(CASE):                    # the frozen unit rows are reproduced
                f = frozen.loc[(u, wid, r)]
                assert np.isclose(d["median_trend"][i], f.median_trend, atol=1e-9)
                assert np.isclose(d["consensus"][i], f.consensus, atol=1e-12)
            assert np.isfinite(tr).all()
            u = diagnostics((tr * wgt[:, None]).sum(0) / wgt.sum())
            rows.append(dict(Study_area=UNION, window=wid, representation=r,
                             **{a: float(b) for a, b in u.items()}, system="Indo-Gangetic Plain"))
    pd.DataFrame(rows).to_csv(out_dir / "india_grace_union.csv", index=False)
    print(f"[grace] union of {len(CASE)} units, weights {wgt.astype(int).tolist()} cells",
          flush=True)


# COMPARE ######################################################################

def assemble(g: pd.DataFrame) -> pd.DataFrame:
    """Verdict, diagnostics and the three flags: trend below the boundary, recipe
    consensus below 0.95, land models with opposite signs."""
    g = g.copy()
    g["verdict"] = np.sign(g.median_trend)
    g["m"], g["s"] = g.median_trend.abs(), g.consensus
    v = g[g.representation != "TWS"].pivot(index=["Study_area", "window"], columns="representation",
                                           values="verdict")
    conflict = (v.GWS_GLDAS != v.GWS_ERA5).rename("c").reset_index()
    g = g.merge(conflict, on=["Study_area", "window"])
    g["flag_m"] = g.m < g.representation.map(BOUND)
    g["flag_s"] = g.s < 0.95
    g["flag_c"] = (g.representation != "TWS") & g.c
    g["flag"] = g.flag_m | g.flag_s | g.flag_c
    return g


def step_compare(out_dir: Path) -> None:
    grace = pd.concat([pd.read_csv(out_dir.parent / "grace_assessments.csv"),
                       pd.read_csv(out_dir / "india_grace_union.csv")], ignore_index=True)
    g = assemble(grace)
    ev = pd.read_csv(out_dir / "india_well_evidence.csv")
    p = ev[(ev.rule == "primary") & ev.eligible]
    x = g.merge(p[["Study_area", "window", "role", "n_wells", "n_cells", "p_loss", "evidence",
                   "well_sign"]], on=["Study_area", "window"])
    x["outcome"] = np.select([x.role == "border", x.evidence == "uncertain",
                              x.verdict == x.well_sign],
                             ["not assessed (Indian side only)", "not resolved by wells",
                              "corroborated"], "conflict")
    x.to_csv(out_dir / "india_comparison.csv", index=False)
    # Flag table, matched window, clear well evidence: the aquifers of well_evidence.csv,
    # and the same aquifers with the eligible Indian units added (border units and the
    # union excluded).
    fw = pd.read_csv(out_dir.parent / "well_evidence.csv")
    fw = fw[(fw.window == "matched") & fw.eligible & (fw.evidence != "uncertain")]
    frozen = g[g.window == "matched"].merge(fw[["Study_area", "well_sign"]], on="Study_area")
    india = x[(x.window == "matched") & x.role.isin(["case", "other"])
              & (x.evidence != "uncertain")]
    assert not set(india.Study_area) & set(frozen.Study_area)
    cols = ["Study_area", "representation", "verdict", "well_sign", "flag"]
    rows = []
    for name, d in (("frozen", frozen[cols]),
                    ("with India", pd.concat([frozen[cols], india[cols]]))):
        d = d.assign(agree=d.verdict == d.well_sign)
        for (r, fl), q in d.groupby(["representation", "flag"]):
            rows.append(dict(set=name, representation=r, flagged=bool(fl), n=len(q),
                             agree=int(q.agree.sum())))
    pd.DataFrame(rows).to_csv(out_dir / "india_pooled_rule.csv", index=False)
    print(x[x.role.isin(["case", "union"])].sort_values(["window", "representation", "Study_area"])[
        ["window", "representation", "Study_area", "n_wells", "p_loss", "evidence", "median_trend",
         "consensus", "flag", "outcome"]].to_string(index=False), flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", choices=("wells", "grace", "compare"), required=True)
    ap.add_argument("--out_dir", type=Path, required=True)
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    {"wells": step_wells, "grace": step_grace, "compare": step_compare}[a.step](a.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
