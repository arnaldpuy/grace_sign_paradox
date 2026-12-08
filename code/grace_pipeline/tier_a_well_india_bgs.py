"""A second well source for the Trans Gangetic Plain: cross-check of the India wells test.

The well rule is that of tier_a_well_corroboration.py:
annual values, at least 10 within the window with the last and first years at
least 10 apart, Theil-Sen slope of depth to water, two-thirds evidence classes.

Wells: MacAllister, Krishan, Basharat and MacDonald (2021), "A century of
groundwater accumulation in Pakistan and northwest India - dataset", NERC EDS
National Geoscience Data Centre, doi:10.5285/150c95f7-18bf-4f66-880b-8364b7257b26
(Open Government Licence). Indian sites only: the Pakistani record stops in 2010.
The records are not distributed here: place India_Pakistan_WL_NGDC.xlsx under
$GRACE_DATA_ROOT/raw/wells/macallister_2021_bgs/. In the code and in the output
columns, "a2" denotes the national network of tier_a_well_india.py.

Usage
    cd grace_sign_paradox/code
    python -m grace_pipeline.tier_a_well_india_bgs --out_dir <dir>/india_bgs
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from .tier_a_well_corroboration import (COHORT, JAS, MASKS, MIN_SPAN, MIN_VALUES, MIN_WELLS,
                                        WELLS_RAW, WINDOWS, theil_sen)
from .tier_a_well_india import BOUND, MIN_CELLS, assemble, classify

IN_FILE = WELLS_RAW / "macallister_2021_bgs" / "India_Pakistan_WL_NGDC.xlsx"
DIGEST = "4b4af1b16f3919708e3d7e6612e9d53aba5095b8a59224d4d51ecfef1bedeb63"
UNIT = "Trans Gangetic Plain (Indo-Gangetic Plain)"
PRIMARY = "policy"                                          # the primary window, 2003-2016
STRICT_VALUES, FAR_KM = 12, 1.0


def km(lat1, lon1, lat2, lon2):
    p = np.pi / 180
    a = (np.sin((lat2 - lat1) * p / 2) ** 2
         + np.cos(lat1 * p) * np.cos(lat2 * p) * np.sin((lon2 - lon1) * p / 2) ** 2)
    return 2 * 6371 * np.arcsin(np.sqrt(a))


def load_sites() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Indian sites with their cohort aquifer and cell, and their valid annual values."""
    import geopandas as gpd
    assert hashlib.sha256(IN_FILE.read_bytes()).hexdigest() == DIGEST
    d = pd.read_excel(IN_FILE, sheet_name="Full_dataset")
    assert len(d) == 68782 and d.OW_ID.nunique() == 4028
    d = d[d.OW_ID.astype(str).str.startswith("IND")].copy()
    d["year"] = pd.to_datetime(d.DATE).dt.year
    d["depth"] = pd.to_numeric(d.WL_MBGL, errors="coerce")
    v = d[d.depth.notna()][["OW_ID", "year", "depth"]]
    assert not v.duplicated(["OW_ID", "year"]).any() and (v.depth > 0).all()
    st = d.groupby("OW_ID", sort=False).agg(Lon=("LONG", "first"), Lat=("LAT", "first"))
    st = st.reset_index()
    assert len(st) == 717
    cohort = pd.read_csv(COHORT)
    shp = gpd.read_file(JAS / "aquifers_shp" / "jasechko_et_al_2024_aquifers.shp")
    shp["combo_key"] = [a if (b is None or (isinstance(b, float) and np.isnan(b))
                              or str(b).strip() in ("", "-")) else f"{a} ({b})"
                        for a, b in zip(shp["Aquifer"], shp["Broader"])]
    key = {s.lower(): s for s in cohort.Study_area}
    shp = shp[shp.combo_key.str.lower().isin(key)].copy()
    shp["Study_area"] = shp.combo_key.str.lower().map(key)
    g = gpd.GeoDataFrame(st[["OW_ID"]].copy(), geometry=gpd.points_from_xy(st.Lon, st.Lat),
                         crs="EPSG:4326")
    j = gpd.sjoin(g, shp[["Study_area", "geometry"]].to_crs("EPSG:4326"), how="left",
                  predicate="within")
    assert not j.OW_ID.duplicated().any()
    st["Study_area"] = j.Study_area.to_numpy()
    st["lat_idx"] = np.floor((st.Lat + 85) / 0.5).astype(int)
    st["lon_idx"] = np.floor((st.Lon + 180) / 0.5).astype(int)
    return st, v


def well_trends(v: pd.DataFrame, y0: int, y1: int) -> pd.DataFrame:
    """Section 4 rule and trend, as in tier_a_well_corroboration.step_wells."""
    d = v[(v.year >= y0) & (v.year <= y1)].sort_values(["OW_ID", "year"])
    rows = []
    for sid, g in d.groupby("OW_ID", sort=False):
        yrs = g.year.to_numpy(float)
        if len(yrs) < MIN_VALUES or yrs[-1] - yrs[0] < MIN_SPAN:
            continue
        rows.append((sid, len(yrs), int(yrs[0]), int(yrs[-1]),
                     theil_sen(yrs, g.depth.to_numpy(float))))
    return pd.DataFrame(rows, columns=["OW_ID", "n_years", "first_year", "last_year",
                                       "dtw_slope_m_yr"])


def evidence(w: pd.DataFrame, rule: str) -> dict:
    s = w[w.dtw_slope_m_yr != 0]
    p = float((s.dtw_slope_m_yr > 0).mean()) if len(s) else np.nan
    return dict(rule=rule, n_wells=len(s),
                n_cells=s[["lat_idx", "lon_idx"]].drop_duplicates().shape[0], p_loss=p,
                median_dtw_slope=float(s.dtw_slope_m_yr.median()) if len(s) else np.nan,
                eligible=len(s) >= MIN_WELLS, evidence=classify(p) if len(s) else "uncertain")


def evidence_cells(w: pd.DataFrame) -> dict:
    s = w[w.dtw_slope_m_yr != 0].assign(loss=lambda x: (x.dtw_slope_m_yr > 0).astype(float))
    c = s.groupby(["lat_idx", "lon_idx"]).loss.mean().to_numpy()
    share, ev = float(c.mean()), "uncertain"
    ok = len(s) >= MIN_WELLS and len(c) >= MIN_CELLS
    if ok:
        loco = np.array([np.delete(c, i).mean() for i in range(len(c))])
        if share >= 2 / 3 and (loco > 0.5).all():
            ev = "clear_loss"
        elif share <= 1 / 3 and (loco < 0.5).all():
            ev = "clear_gain"
    return dict(rule="cell_balanced", n_wells=len(s), n_cells=len(c), p_loss=share,
                median_dtw_slope=float(s.dtw_slope_m_yr.median()), eligible=ok, evidence=ev)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out_dir", type=Path, required=True)
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    st, v = load_sites()
    a2 = pd.read_csv(a.out_dir.parent / "india" / "india_well_trends_per_well.csv.gz")
    a2q = a2[(a2.Study_area == UNIT) & (a2.window == "policy") & np.isfinite(a2.slope)]
    a2q = a2q.drop_duplicates("well")
    mk = pd.read_csv(MASKS)
    mk = mk[mk.Study_area == UNIT][["lat_idx", "lon_idx"]]
    per_well, ev, cov = [], [], []
    for wid, (y0, y1) in WINDOWS.items():
        w = st.merge(well_trends(v, y0, y1), on="OW_ID")
        w["window"] = wid
        per_well.append(w)
        for unit, g in w.groupby("Study_area"):
            held = g[["lat_idx", "lon_idx"]].drop_duplicates().merge(mk, on=["lat_idx", "lon_idx"])
            cov.append(dict(Study_area=unit, window=wid, sites=int((st.Study_area == unit).sum()),
                            qualifying=len(g), signed=int((g.dtw_slope_m_yr != 0).sum()),
                            cells=g[["lat_idx", "lon_idx"]].drop_duplicates().shape[0],
                            mask_cells_with_wells=len(held) if unit == UNIT else np.nan,
                            cells_in_mask=len(mk) if unit == UNIT else np.nan,
                            median_values=float(g.n_years.median()),
                            last_year_min=int(g.last_year.min()),
                            last_year_max=int(g.last_year.max())))
        u = w[w.Study_area == UNIT].copy()
        u["dist_a2_km"] = [km(la, lo, a2q.Lat.to_numpy(), a2q.Lon.to_numpy()).min()
                           for la, lo in zip(u.Lat, u.Lon)]
        rows = [evidence(u, "primary"), evidence_cells(u),
                evidence(u[u.n_years >= STRICT_VALUES], "strict"),
                evidence(u[u.dist_a2_km > FAR_KM], "far_from_a2")]
        for r in rows:
            r.update(Study_area=UNIT, window=wid)
        ev += rows
        print(f"[wells] {wid}: {len(w)} qualifying Indian sites, {len(u)} in the unit", flush=True)
    ev = pd.DataFrame(ev)
    ev["well_sign"] = np.select([ev.evidence == "clear_loss", ev.evidence == "clear_gain"],
                                [-1, 1], 0)
    ev["role"] = np.where(ev.window == PRIMARY, "primary window", "secondary window")
    ev.to_csv(a.out_dir / "india_bgs_well_evidence.csv", index=False)
    pd.DataFrame(cov).to_csv(a.out_dir / "india_bgs_coverage.csv", index=False)
    pd.concat(per_well, ignore_index=True).assign(
        storage_sign=lambda x: -np.sign(x.dtw_slope_m_yr)).to_csv(
        a.out_dir / "india_bgs_well_trends_per_well.csv.gz", index=False)
    # Comparison with the GRACE assessments and with the national-network class of the unit
    g = assemble(pd.read_csv(a.out_dir.parent / "grace_assessments.csv"))
    g = g[g.Study_area == UNIT]
    p = ev[ev.rule == "primary"][["window", "n_wells", "p_loss", "evidence", "well_sign",
                                  "eligible"]]
    x = g.merge(p, on="window")
    x["outcome"] = np.select([~x.eligible | (x.evidence == "uncertain"), x.verdict == x.well_sign],
                             ["not resolved by wells", "corroborated"], "conflict")
    a2e = pd.read_csv(a.out_dir.parent / "india" / "india_well_evidence.csv")
    a2e = a2e[(a2e.Study_area == UNIT) & (a2e.rule == "primary")]
    x = x.merge(a2e[["window", "n_wells", "p_loss", "evidence"]].rename(
        columns={"n_wells": "a2_n_wells", "p_loss": "a2_p_loss", "evidence": "a2_evidence"}),
        on="window")
    x.to_csv(a.out_dir / "india_bgs_comparison.csv", index=False)
    assert set(BOUND) == set(x.representation)
    print(ev[["window", "rule", "n_wells", "n_cells", "p_loss", "median_dtw_slope", "eligible",
              "evidence"]].round(3).to_string(index=False), flush=True)
    print(x[["window", "representation", "median_trend", "consensus", "flag", "evidence",
             "outcome", "a2_p_loss", "a2_evidence"]].round(3).to_string(index=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
