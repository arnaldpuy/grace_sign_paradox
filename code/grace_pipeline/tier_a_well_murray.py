"""Wells in the Murray Basin against GRACE.

The well rule is that of tier_a_well_corroboration.py.

Wells: Fu, G. (2024), "Groundwater level and its trend/cluster analysis results
in the Murray-Darling Basin", CSIRO Data Collection, doi:10.25919/6fkm-9a54
(CC BY 4.0): annual mean depth to water of 910 bores, 1971 to 2021. Only the
bores inside the Riverine Plains units of the Murray Basin are used. The records
are not distributed here: place BoreInfo.csv and AnnDTW.csv under
$GRACE_DATA_ROOT/raw/wells/fu_2024_csiro_mdb/.

Usage
    cd grace_sign_paradox/code
    python -m grace_pipeline.tier_a_well_murray --out_dir <dir>/murray
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from .tier_a_well_corroboration import (AUX_DIR, CENTRES, COHORT, JAS, MASKS, MIN_SPAN,
                                        MIN_VALUES, NPZ_DIR, WELLS_RAW, WINDOWS, diagnostics,
                                        ols_slopes, system_of, theil_sen)
from .tier_a_well_india import assemble
from .tier_a_well_india_bgs import evidence, evidence_cells

IN_DIR = WELLS_RAW / "fu_2024_csiro_mdb"
FILES = {"BoreInfo.csv": "de2bca0ede0c3d7cf88d20f315621bd698d608cb13d038b454e727c19b8b5177",
         "AnnDTW.csv": "278382b1778417528c9242354b968249ae824bf1065487ffdb65023f53911e2f"}
UNITS = ("Southern Riverine Plains (Murray Basin)", "Eastern Riverine Plains (Murray Basin)",
         "Northern Riverine Plains (Murray Basin)")
UNION = "Riverine Plains union (3 units)"
PRIMARY = "policy"                                          # the primary window, 2003-2016
FIRST_YEAR, N_YEARS = 1971, 51
STRICT_VALUES, DEPTH_M = 12, 50.0


def load_bores() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Bores with their cohort aquifer and cell, and their valid annual values (long)."""
    import geopandas as gpd
    for f, digest in FILES.items():
        assert hashlib.sha256((IN_DIR / f).read_bytes()).hexdigest() == digest, f
    b = pd.read_csv(IN_DIR / "BoreInfo.csv")
    a = pd.read_csv(IN_DIR / "AnnDTW.csv", header=None)
    assert len(b) == 910 and a.shape == (910, N_YEARS) and not b.ID.duplicated().any()
    a.columns = np.arange(FIRST_YEAR, FIRST_YEAR + N_YEARS)
    a.insert(0, "ID", b.ID.to_numpy())
    v = a.melt(id_vars="ID", var_name="year", value_name="depth")
    v["depth"] = pd.to_numeric(v.depth, errors="coerce")
    v = v[v.depth.notna()].astype({"year": int})
    assert (v.depth > 0).all()
    cohort = pd.read_csv(COHORT)
    shp = gpd.read_file(JAS / "aquifers_shp" / "jasechko_et_al_2024_aquifers.shp")
    shp["combo_key"] = [x if (y is None or (isinstance(y, float) and np.isnan(y))
                              or str(y).strip() in ("", "-")) else f"{x} ({y})"
                        for x, y in zip(shp["Aquifer"], shp["Broader"])]
    key = {s.lower(): s for s in cohort.Study_area}
    shp = shp[shp.combo_key.str.lower().isin(key)].copy()
    shp["Study_area"] = shp.combo_key.str.lower().map(key)
    g = gpd.GeoDataFrame(b[["ID"]].copy(), geometry=gpd.points_from_xy(b.Lon, b.Lat),
                         crs="EPSG:4326")
    j = gpd.sjoin(g, shp[["Study_area", "geometry"]].to_crs("EPSG:4326"), how="left",
                  predicate="within")
    assert not j.ID.duplicated().any()
    b["Study_area"] = j.Study_area.to_numpy()
    b["lat_idx"] = np.floor((b.Lat + 85) / 0.5).astype(int)
    b["lon_idx"] = np.floor((b.Lon + 180) / 0.5).astype(int)
    return b, v


def well_trends(v: pd.DataFrame, y0: int, y1: int) -> pd.DataFrame:
    """Section 4 rule and trend, as in tier_a_well_corroboration.step_wells."""
    d = v[(v.year >= y0) & (v.year <= y1)].sort_values(["ID", "year"])
    rows = []
    for sid, g in d.groupby("ID", sort=False):
        yrs = g.year.to_numpy(float)
        if len(yrs) < MIN_VALUES or yrs[-1] - yrs[0] < MIN_SPAN:
            continue
        rows.append((sid, len(yrs), int(yrs[0]), int(yrs[-1]),
                     theil_sen(yrs, g.depth.to_numpy(float))))
    return pd.DataFrame(rows, columns=["ID", "n_years", "first_year", "last_year",
                                       "dtw_slope_m_yr"])


def step_wells(out_dir: Path) -> None:
    b, v = load_bores()
    b = b[b.Study_area.isin(UNITS)].copy()
    mk = pd.read_csv(MASKS)
    mk = mk[mk.Study_area.isin(UNITS)][["Study_area", "lat_idx", "lon_idx"]]
    per_well, ev, cov = [], [], []
    for wid, (y0, y1) in WINDOWS.items():
        w = b.merge(well_trends(v[v.ID.isin(b.ID)], y0, y1), on="ID")
        w["window"] = wid
        per_well.append(w)
        wu = pd.concat([w, w.assign(Study_area=UNION)], ignore_index=True)
        for unit, g in wu.groupby("Study_area"):
            m = mk if unit == UNION else mk[mk.Study_area == unit]
            held = g[["lat_idx", "lon_idx"]].drop_duplicates().merge(
                m[["lat_idx", "lon_idx"]].drop_duplicates(), on=["lat_idx", "lon_idx"])
            n_b = len(b) if unit == UNION else int((b.Study_area == unit).sum())
            cov.append(dict(Study_area=unit, window=wid, bores=n_b, qualifying=len(g),
                            signed=int((g.dtw_slope_m_yr != 0).sum()),
                            cells=g[["lat_idx", "lon_idx"]].drop_duplicates().shape[0],
                            mask_cells_with_wells=len(held), cells_in_mask=len(m),
                            median_values=float(g.n_years.median()),
                            last_year_median=float(g.last_year.median()),
                            shallow=int((g.DrillDepth <= DEPTH_M).sum()),
                            deep=int((g.DrillDepth > DEPTH_M).sum())))
            rows = [evidence(g, "primary"), evidence_cells(g),
                    evidence(g[g.n_years >= STRICT_VALUES], "strict"),
                    evidence(g[g.DrillDepth <= DEPTH_M], "shallow"),
                    evidence(g[g.DrillDepth > DEPTH_M], "deep")]
            for r in rows:
                r.update(Study_area=unit, window=wid)
            ev += rows
        print(f"[wells] {wid}: {len(w)} qualifying bores in the three units", flush=True)
    ev = pd.DataFrame(ev)
    ev["well_sign"] = np.select([ev.evidence == "clear_loss", ev.evidence == "clear_gain"],
                                [-1, 1], 0)
    ev["role"] = np.where(ev.window == PRIMARY, "primary window", "secondary window")
    ev.to_csv(out_dir / "murray_well_evidence.csv", index=False)
    pd.DataFrame(cov).to_csv(out_dir / "murray_coverage.csv", index=False)
    pd.concat(per_well, ignore_index=True).assign(
        storage_sign=lambda x: -np.sign(x.dtw_slope_m_yr)).to_csv(
        out_dir / "murray_well_trends_per_well.csv.gz", index=False)


def step_grace(out_dir: Path) -> None:
    """Union of the three units: per recipe, the cell-count-weighted mean of the units'
    trends. The unit rows of grace_assessments.csv are reproduced as a check."""
    z = {c: np.load(NPZ_DIR / f"monthly_{c}.npz", allow_pickle=True) for c in CENTRES}
    sa = [str(s) for s in z["csr"]["study_area"]]
    k = [sa.index(u) for u in UNITS]
    t = 1970.0 + np.asarray(z["csr"]["dates_jd"], float) / 365.25
    dates = pd.to_datetime(z["csr"]["dates_jd"], unit="D", origin="1970-01-01")
    Y = np.concatenate([z[c]["series"][k].astype(np.float64) for c in CENTRES], axis=1)
    assert Y.shape[:2] == (3, 1920)
    reps = {"TWS": Y}
    for name, f in (("GWS_GLDAS", "gws_aux_gldas_monthly.csv"),
                    ("GWS_ERA5", "gws_aux_era5land_monthly.csv")):
        a = pd.read_csv(AUX_DIR / f)
        wide = a.pivot(index="month", columns="Study_area", values="aux_cm")
        wide = wide.reindex([f"{d.year:04d}-{d.month:02d}" for d in dates])[list(UNITS)]
        wide = wide.to_numpy(float).T
        assert np.isfinite(wide).all()
        reps[name] = Y - wide[:, None, :]
    wgt = pd.read_csv(MASKS).groupby("Study_area").size().reindex(list(UNITS)).to_numpy(float)
    frozen = pd.read_csv(out_dir.parent / "grace_assessments.csv").set_index(
        ["Study_area", "window", "representation"])
    rows = []
    for wid, (y0, y1) in WINDOWS.items():
        sel = np.asarray((dates.year >= y0) & (dates.year <= y1))
        for r, Yr in reps.items():
            tr, _ = ols_slopes(Yr, t, sel)
            d = diagnostics(tr)
            for i, u in enumerate(UNITS):
                f = frozen.loc[(u, wid, r)]
                assert np.isclose(d["median_trend"][i], f.median_trend, atol=1e-9)
                assert np.isclose(d["consensus"][i], f.consensus, atol=1e-12)
            assert np.isfinite(tr).all()
            u = diagnostics((tr * wgt[:, None]).sum(0) / wgt.sum())
            rows.append(dict(Study_area=UNION, window=wid, representation=r,
                             **{a: float(b) for a, b in u.items()}, system="Murray Basin"))
    pd.DataFrame(rows).to_csv(out_dir / "murray_grace_union.csv", index=False)
    print(f"[grace] union of {len(UNITS)} units, weights {wgt.astype(int).tolist()} cells",
          flush=True)


def step_compare(out_dir: Path) -> None:
    grace = pd.concat([pd.read_csv(out_dir.parent / "grace_assessments.csv"),
                       pd.read_csv(out_dir / "murray_grace_union.csv")], ignore_index=True)
    g = assemble(grace)
    g = g[g.Study_area.isin(UNITS + (UNION,))]
    ev = pd.read_csv(out_dir / "murray_well_evidence.csv")
    p = ev[ev.rule == "primary"][["Study_area", "window", "n_wells", "n_cells", "p_loss",
                                  "evidence", "well_sign", "eligible"]]
    x = g.merge(p, on=["Study_area", "window"])
    x["outcome"] = np.select([~x.eligible | (x.evidence == "uncertain"),
                              x.verdict == x.well_sign],
                             ["not resolved by wells", "corroborated"], "conflict")
    x["system"] = x.Study_area.map(system_of)
    x.to_csv(out_dir / "murray_comparison.csv", index=False)
    print(ev[["window", "Study_area", "rule", "n_wells", "n_cells", "p_loss", "median_dtw_slope",
              "eligible", "evidence"]].round(3).to_string(index=False), flush=True)
    print(x.sort_values(["window", "representation", "Study_area"])[
        ["window", "representation", "Study_area", "median_trend", "frac_pos", "consensus",
         "flag", "p_loss", "evidence", "outcome"]].round(3).to_string(index=False), flush=True)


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
