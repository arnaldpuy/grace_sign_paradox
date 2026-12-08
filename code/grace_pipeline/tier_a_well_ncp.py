"""North China Plain wells against GRACE (test N1): rising levels after 2020
within the 2018-2024 network (window 2020-01 to 2024-12), against the GRACE trend
of tier_a_trajectory_ncp.py on the same window.

Steps
  wells    read, verify and assign the wells; seasonal Theil-Sen trends; cell
           shares and spatial-consistency verdicts
  grace    per-recipe GRACE verdicts on the same window (E1, E3; R3, R2)
  compare  GRACE verdicts against well verdicts

Inputs (not distributed), under $GRACE_DATA_ROOT/raw/wells/long_2025_ncp/: the
2005-2017 wells of Xu, Long and Cui (doi:10.5281/zenodo.17799537, CC BY 4.0), read
for the coverage table only, and the 2018-2024 wells and the study-domain polygon
of Long et al. (2025), provided by D. Long for this study. The 2018-2024 records
are not public. This script writes a per-well table (ncp_wells_per_well.csv.gz)
and a per-cell table (ncp_n1_cells.csv) derived from them; these are not
distributed. The repository carries only the tables aggregated by aquifer unit
(ncp_coverage.csv, ncp_n1_verdicts.csv) and the GRACE verdicts.

Usage
    cd grace_sign_paradox/code
    python -m grace_pipeline.tier_a_well_ncp --step wells   --out_dir <dir>
    python -m grace_pipeline.tier_a_well_ncp --step grace   --out_dir <dir>
    python -m grace_pipeline.tier_a_well_ncp --step compare --out_dir <dir>
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

from .tier_a_well_corroboration import AUX_DIR, JAS, MASKS, NPZ_DIR, WELLS_RAW

IN_DIR = WELLS_RAW / "long_2025_ncp"

FILES = {  # file name and SHA-256 of the copy used in the paper
    "old": ("GroundwaterDepth_2005_2017.xlsx",
            "fc559607db47eabac34b61569798d6e6d9ff96422e147efb16a592786b05cb6a"),
    "new": ("GW-Dph-2018-2024-NCP.xlsx",
            "d75e24d87f1ea290cdb95b777af8f8e3a4e0f1075c5b398084c6b19c93218d7c"),
    "domain": ("ncp_84_new.geojson",
               "ece465e66b4724e0a5d24444f7dea39e3ee21a77163f6b9d8ad0d8da54bb38e1"),
}
UNITS = ("Central Alluvial-Laucustrine Plain (North China Plain)",
         "Central Littoral Plain (North China Plain)",
         "Northcentral Piedmont Plain (North China Plain)",
         "Yellow River Alluvial Plain (North China Plain)")
UNION = "North China Plain union (4 units)"
DOMAIN = "Study domain (Long et al. 2025)"
STRATA = ("all", "unconfined", "confined")


def ym(s: str) -> int:
    y, m = s.split("-")
    return int(y) * 12 + int(m) - 1


BEFORE = (ym("2005-01"), ym("2017-12"))
AFTER = (ym("2020-01"), ym("2024-12"))
RULE_AFTER = {"primary": (48, 48), "strict": (54, 57)}   # (valid months, first-to-last span)
RULE_BEFORE = (60, 84)


# INPUT ######################################################################

def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read_xlsx(path: Path) -> pd.DataFrame:
    """First worksheet of an .xlsx file as a DataFrame (header in row 1)."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    z = zipfile.ZipFile(path)
    ss = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(f"{ns}si"):
            ss.append("".join(t.text or "" for t in si.iter(f"{ns}t")))
    sheet = "xl/worksheets/sheet1.xml"
    rows = []
    for r in ET.fromstring(z.read(sheet)).iter(f"{ns}row"):
        rec = {}
        for c in r.iter(f"{ns}c"):
            col = re.match(r"[A-Z]+", c.get("r")).group(0)
            ci = 0
            for ch in col:
                ci = ci * 26 + ord(ch) - 64
            typ, v = c.get("t"), c.find(f"{ns}v")
            if typ == "inlineStr":
                val = "".join(t.text or "" for t in c.iter(f"{ns}t"))
            elif v is None:
                continue
            elif typ == "s":
                val = ss[int(v.text)]
            elif typ == "str":
                val = v.text
            else:
                val = float(v.text)
            rec[ci - 1] = val
        rows.append(rec)
    ncol = max(max(r) for r in rows if r) + 1
    header = [rows[0].get(i) for i in range(ncol)]
    return pd.DataFrame([[r.get(i) for i in range(ncol)] for r in rows[1:]], columns=header)


def stratum_of(code) -> str | None:
    if 10 < code <= 19:
        return "unconfined"
    if 20 < code <= 29:
        return "confined"
    return None


def load_wells() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Long tables: wells (one row per well) and values (well, mk, depth)."""
    for k, (f, h) in FILES.items():
        assert sha256(IN_DIR / f) == h, f"{f}: digest differs from the copy used in the paper"
    log = {}
    wells, vals = [], []
    for net in ("old", "new"):
        x = read_xlsx(IN_DIR / FILES[net][0])
        x = x[x.City.notna()].reset_index(drop=True)
        mcols = [c for c in x.columns if isinstance(c, str) and re.fullmatch(r"\d{4}-\d{2}", c)]
        x["well"] = (x.ID.astype(int).astype(str) if net == "old"
                     else "N" + (x.index + 1).astype(str).str.zfill(4))
        x["network"] = net
        x["stratum"] = x.Type.map(stratum_of)
        log[f"{net}_wells"] = len(x)
        log[f"{net}_excluded_type"] = int(x.stratum.isna().sum())
        wells.append(x[["well", "network", "City", "Type", "stratum", "Lon", "Lat"]])
        v = x.melt(id_vars="well", value_vars=mcols, var_name="month", value_name="depth").dropna()
        v["mk"] = v.month.map(ym)
        vals.append(v[["well", "mk", "depth"]].assign(depth=lambda d: d.depth.astype(float)))
    return pd.concat(wells, ignore_index=True), pd.concat(vals, ignore_index=True), log


def assign(w: pd.DataFrame) -> pd.DataFrame:
    import geopandas as gpd
    shp = gpd.read_file(JAS / "aquifers_shp" / "jasechko_et_al_2024_aquifers.shp").to_crs("EPSG:4326")
    shp["Study_area"] = shp.Aquifer + " (" + shp.Broader.astype(str) + ")"
    shp = shp[shp.Study_area.isin(UNITS)]
    assert shp.Study_area.nunique() == 4
    g = gpd.GeoDataFrame(w, geometry=gpd.points_from_xy(w.Lon, w.Lat), crs="EPSG:4326")
    j = gpd.sjoin(g, shp[["Study_area", "geometry"]], how="left", predicate="within")
    assert not j.index.duplicated().any(), "a well falls in two units"
    dom = gpd.read_file(IN_DIR / FILES["domain"][0]).to_crs("EPSG:4326").union_all()
    w = w.copy()
    w["unit"] = j.Study_area.to_numpy()
    w["in_domain"] = g.within(dom).to_numpy()
    w["lat_idx"] = np.floor((w.Lat + 85.0) / 0.5).astype(int)
    w["lon_idx"] = np.floor((w.Lon + 180.0) / 0.5).astype(int)
    w["cell"] = w.lat_idx.astype(str) + "_" + w.lon_idx.astype(str)
    return w


# TRENDS #####################################################################

def seasonal_sen(mk: np.ndarray, y: np.ndarray) -> float:
    """Seasonal Theil-Sen slope (Hirsch et al. 1982), units per year: median
    over all same-calendar-month pairs of value difference / years apart."""
    mon, yr = mk % 12, mk // 12
    s = []
    for m in range(12):
        k = mon == m
        if k.sum() < 2:
            continue
        i, j = np.triu_indices(int(k.sum()), 1)
        yy, vv = yr[k], y[k]
        s.append((vv[j] - vv[i]) / (yy[j] - yy[i]))
    return float(np.median(np.concatenate(s))) if s else np.nan


def window_trend(v: pd.DataFrame, lo: int, hi: int) -> pd.DataFrame:
    v = v[(v.mk >= lo) & (v.mk <= hi)]
    out = []
    for wid, g in v.groupby("well", sort=False):
        mk, y = g.mk.to_numpy(), g.depth.to_numpy()
        out.append(dict(well=wid, n=len(g), span=int(mk.max() - mk.min()),
                        L=-seasonal_sen(mk, y)))           # level trend, m/yr, + = rising
    return pd.DataFrame(out)


def verdict(cell_ind: pd.Series) -> str:
    """Spatial-consistency verdict on per-cell values."""
    v = cell_ind.to_numpy(float)
    share = v.mean()
    loco = np.array([np.delete(v, i).mean() for i in range(len(v))])
    if share >= 2 / 3 and (loco > 0.5).all():
        return "consistent_yes"
    if share <= 1 / 3 and (loco < 0.5).all():
        return "consistent_no"
    return "mixed"


def groups(w: pd.DataFrame):
    for u in UNITS:
        yield u, w[w.unit == u]
    yield UNION, w[w.unit.isin(UNITS)]
    yield DOMAIN, w[w.in_domain]


def step_wells(out_dir: Path) -> None:
    w, vals, log = load_wells()
    w = assign(w)
    old_tr = window_trend(vals[vals.well.isin(w.well[w.network == "old"])], *BEFORE)
    new_tr = window_trend(vals[vals.well.isin(w.well[w.network == "new"])], *AFTER)
    old_tr = old_tr.rename(columns={"n": "n_before", "span": "span_before", "L": "Lb"})
    new_tr = new_tr.rename(columns={"n": "n_after", "span": "span_after", "L": "La"})
    w = w.merge(old_tr, on="well", how="left").merge(new_tr, on="well", how="left")
    w["q_before"] = (w.n_before >= RULE_BEFORE[0]) & (w.span_before >= RULE_BEFORE[1])
    for r, (n, s) in RULE_AFTER.items():
        w[f"q_after_{r}"] = (w.n_after >= n) & (w.span_after >= s)
    w = w[w.stratum.notna()]
    w.to_csv(out_dir / "ncp_wells_per_well.csv.gz", index=False, float_format="%.6g")

    # coverage
    cov = []
    for gname, g in groups(w):
        for net in ("old", "new"):
            gg = g[g.network == net]
            q = gg.q_before if net == "old" else gg.q_after_primary
            for st in STRATA:
                s = gg if st == "all" else gg[gg.stratum == st]
                qs = q.loc[s.index]
                cov.append(dict(group=gname, network=net, stratum=st, wells=len(s),
                                cells=s.cell.nunique(), qualifying=int(qs.sum()),
                                qualifying_cells=s[qs].cell.nunique(),
                                median_valid_months=float((s.n_before if net == "old"
                                                           else s.n_after).median())))
    pd.DataFrame(cov).to_csv(out_dir / "ncp_coverage.csv", index=False)

    # N1
    n1, n1c = [], []
    for gname, g in groups(w):
        for rule in RULE_AFTER:
            for st in STRATA:
                q = g[(g.network == "new") & g[f"q_after_{rule}"]]
                if st != "all":
                    q = q[q.stratum == st]
                q = q.assign(pos=q.La > 0)
                cs = q.groupby("cell").pos.mean()
                elig = len(q) >= 10 and len(cs) >= 3
                n1.append(dict(group=gname, rule=rule, stratum=st, n_wells=len(q), n_cells=len(cs),
                               eligible=elig, share_cell=float(cs.mean()) if len(cs) else np.nan,
                               share_well=float(q.pos.mean()) if len(q) else np.nan,
                               median_La=float(q.La.median()) if len(q) else np.nan,
                               verdict=verdict(cs) if elig else "ineligible",
                               verdict_wellweighted=(("consistent_yes" if q.pos.mean() >= 2 / 3 else
                                                      "consistent_no" if q.pos.mean() <= 1 / 3 else
                                                      "mixed") if elig else "ineligible")))
                if rule == "primary":
                    n1c.append(q.groupby("cell").agg(n=("pos", "size"), share=("pos", "mean"),
                                                     median_La=("La", "median")).reset_index()
                               .assign(group=gname, stratum=st))
    pd.DataFrame(n1).to_csv(out_dir / "ncp_n1_verdicts.csv", index=False)
    pd.concat(n1c).to_csv(out_dir / "ncp_n1_cells.csv", index=False)

    log.update(qualifying_new_primary=int(w.q_after_primary.sum()),
               qualifying_old=int(w.q_before.sum()))
    (out_dir / "ncp_wells_log.json").write_text(json.dumps(log, indent=2))
    print(json.dumps(log, indent=2))


# GRACE ######################################################################

def step_grace(out_dir: Path, masks_csv: Path) -> None:
    from .tier_a_trajectory_ncp import load, estimate, WINDOWS_2020, REPS
    assert WINDOWS_2020[1] == AFTER
    recipes, mk, t, t_epoch, weights, cells, data = load(NPZ_DIR, AUX_DIR, masks_csv)
    valid = np.isfinite(data[UNION]["TWS"])
    rows = []
    for u in list(UNITS) + [UNION]:
        for rep in REPS:
            for est in ("E1", "E3"):
                b, a, d, el, nb, na = estimate(data[u][rep], valid, t_epoch, mk, WINDOWS_2020,
                                               est, "common")
                x = a[el]
                f = float((x > 0).mean()) if len(x) else np.nan
                rows.append(dict(test="N1", unit=u, representation=rep, estimator=est,
                                 n_eligible=int(el.sum()), n_before=int(nb.max()), n_after=int(na.max()),
                                 f_yes=f, median=float(np.median(x)) if len(x) else np.nan,
                                 q05=float(np.percentile(x, 5)) if len(x) else np.nan,
                                 q95=float(np.percentile(x, 95)) if len(x) else np.nan,
                                 R3=("yes" if f >= 0.95 else "no" if f <= 0.05 else "unresolved"),
                                 R2=("yes" if np.median(x) > 0 else "no") if len(x) else "na"))
    G = pd.DataFrame(rows)
    G.to_csv(out_dir / "ncp_grace_verdicts.csv", index=False)
    print(G[(G.estimator == "E1")].to_string())


# COMPARE ####################################################################

def step_compare(out_dir: Path) -> None:
    G = pd.read_csv(out_dir / "ncp_grace_verdicts.csv")
    n1 = pd.read_csv(out_dir / "ncp_n1_verdicts.csv").rename(columns={"group": "unit"})
    C = n1[n1.rule == "primary"].merge(G[G.test == "N1"], on="unit", how="left")
    C.to_csv(out_dir / "ncp_comparison.csv", index=False)
    show = C[(C.representation == "GWS_GLDAS") & (C.estimator == "E1")]
    print(show[["unit", "stratum", "verdict", "R3", "R2", "f_yes", "share_cell"]].to_string())


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--step", required=True, choices=("wells", "grace", "compare"))
    ap.add_argument("--out_dir", type=Path, required=True)
    ap.add_argument("--masks_csv", type=Path, default=MASKS)
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    {"wells": lambda: step_wells(a.out_dir), "grace": lambda: step_grace(a.out_dir, a.masks_csv),
     "compare": lambda: step_compare(a.out_dir)}[a.step]()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
