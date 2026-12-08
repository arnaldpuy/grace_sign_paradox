"""GRACE assessments on the footprints of the management cases.

For each case footprint (a set of cohort aquifers) and period, the share of the
1,920 recipes returning a loss or a gain in total storage (TWS), in groundwater
with GLDAS-Noah subtracted (GWS-GLDAS) and with ERA5-Land subtracted (GWS-ERA5).
The footprint trend of a recipe is the cell-count-weighted mean of its aquifer
trends. Series, auxiliary corrections and estimator are those of
tier_a_well_corroboration.py (ordinary least squares on the stamped time
coordinate, at least 60 valid months), with periods cut at the month.

Cases
  india_trans      Trans Gangetic Plain, the coded footprint of Rodell et al. (2009)
  pakistan_indus   the seven Indus units, the proxy for the Pakistani Indus plain
  murray           the nine Murray Basin units coded for Leblanc et al. (2009)
  high_plains      the six High Plains units
  high_plains_cs   the five central and southern High Plains units

Usage
    cd grace_sign_paradox/code
    python -m grace_pipeline.tier_a_case_assessments --out_dir <dir>
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .tier_a_well_corroboration import AUX_DIR, CENTRES, MASKS, NPZ_DIR, ols_slopes

MURRAY = ("Central Mallee", "Eastern Riverine Plains", "Ivanhoe Plains", "Northern Mallee",
          "Northern Riverine Plains", "Southern Mallee", "Southern Riverine Plains",
          "Western Riverine Plains", "Wimmera Plain")
FULL = ("2002-04", "2025-12")
CASES = {  # case: (selector of Study_area, {period label: (first month, last month)})
    "india_trans": (lambda s: s == "Trans Gangetic Plain (Indo-Gangetic Plain)",
                    {"claim": ("2002-08", "2008-10"), "wells": ("2003-01", "2022-12"),
                     "full": FULL}),
    "pakistan_indus": (lambda s: s.endswith("(Indus Basin)"),
                       {"claim": ("2003-01", "2016-12"), "longer": ("2003-01", "2022-12"),
                        "full": FULL}),
    "murray": (lambda s: s in {f"{u} (Murray Basin)" for u in MURRAY},
               {"claim": ("2002-08", "2008-04"), "full": FULL}),
    "high_plains": (lambda s: s.endswith("(High Plains)"),
                    {"wells": ("2003-01", "2022-12"), "full": FULL}),
    "high_plains_cs": (lambda s: s.endswith("(High Plains)") and not s.startswith("Northern "),
                       {"wells": ("2003-01", "2022-12"), "full": FULL}),
}
N_UNITS = {"india_trans": 1, "pakistan_indus": 7, "murray": 9, "high_plains": 6,
           "high_plains_cs": 5}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out_dir", type=Path, required=True)
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    z = {c: np.load(NPZ_DIR / f"monthly_{c}.npz", allow_pickle=True) for c in CENTRES}
    sa = [str(s) for s in z["csr"]["study_area"]]
    t = 1970.0 + np.asarray(z["csr"]["dates_jd"], float) / 365.25
    dates = pd.to_datetime(z["csr"]["dates_jd"], unit="D", origin="1970-01-01")
    ym = np.array([f"{d.year:04d}-{d.month:02d}" for d in dates])
    aux = {}
    for name, f in (("GWS_GLDAS", "gws_aux_gldas_monthly.csv"),
                    ("GWS_ERA5", "gws_aux_era5land_monthly.csv")):
        aux[name] = pd.read_csv(AUX_DIR / f).pivot(index="month", columns="Study_area",
                                                   values="aux_cm").reindex(ym)
    cells = pd.read_csv(MASKS).groupby("Study_area").size()
    rows = []
    for case, (pick, periods) in CASES.items():
        units = [s for s in sa if pick(s)]
        assert len(units) == N_UNITS[case], (case, units)
        k = [sa.index(u) for u in units]
        Y = np.concatenate([z[c]["series"][k].astype(np.float64) for c in CENTRES], axis=1)
        assert Y.shape[1] == 1920
        reps = {"TWS": Y}
        for name, wide in aux.items():
            w = wide[units].to_numpy(float).T
            assert np.isfinite(w).all()
            reps[name] = Y - w[:, None, :]
        wgt = cells.reindex(units).to_numpy(float)
        for label, (m0, m1) in periods.items():
            sel = (ym >= m0) & (ym <= m1)
            for r, Yr in reps.items():
                tr, _ = ols_slopes(Yr, t, sel)
                u = (tr * wgt[:, None]).sum(0) / wgt.sum()  # NaN if any unit is ineligible
                ok = np.isfinite(u)
                rows.append(dict(case=case, n_units=len(units), cells=int(wgt.sum()),
                                 period=label, first_month=m0, last_month=m1,
                                 calendar_months=int(sel.sum()), representation=r,
                                 n_recipes=int(ok.sum()), share_loss=float((u[ok] < 0).mean()),
                                 share_gain=float((u[ok] > 0).mean()),
                                 median_trend=float(np.median(u[ok]))))
    out = pd.DataFrame(rows)
    out.to_csv(a.out_dir / "case_assessments.csv", index=False)
    print(out.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
