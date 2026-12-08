"""Per-recipe GRACE trends of the North China Plain before and after January
2020 across the 1,920-recipe design space. The trends after 2020 are the GRACE
side of tier_a_well_ncp.py, which imports this module; it has no command line.

Windows: 2005-01 to 2019-12 and 2020-01 to 2024-12. A recipe is eligible with at
least 60 valid months in each window. Estimators: E1, ordinary least squares with
an intercept, a slope and annual and semi-annual harmonics; E3, E1 plus an offset
for the GRACE-FO months when a window spans both missions.

Time coordinate: each Level-2 solution's mid-epoch,
1970 + days since 1970-01-01 / 365.25 at `Month.time_mid`, specific to centre
and truncation and recovered from the archive file names. The pipeline applies
GIA at these epochs.

Inputs: per-aquifer monthly series `monthly_<centre>.npz` (from
`tier_a_window_trends.py --emit-monthly`, not distributed), the monthly
GLDAS-Noah and ERA5-Land auxiliary series and the 276-aquifer cell masks.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import config as cfg

REPO = cfg.REPO_ROOT
CENTRES = ("csr", "jpl", "gfz")
UNITS = ("Central Alluvial-Laucustrine Plain (North China Plain)",
         "Central Littoral Plain (North China Plain)",
         "Northcentral Piedmont Plain (North China Plain)",
         "Yellow River Alluvial Plain (North China Plain)")
UNION = "North China Plain union (4 units)"
REPS = ("TWS", "GWS_GLDAS", "GWS_ERA5")
MIN_MONTHS = 60
GFO_FIRST = 2018 * 12 + 5          # June 2018, as year*12 + month-1


def ym(s: str) -> int:
    y, m = s.split("-")
    return int(y) * 12 + int(m) - 1


# Before window, after window and first month of the after window, inclusive.
WINDOWS_2020 = ((ym("2005-01"), ym("2019-12")), (ym("2020-01"), ym("2024-12")), ym("2020-01"))


# DATA ######################################################################

def load(npz_dir: Path, aux_dir: Path, masks_csv: Path):
    """Return recipes (1,920 rows), month keys, time, union cell weights and a
    dict unit -> {rep: (1920, n_t) float64 array}."""
    z = {c: np.load(npz_dir / f"monthly_{c}.npz", allow_pickle=True) for c in CENTRES}
    dates = pd.to_datetime(z["csr"]["dates_jd"], unit="D", origin="1970-01-01")
    for c in CENTRES:
        assert np.array_equal(z[c]["dates_jd"], z["csr"]["dates_jd"])
    t = 1970.0 + np.asarray(z["csr"]["dates_jd"], float) / 365.25
    mk = np.array([d.year * 12 + d.month - 1 for d in dates])
    recipes = pd.concat([pd.DataFrame(z[c]["recipe_keys"], columns=list(z[c]["recipe_cols"]))
                         .assign(centre=c.upper()) for c in CENTRES], ignore_index=True)
    recipes["truncation"] = recipes["truncation"].astype(int)

    from .io_shm import enumerate_months
    allm = tuple((int(k) // 12, int(k) % 12 + 1) for k in mk)
    t_epoch = np.full((len(recipes), len(mk)), np.nan)
    for (c, tr), g in recipes.groupby(["centre", "truncation"]):
        key = {m.year * 12 + m.month - 1:
               1970.0 + (m.time_mid - np.datetime64("1970-01-01")) / np.timedelta64(1, "D") / 365.25
               for m in enumerate_months(c, int(tr), months=allm)}
        t_epoch[g.index.to_numpy()] = np.array([key.get(int(k), np.nan) for k in mk])

    masks = pd.read_csv(masks_csv)
    cells = masks[masks.Study_area.isin(UNITS)]
    weights = cells.groupby("Study_area").size().reindex(UNITS).to_numpy(float)

    tws = {}
    for u in UNITS:
        rows = []
        for c in CENTRES:
            sa = [str(s) for s in z[c]["study_area"]]
            rows.append(z[c]["series"][sa.index(u)].astype(np.float64))
        tws[u] = np.vstack(rows)
    tws[UNION] = sum(w * tws[u] for w, u in zip(weights, UNITS)) / weights.sum()

    aux = {}
    for name, f in (("GWS_GLDAS", "gws_aux_gldas_monthly.csv"),
                    ("GWS_ERA5", "gws_aux_era5land_monthly.csv")):
        a = pd.read_csv(aux_dir / f)
        a = a[a.Study_area.isin(UNITS)]
        a["mk"] = a["month"].map(ym)
        wide = a.pivot(index="mk", columns="Study_area", values="aux_cm").reindex(mk)
        s = {u: wide[u].to_numpy(float) for u in UNITS}
        s[UNION] = sum(w * s[u] for w, u in zip(weights, UNITS)) / weights.sum()
        aux[name] = s

    data = {}
    for u in list(UNITS) + [UNION]:
        data[u] = {"TWS": tws[u]}
        for name in ("GWS_GLDAS", "GWS_ERA5"):
            data[u][name] = tws[u] - aux[name][u][None, :]
    valid = np.isfinite(data[UNION]["TWS"])
    assert np.isfinite(t_epoch[valid]).all(), "a valid month lacks its solution epoch"
    return recipes, mk, t, t_epoch, weights, cells, data


# ESTIMATORS ################################################################

def harmonics(t):
    w = 2 * np.pi * t
    return np.column_stack([np.sin(w), np.cos(w), np.sin(2 * w), np.cos(2 * w)])


def window_design(t, m, est):
    """Design for one window: X and the slope column index. The GRACE-FO
    indicator of E3 is omitted when the window holds a single mission."""
    tc = t - t.mean()
    cols = [np.ones_like(t), tc]
    cols += list(harmonics(t).T)
    if est == "E3":
        g = (m >= GFO_FIRST).astype(float)
        if 0 < g.sum() < len(g):
            cols.append(g)
    return np.column_stack(cols), 1


def fit_group(Y, X, j):
    """OLS slopes (column j) for rows of Y on design X; NaN if rank-deficient."""
    if np.linalg.matrix_rank(X) < X.shape[1]:
        return np.full(Y.shape[0], np.nan), False
    coef, *_ = np.linalg.lstsq(X, Y.T, rcond=None)
    return coef[j], True


def estimate(Y, valid, t, mk, brk, est, support):
    """Per-recipe trend before, trend after, their difference, eligibility and
    number of months in each window. `support`: "common" fits every recipe on the
    months valid in all recipes, "native" on its own valid months."""
    (b0, b1), (a0, a1), _ = brk
    in_b = (mk >= b0) & (mk <= b1)
    in_a = (mk >= a0) & (mk <= a1)
    n_rec = Y.shape[0]
    if support == "common":
        allv = valid.all(axis=0)
        masks = np.broadcast_to(allv, valid.shape)
    else:
        masks = valid
    beta_b = np.full(n_rec, np.nan); beta_a = np.full(n_rec, np.nan)
    dbeta = np.full(n_rec, np.nan); elig = np.zeros(n_rec, bool)
    nb = (masks & in_b).sum(1); na = (masks & in_a).sum(1)
    T2 = t if np.ndim(t) == 2 else np.broadcast_to(t, (n_rec, len(t)))
    _, tblk = np.unique(np.nan_to_num(T2, nan=-1.0), axis=0, return_inverse=True)
    _, mgrp = np.unique(np.packbits(masks, axis=1), axis=0, return_inverse=True)
    grp = np.ravel(mgrp) * (int(np.max(tblk)) + 1) + np.ravel(tblk)
    for g in np.unique(grp):
        r = np.where(grp == g)[0]
        mrow = masks[r[0]]
        trow = T2[r[0]]
        sb, sa = mrow & in_b, mrow & in_a
        if sb.sum() < MIN_MONTHS or sa.sum() < MIN_MONTHS:
            continue
        Xb, j = window_design(trow[sb], mk[sb], est)
        Xa, _ = window_design(trow[sa], mk[sa], est)
        sb_, okb = fit_group(Y[r][:, sb], Xb, j)
        sa_, oka = fit_group(Y[r][:, sa], Xa, j)
        if not (okb and oka):
            continue
        beta_b[r], beta_a[r] = sb_, sa_
        elig[r] = True
    dbeta = beta_a - beta_b
    return beta_b, beta_a, dbeta, elig, nb, na
