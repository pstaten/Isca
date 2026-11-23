#!/usr/bin/env python3
"""Frozen-phase QBO nudging targets for the realistic-QBO (RQ) ensembles (Plan A).

Reads the FU-Berlin radiosonde QBO series (same parser as build_canonical_qbo.py) and writes
single-column tables in the do_tab_qbo format (ntime = 1, so fake_qbo holds the profile fixed):

  input/qbo_rq_C.txt     climatology: full-record time-mean wind profile, 70-10 hPa
  input/qbo_rq_W.txt     C + mean Oct-Nov anomaly profile of QBO-West years
  input/qbo_rq_E.txt     C + mean Oct-Nov anomaly profile of QBO-East years
  input/qbo_rq_Wsym.txt  / qbo_rq_Esym.txt: the W/E anomalies rescaled so |u70 - u70_C| is
                         equal for W and E (removes the observed E/W amplitude asymmetry,
                         for linearity checks)

West/East years: the Oct-Nov mean 70-hPa anomaly (departure from the calendar-month
climatology) beyond +/- THRESH standard deviations, the Egger & Reichler (2026) index.
These are FULL winds (not anomalies), so C nudges toward the observed easterly mean, not u -> 0.

Usage: build_rq_qbo_tables.py [input/qbo_fub.dat]
"""
import os
import sys

import numpy as np

from build_canonical_qbo import LEVS, parse_fub

THRESH = 0.5
OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "input")


def write_table(path, prof, comment):
    with open(path, "w") as f:
        f.write(f"# {comment}\n")
        f.write("# built by build_rq_qbo_tables.py from the FU-Berlin QBO series; full wind (m/s)\n")
        f.write(f"{len(LEVS)} 1\n")
        f.write(" ".join(f"{p:g}" for p in LEVS) + "\n")
        for u in prof:
            f.write(f"{u:8.2f}\n")


def main():
    U, moy, t0, _ = parse_fub(sys.argv[1] if len(sys.argv) > 1 else os.path.join(OUTDIR, "qbo_fub.dat"))
    ok = ~np.isnan(U).any(axis=1)
    clim_mean = np.nanmean(U[ok], axis=0)
    mclim = np.array([np.nanmean(U[ok & (moy == m)], axis=0) for m in range(1, 13)])
    anom = U - mclim[moy - 1]

    years = t0[0] + (np.arange(len(U)) + t0[1] - 1) // 12
    on_years, on_anom = [], []
    for y in np.unique(years):
        sel = (years == y) & np.isin(moy, [10, 11]) & ok
        if sel.sum() == 2:
            on_years.append(y)
            on_anom.append(anom[sel].mean(axis=0))
    on_years, on_anom = np.array(on_years), np.array(on_anom)
    idx = on_anom[:, 0] / on_anom[:, 0].std()
    w, e = idx > THRESH, idx < -THRESH
    aw, ae = on_anom[w].mean(axis=0), on_anom[e].mean(axis=0)

    target = 0.5 * (abs(aw[0]) + abs(ae[0]))
    aws, aes = aw * target / abs(aw[0]), ae * target / abs(ae[0])

    print(f"ON years {on_years[0]}-{on_years[-1]}: {len(on_years)}; West {w.sum()}, East {e.sum()} "
          f"(|index| > {THRESH} sigma); 70-hPa ON anomaly sd = {on_anom[:, 0].std():.2f} m/s")
    print("level (hPa):  " + " ".join(f"{p:7g}" for p in LEVS))
    for name, prof in [("C", clim_mean), ("W", clim_mean + aw), ("E", clim_mean + ae),
                       ("Wsym", clim_mean + aws), ("Esym", clim_mean + aes)]:
        print(f"{name:>5} (m/s):   " + " ".join(f"{u:7.2f}" for u in prof))
        write_table(os.path.join(OUTDIR, f"qbo_rq_{name}.txt"), prof,
                    f"RQ frozen QBO target '{name}': "
                    + {"C": "FUB time-mean profile",
                       "W": f"C + Oct-Nov anomaly composite, {w.sum()} West years",
                       "E": f"C + Oct-Nov anomaly composite, {e.sum()} East years",
                       "Wsym": f"C + West composite rescaled to |du70| = {target:.2f} m/s",
                       "Esym": f"C + East composite rescaled to |du70| = {target:.2f} m/s"}[name])


if __name__ == "__main__":
    main()
