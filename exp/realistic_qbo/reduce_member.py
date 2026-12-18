"""Reduce one finished RQ branch member to a compact archive on /N/project, then delete its raw scratch output.

Archive layout ($RQ_ARCHIVE/<name>/, default /N/project/pfec_staten/isca_data/rq_branches/<name>/):
  daily_plev.nc    daily means Nov 1 - Jan 30 on PLEVS (hPa): ucomp vcomp temp height omega (+ ps, precipitation,
                   t_surf); float32, zlib. Below-ground values are extrapolated (u, v, omega constant from the
                   lowest model level; temp and height with a 6.5 K/km lapse rate); ps marks where that applies.
  monthly.nc       every 30-day atmos_monthly file of the member, concatenated (full production field set), zlib.
  res_nov01.tar.gz restart at Nov 1 (for the E3a "released" and late-start second-stage branches).
  input.nml, diag_table, git_hash_used.txt  from run0001.
  REDUCED          written last; its presence is what marks the member as complete.

Full-level pressure is reconstructed exactly as the model does it (press_and_geopot.F90, Simmons & Burridge):
  p_half = pk + bk*ps;  ln p_full(k) = ln p_half(k+1) - [1 - p_half(k) (ln p_half(k+1) - ln p_half(k)) / dp]
with the top level ln p_full(1) = ln p_half(2) - 1 when pk(1) = bk(1) = 0.

  python reduce_member.py <name> <start_month> [--keep-raw]
"""
import argparse
import glob
import os
import shutil
import tarfile
import time

import numpy as np
import xarray as xr

PLEVS = np.array([1000, 925, 850, 775, 700, 600, 500, 400, 300, 250, 200, 150, 100, 85, 70,
                  50, 40, 30, 20, 15, 10, 7, 5, 3, 2, 1], dtype=float)          # hPa, 26 levels
FIELDS3D = ["ucomp", "vcomp", "temp", "height", "omega"]
FIELDS2D = ["ps", "precipitation", "t_surf"]
NOV1 = 11              # month whose first day starts the kept daily window
RD, G, GAMMA = 287.04, 9.80665, 6.5e-3
ARCHIVE = os.environ.get("RQ_ARCHIVE", "/N/project/pfec_staten/isca_data/rq_branches")
ENC = {"zlib": True, "complevel": 1}


def p_full(ps, pk, bk):
    """(t, lat, lon) ps [Pa] -> (t, k, lat, lon) full-level pressure [Pa], Simmons & Burridge."""
    ph = pk[None, :, None, None] + bk[None, :, None, None] * ps[:, None]
    lph = np.log(np.where(ph > 0, ph, 1.0))
    a = 1.0 - ph[:, :-1] * (lph[:, 1:] - lph[:, :-1]) / (ph[:, 1:] - ph[:, :-1])
    lpf = lph[:, 1:] - a
    if pk[0] == 0.0 and bk[0] == 0.0:
        lpf[:, 0] = lph[:, 1] - 1.0
    return np.exp(lpf)


def to_plev(f, pf, plev_pa, name, tbot=None):
    """Interpolate (t,k,y,x) f linearly in ln p to plev_pa (pressure increases with k). tbot (t,y,x) =
    lowest-level temperature, needed to extrapolate height below ground."""
    lp, lt = np.log(pf), np.log(plev_pa)
    nk = pf.shape[1]
    out = np.empty((f.shape[0], len(plev_pa)) + f.shape[2:], np.float32)
    lbot, fbot = lp[:, -1], f[:, -1]
    for j, l in enumerate(lt):
        k = (lp < l).sum(axis=1).clip(1, nk - 1)[:, None]           # first level with p >= target
        l0, l1 = np.take_along_axis(lp, k - 1, 1)[:, 0], np.take_along_axis(lp, k, 1)[:, 0]
        f0, f1 = np.take_along_axis(f, k - 1, 1)[:, 0], np.take_along_axis(f, k, 1)[:, 0]
        w = np.clip((l - l0) / (l1 - l0), 0.0, 1.0)                  # clip: constant above the top level
        v = f0 + w * (f1 - f0)
        below = l > lbot
        if below.any():
            ratio = np.exp((l - lbot) * RD * GAMMA / G)              # (p / p_bot)^(R gamma / g) >= 1
            if name == "temp":
                v = np.where(below, fbot * ratio, v)
            elif name == "height":
                v = np.where(below, fbot - (tbot / GAMMA) * (ratio - 1.0), v)
            else:
                v = np.where(below, fbot, v)
        out[:, j] = v
    return out


def reduce_daily(name, start_month, rundirs, statics):
    """Daily files of the months Nov..Jan -> one pressure-level file."""
    pk, bk = statics
    first = NOV1 - start_month + 1                       # segment number of November (Aug start -> 4)
    parts = []
    for n in range(first, len(rundirs) + 1):
        with xr.open_dataset(os.path.join(rundirs[n - 1], "atmos_daily.nc"), decode_times=False) as d:
            pf = p_full(d.ps.values.astype(np.float64), pk, bk)
            tbot = d.temp.values[:, -1]
            ds = xr.Dataset(coords={"time": d.time, "plev": ("plev", PLEVS, {"units": "hPa", "positive": "down"}),
                                    "lat": d.lat, "lon": d.lon})
            for v in FIELDS3D:
                ds[v] = (("time", "plev", "lat", "lon"), to_plev(d[v].values, pf, PLEVS * 100.0, v, tbot), d[v].attrs)
            for v in FIELDS2D:
                ds[v] = d[v].astype(np.float32)
            parts.append(ds)
    out = xr.concat(parts, "time")
    out.attrs.update(member=name, note="daily means Nov 1-Jan 30 interpolated to pressure (reduce_member.py)")
    return out


def concat_monthly(rundirs):
    ds = [xr.open_dataset(os.path.join(r, "atmos_monthly.nc"), decode_times=False) for r in rundirs]
    static = [v for v in ds[0].data_vars if "time" not in ds[0][v].dims]
    out = xr.concat([d.drop_vars(static) for d in ds], "time", data_vars="minimal", coords="minimal")
    for v in static:
        out[v] = ds[0][v]
    out = out.load()
    for d in ds:
        d.close()
    return out


def write(ds, path):
    tmp = path + ".tmp"
    ds.to_netcdf(tmp, encoding={v: ENC for v in ds.data_vars})
    os.replace(tmp, path)


def reduce_member(name, start_month, keep_raw=False):
    data = os.path.join(os.environ["GFDL_DATA"], name)
    nseg = 13 - start_month + 1
    rundirs = [os.path.join(data, "run%04d" % n) for n in range(1, nseg + 1)]
    for r in rundirs:
        for f in ("atmos_monthly.nc", "atmos_daily.nc"):
            if not os.path.isfile(os.path.join(r, f)):
                raise FileNotFoundError(os.path.join(r, f))
    res_nov = os.path.join(data, "restarts", "res%04d.tar.gz" % (NOV1 - start_month))
    with tarfile.open(res_nov) as t:        # cheap integrity check before we rely on it
        t.getmembers()

    arc = os.path.join(ARCHIVE, name)
    os.makedirs(arc, exist_ok=True)
    t0 = time.time()
    mon = concat_monthly(rundirs)
    statics = (mon.pk.values.astype(np.float64), mon.bk.values.astype(np.float64))
    write(mon, os.path.join(arc, "monthly.nc"))
    daily = reduce_daily(name, start_month, rundirs, statics)
    assert daily.sizes["time"] == 90, daily.sizes
    write(daily, os.path.join(arc, "daily_plev.nc"))
    shutil.copy2(res_nov, os.path.join(arc, "res_nov01.tar.gz"))
    for f in ("input.nml", "diag_table", "git_hash_used.txt"):
        if os.path.isfile(os.path.join(rundirs[0], f)):
            shutil.copy2(os.path.join(rundirs[0], f), arc)
    # verify what we wrote reads back before deleting anything
    with xr.open_dataset(os.path.join(arc, "daily_plev.nc"), decode_times=False) as d:
        assert np.isfinite(d.ucomp.isel(time=-1).values).all()
    with xr.open_dataset(os.path.join(arc, "monthly.nc"), decode_times=False) as d:
        assert d.sizes["time"] == nseg
    with open(os.path.join(arc, "REDUCED"), "w") as f:
        f.write(f"{name} start_month={start_month} nseg={nseg} reduced {time.strftime('%Y-%m-%d %H:%M')} "
                f"in {time.time() - t0:.0f} s\n")
    if not keep_raw:
        shutil.rmtree(data)
        work = os.path.join(os.environ.get("GFDL_WORK", ""), "experiment", name)
        if os.environ.get("GFDL_WORK") and os.path.isdir(work):
            shutil.rmtree(work)
    return arc


def is_reduced(name):
    return os.path.isfile(os.path.join(ARCHIVE, name, "REDUCED"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("name"); ap.add_argument("start_month", type=int)
    ap.add_argument("--keep-raw", action="store_true")
    a = ap.parse_args()
    print(reduce_member(a.name, a.start_month, a.keep_raw))
