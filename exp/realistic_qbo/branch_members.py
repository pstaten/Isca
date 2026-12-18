"""RQ branch ensembles (E2 and later): member manifest, status, and a worker that runs members.

Each member restarts from an E1 control restart (rq_config.e1_restart) on day 1 of its start month,
switches the QBO nudging target to its arm's table (W / E / C, frozen single-column), and runs
30-day segments to Jan 30 of the following year with daily output. As soon as a member finishes it is
reduced (reduce_member.py: daily Nov 1-Jan 30 on pressure levels + all monthly files + the Nov 1 restart,
archived to $RQ_ARCHIVE on /N/project) and its raw scratch output is deleted.

The manifest (CSV) is static: one row per member. Status is read from the filesystem, not written
back, so concurrent workers never race on the CSV. A member is
  done     if its archive has the REDUCED marker (reduce_member.is_reduced),
  (a member whose run finished - res{nseg} exists - but is not yet reduced is reduced by the next worker)
  claimed  if $GFDL_DATA/rq_claims/<name> exists (holds the SLURM job id of the worker),
  pending  otherwise.

  python branch_members.py manifest rq_e2_manifest.csv          # E2: W/E/C x Aug 1, Sep 1 starts
  python branch_members.py status rq_e2_manifest.csv
  python branch_members.py unclaim-stale                         # drop claims of jobs no longer queued
  python branch_members.py worker rq_e2_manifest.csv --until <epoch seconds>
  python branch_members.py run rq_e2_manifest.csv <name>         # one member (run + reduce), in the foreground
  python branch_members.py run rq_e2_manifest.csv <name> --keep-raw   # same, but keep the raw scratch output
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from rq_config import (E1_DISCARD, E1_MEMBERS, E1_SETTINGS, E1_YEARS, NCORES,  # noqa: E402
                       branch_segment, e1_restart, make_experiment)
from reduce_member import is_reduced  # noqa: E402

# isca_env's xarray has only the scipy backend (no NetCDF4/compression), so the reduction runs in the
# analysis env (qbo_sai). Cray modules set PYTHONPATH, which must be cleared for that env.
REDUCE_PYTHON = os.environ.get("RQ_REDUCE_PYTHON", "/N/slate/pwstaten/conda_envs/qbo_sai/bin/python")


def reduce_member(name, start_month, keep_raw=False):
    cmd = [REDUCE_PYTHON, os.path.join(os.path.dirname(os.path.realpath(__file__)), "reduce_member.py"),
           name, str(start_month)] + (["--keep-raw"] if keep_raw else [])
    subprocess.run(cmd, check=True, env={**os.environ, "PYTHONPATH": ""})

FIELDS = ["name", "arm", "ctrl_member", "ctrl_year", "start_month", "res_segment", "nseg", "qbo_scale"]
END_MONTH = 13          # last month run = next January (Aug start -> 6 segments, Aug..Jan)
FROZEN_ARMS = {"W", "E", "C", "Wsym", "Esym"}


def data(*p):
    return os.path.join(os.environ["GFDL_DATA"], *p)


def claim_dir():
    d = data("rq_claims")
    os.makedirs(d, exist_ok=True)
    return d


# ------------------------------------------------------------------ manifest
def member_name(arm, ctrl_member, year, month, prefix="rq_e2"):
    return f"{prefix}_{arm.lower()}_m{ctrl_member}_y{year:02d}_{month:02d}"


def make_manifest(path, arms=("W", "E", "C"), months=(8, 9), prefix="rq_e2", qbo_scale=1.0):
    rows = []
    for m in range(1, E1_MEMBERS + 1):
        # a branch needs only the E1 restart at its start date, so every post-discard year is usable
        for y in range(E1_DISCARD + 1, E1_YEARS + 1):
            for mon in months:
                for arm in arms:
                    rows.append({"name": member_name(arm, m, y, mon, prefix), "arm": arm, "ctrl_member": m,
                                 "ctrl_year": y, "start_month": mon, "res_segment": branch_segment(y, mon),
                                 "nseg": END_MONTH - mon + 1, "qbo_scale": qbo_scale})
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} members -> {path}")


def read_manifest(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k in ("ctrl_member", "ctrl_year", "start_month", "res_segment", "nseg"):
            r[k] = int(r[k])
        r["qbo_scale"] = float(r["qbo_scale"])
    return rows


# ------------------------------------------------------------------ status / claims
def is_done(r):
    return is_reduced(r["name"])


def is_run(r):
    """Model integration finished (raw output present, possibly not yet reduced)."""
    return os.path.isfile(data(r["name"], "restarts", "res%04d.tar.gz" % r["nseg"]))


def is_ready(r):
    return os.path.isfile(e1_restart(r["ctrl_member"], r["res_segment"]))


def claim(r):
    """Atomic claim (O_EXCL create); returns True if this worker got the member."""
    try:
        fd = os.open(os.path.join(claim_dir(), r["name"]), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    os.write(fd, os.environ.get("SLURM_JOB_ID", "interactive").encode())
    os.close(fd)
    return True


def release(r):
    try:
        os.remove(os.path.join(claim_dir(), r["name"]))
    except FileNotFoundError:
        pass


def unclaim_stale():
    queued = set(subprocess.run(["squeue", "-h", "-u", os.environ["USER"], "-o", "%i"],
                                capture_output=True, text=True, check=True).stdout.split())
    n = 0
    for f in os.listdir(claim_dir()):
        p = os.path.join(claim_dir(), f)
        if open(p).read().strip() not in queued:
            os.remove(p)
            n += 1
    print(f"removed {n} stale claims")


def status(rows):
    claimed = set(os.listdir(claim_dir()))
    done = sum(is_done(r) for r in rows)
    unred = sum((not is_done(r)) and is_run(r) for r in rows)
    run = sum((not is_done(r)) and r["name"] in claimed for r in rows)
    ready = sum((not is_done(r)) and r["name"] not in claimed and is_ready(r) for r in rows)
    print(f"{len(rows)} members: {done} done (reduced), {unred} run but not reduced, {run} claimed, {ready} pending+ready, "
          f"{len(rows) - done - run - ready} waiting for E1 restarts")


# ------------------------------------------------------------------ running
def clear_poison(name):
    """Remove run{N} dirs without a matching res{N} (killed mid-combine) so resume re-runs them."""
    d = data(name)
    if not os.path.isdir(d):
        return
    for rd in os.listdir(d):
        if rd.startswith("run") and rd[3:].isdigit():
            if not os.path.isfile(os.path.join(d, "restarts", "res%s.tar.gz" % rd[3:])):
                shutil.rmtree(os.path.join(d, rd))


def run_member(r, keep_raw=False):
    if r["arm"] not in FROZEN_ARMS:
        raise NotImplementedError(f"arm {r['arm']}: transient (Wtr/Etr) tables not built yet")
    if not is_run(r):
        integrate(r)
    reduce_member(r["name"], r["start_month"], keep_raw=keep_raw)


def integrate(r):
    clear_poison(r["name"])
    exp = make_experiment(r["name"], qbo=r["arm"], qbo_scale=r["qbo_scale"], daily=True, **E1_SETTINGS)
    exp.clear_rundir()
    exp.run(1, restart_file=e1_restart(r["ctrl_member"], r["res_segment"]), use_restart=True, num_cores=NCORES)
    for i in range(2, r["nseg"] + 1):
        exp.run(i, num_cores=NCORES)
    if not is_run(r):
        raise RuntimeError(f"{r['name']}: finished without res{r['nseg']:04d}")


def worker(rows, until, per_member_s):
    """Claim and run pending, ready members until none remain or the next one would overrun `until`."""
    for r in rows:
        if time.time() + per_member_s > until:
            print("time budget reached")
            return
        if is_done(r) or not is_ready(r) or not claim(r):
            continue
        t0 = time.time()
        try:
            run_member(r)
            print(f"{r['name']} done in {(time.time() - t0) / 60:.1f} min", flush=True)
        except Exception as e:   # leave the member pending for the next job; keep going
            print(f"{r['name']} FAILED: {e!r}", flush=True)
        finally:
            release(r)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("manifest"); p.add_argument("path")
    p.add_argument("--arms", nargs="+", default=["W", "E", "C"])
    p.add_argument("--months", nargs="+", type=int, default=[8, 9])
    p.add_argument("--prefix", default="rq_e2"); p.add_argument("--qbo-scale", type=float, default=1.0)
    p = sub.add_parser("status"); p.add_argument("path")
    sub.add_parser("unclaim-stale")
    p = sub.add_parser("worker"); p.add_argument("path"); p.add_argument("--until", type=float, required=True)
    p.add_argument("--per-member-min", type=float, default=90.0, help="don't start a member with less time left")
    p = sub.add_parser("run"); p.add_argument("path"); p.add_argument("name")
    p.add_argument("--keep-raw", action="store_true")
    a = ap.parse_args()

    if a.cmd == "manifest":
        make_manifest(a.path, a.arms, a.months, a.prefix, a.qbo_scale)
    elif a.cmd == "status":
        status(read_manifest(a.path))
    elif a.cmd == "unclaim-stale":
        unclaim_stale()
    elif a.cmd == "worker":
        worker(read_manifest(a.path), a.until, 60 * a.per_member_min)
    elif a.cmd == "run":
        (r,) = [r for r in read_manifest(a.path) if r["name"] == a.name]
        run_member(r, keep_raw=a.keep_raw)


if __name__ == "__main__":
    main()
