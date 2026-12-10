"""UNSTABLE (blew up in month 8, job 9414939: SH vortex runaway without gwd). RQ E0d benchmark: climatological (C) QBO nudging, raised sponge daily 6h output (5 yr). See rq_config.py."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from rq_config import make_experiment, run_segments  # noqa: E402

exp = make_experiment("rq_e0d", qbo="C", sponge="raised", cg_drag=False, daily=True, six_hourly=True)

if __name__ == "__main__":
    run_segments(exp, nseg_default=60)
