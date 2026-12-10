"""RQ E0e benchmark: climatological (C) QBO nudging, raised sponge + extratropical gwd, daily + 6h output
(5 yr). Replaces E0d, which used the raised sponge WITHOUT gwd: the SH winter vortex ran away (~150 m/s,
152 K at 1 hPa in July) and the model stopped in month 8. Same physics as E0c, so this also measures the
output volume and the cost of the daily/6-hourly files. See rq_config.py."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from rq_config import make_experiment, run_segments  # noqa: E402

exp = make_experiment("rq_e0e", qbo="C", sponge="raised", cg_drag=True, daily=True, six_hourly=True)

if __name__ == "__main__":
    run_segments(exp, nseg_default=60)
