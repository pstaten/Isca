"""RQ E0a benchmark: climatological (C) QBO nudging, production sponge (5 yr). See rq_config.py."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from rq_config import make_experiment, run_segments  # noqa: E402

exp = make_experiment("rq_e0a", qbo="C", sponge="prod", cg_drag=False, daily=False, six_hourly=False)

if __name__ == "__main__":
    run_segments(exp, nseg_default=60)
