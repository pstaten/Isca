"""RQ E1: control runs and initial-state library for the branch ensembles (plans/egger_reichler_plan.md).

E1_MEMBERS independent controls, each E1_YEARS long, with frozen climatological (C) QBO nudging and
the E1_SETTINGS chosen from E0. A restart is written every 30 days; the branch ensembles start from
them (see branch_members.py). Members differ only in initial_sphum (+k %), which is enough to
decorrelate them within days; the first E1_DISCARD years are spin-up. Daily-mean ucomp
(atmos_daily_u) is written for SSW statistics.

  python RQ_e1.py <member>        # member = 1..E1_MEMBERS (run_rq_e1.sh runs all of them on one node)
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from rq_config import E1_MEMBERS, E1_SETTINGS, E1_YEARS, e1_name, make_experiment, run_segments  # noqa: E402

member = int(sys.argv[1])
assert 1 <= member <= E1_MEMBERS, member
exp = make_experiment(e1_name(member), qbo="C", daily=False, six_hourly=False, daily_u=True,
                      **E1_SETTINGS)
exp.namelist["spectral_dynamics_nml"]["initial_sphum"] = [2.0e-6 * (1.0 + 0.01 * (member - 1))]

if __name__ == "__main__":
    run_segments(exp, nseg_default=12 * E1_YEARS)
