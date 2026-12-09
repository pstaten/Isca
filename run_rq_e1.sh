#!/bin/bash
#SBATCH --job-name=rq_e1
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=32
#SBATCH --time=48:00:00
#SBATCH -p general
#SBATCH -A r00132
#SBATCH -o rq_e1_%j.txt
#SBATCH -e rq_e1_%j.err

# Realistic-QBO (Plan A) E1: 4 control members x 27 yr on one node (plans/egger_reichler_plan.md).
# A 48 h job will not finish 27 yr; resubmit - completed segments are skipped and runs resume.
#   sbatch run_rq_e1.sh
#   sbatch -p debug -t 1:00:00 --export=ALL,RQ_NSEG=2,RQ_TAG=_debug run_rq_e1.sh   # smoke test


source ~/.bashrc
conda activate isca_env
export GFDL_WORK=/N/scratch/pwstaten/isca_work_rq
mkdir -p "$GFDL_WORK"
EXPDIR=$GFDL_BASE/exp/realistic_qbo
TAG=${RQ_TAG:-}

# RQ_COMPILE=1 forces an (incremental) recompile after a source change.
# Compile once, before srun (self-heals a scratch-purged build; never inside the exp scripts).
BUILD=$(ls -d $GFDL_WORK/codebase/*/build/isca 2>/dev/null | head -1)
if [ -n "${RQ_COMPILE:-}" ] || [ -z "$BUILD" ] || [ ! -e "$BUILD/isca.x" ] || [ ! -e "$BUILD/mppnccombine.x" ]; then
  echo "RQ build missing - compiling into $GFDL_WORK ..."
  python -c "from isca import IscaCodeBase, GFDL_BASE; IscaCodeBase.from_directory(GFDL_BASE).compile()" \
    || { echo "COMPILE FAILED - aborting"; exit 1; }
else
  echo "RQ build present ($BUILD) - skipping compile"
fi

# Remove poison run dirs (run{N} without res{N}) left by a kill mid-combine, for these exps only.
for m in 1 2 3 4; do
  e=rq_e1_m${m}${TAG}
  for rd in "$GFDL_DATA/$e"/run[0-9]*; do
    [ -d "$rd" ] || continue
    n=$(basename "$rd"); n=${n#run}
    [ -f "$GFDL_DATA/$e/restarts/res${n}.tar.gz" ] || rm -rf "$rd"
  done
done

for m in 1 2 3 4; do
  srun -n1 --cpus-per-task=32 python $EXPDIR/RQ_e1.py $m > $GFDL_BASE/rq_e1_m${m}${TAG}_${SLURM_JOB_ID}.log 2>&1 &
done
wait
