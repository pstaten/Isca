#!/bin/bash
#SBATCH --job-name=rq_e0
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=32
#SBATCH --time=12:00:00
#SBATCH -p general
#SBATCH -A r00132
#SBATCH -o rq_e0_%j.txt
#SBATCH -e rq_e0_%j.err

# Realistic-QBO (Plan A) E0 benchmark: 4 variants (b, c 10 yr; a, d 5 yr) on one node (plans/egger_reichler_plan.md).
#   sbatch run_rq_e0.sh                                   # E0 proper
#   sbatch -p debug -t 1:00:00 --export=ALL,RQ_NSEG=2,RQ_TAG=_debug run_rq_e0.sh   # smoke test
# RQ experiments build and run in their OWN work tree so the aquaplanet build is never touched.

source ~/.bashrc
conda activate isca_env
export GFDL_WORK=/N/scratch/pwstaten/isca_work_rq
mkdir -p "$GFDL_WORK"
EXPDIR=$GFDL_BASE/exp/realistic_qbo
TAG=${RQ_TAG:-}
# RQ_VARIANTS picks which E0 scripts to run (default: the original four). e0b and e0d (raised sponge,
# no gwd) blow up in month 8 - see RQ_e0e.py.
VARIANTS=${RQ_VARIANTS:-a b c d}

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
for v in $VARIANTS; do
  e=rq_e0${v}${TAG}
  for rd in "$GFDL_DATA/$e"/run[0-9]*; do
    [ -d "$rd" ] || continue
    n=$(basename "$rd"); n=${n#run}
    [ -f "$GFDL_DATA/$e/restarts/res${n}.tar.gz" ] || rm -rf "$rd"
  done
done

for v in $VARIANTS; do
  srun -n1 --cpus-per-task=32 python $EXPDIR/RQ_e0${v}.py > $GFDL_BASE/rq_e0${v}${TAG}_${SLURM_JOB_ID}.log 2>&1 &
done
wait
