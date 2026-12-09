#!/bin/bash
#SBATCH --job-name=rq_branch
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=32
#SBATCH --time=48:00:00
#SBATCH -p general
#SBATCH -A r00132
#SBATCH -o rq_branch_%j.txt
#SBATCH -e rq_branch_%j.err

# Realistic-QBO (Plan A) branch ensembles: 4 workers per node, each claiming and running members
# from a manifest until none are left or the job's time is nearly up (exp/realistic_qbo/branch_members.py).
# Submit several of these to run more nodes; claims keep them from running the same member.
#   sbatch --export=ALL,RQ_MANIFEST=$GFDL_BASE/exp/realistic_qbo/rq_e2_manifest.csv run_rq_branches.sh
#   python exp/realistic_qbo/branch_members.py status <manifest>

source ~/.bashrc
conda activate isca_env
export GFDL_WORK=/N/scratch/pwstaten/isca_work_rq
EXPDIR=$GFDL_BASE/exp/realistic_qbo
MANIFEST=${RQ_MANIFEST:?set RQ_MANIFEST}

BUILD=$(ls -d $GFDL_WORK/codebase/*/build/isca 2>/dev/null | head -1)
if [ -n "${RQ_COMPILE:-}" ] || [ -z "$BUILD" ] || [ ! -e "$BUILD/isca.x" ] || [ ! -e "$BUILD/mppnccombine.x" ]; then
  echo "RQ build missing - compiling into $GFDL_WORK ..."
  python -c "from isca import IscaCodeBase, GFDL_BASE; IscaCodeBase.from_directory(GFDL_BASE).compile()" \
    || { echo "COMPILE FAILED - aborting"; exit 1; }
fi

python $EXPDIR/branch_members.py unclaim-stale
# stop starting new members 10 min before the SLURM limit
END=$(squeue -h -j $SLURM_JOB_ID -o %e)
UNTIL=$(( $(date -d "$END" +%s) - 600 ))

for w in 1 2 3 4; do
  srun -n1 --cpus-per-task=32 python $EXPDIR/branch_members.py worker $MANIFEST --until $UNTIL \
    > $GFDL_BASE/rq_branch_${SLURM_JOB_ID}_w${w}.log 2>&1 &
  sleep 5   # stagger first claims
done
wait
python $EXPDIR/branch_members.py status $MANIFEST
