#!/bin/bash
#SBATCH --job-name=.35_0020        # create a short name for your job
#SBATCH --nodes=1                   # node count
#SBATCH --ntasks-per-node=1        # number of tasks per node
#SBATCH --cpus-per-task=1           # cpu-cores per task (>1 if multi-threaded tasks)
#SBATCH --mem-per-cpu=4G            # memory per cpu-core (4G is default)
#SBATCH --time=00:30:00             # total run time limit (HH:MM:SS)
#
# Input parameters
#
LEVEL=9.0;
ak=0.35;
Bo=20;
Re_wave=40000.;
DIRAC=0;
#
srun wave $LEVEL $ak $Bo $Re_wave $DIRAC > out.log 2>&1 
#
