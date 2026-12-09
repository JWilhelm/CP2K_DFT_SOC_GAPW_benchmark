#!/bin/bash
#SBATCH -N 1 --exclusive -t 01:00:00 -p normal -A hpc-prf-dyncrys --qos=nhr_high_normal --no-requeue
# all benchmark inputs, 4 at a time with 32 MPI ranks each; $1 = runtime tag
R=/scratch/hpc-prf-metdyn/eprop2d1_Jan/54_Claude/gw_p43_rpa_rirs_small_cell_full_kp
O=$R/0000_build_otus_gapw_zvector; L=$R/0000_build_otus_forces/libint_install
module load chem CP2K/2026.2-foss-2025b-cpu >/dev/null 2>&1
export LD_LIBRARY_PATH=$O/runtime_$1:$L/lib:$LD_LIBRARY_PATH OMP_NUM_THREADS=1
export CP2K_DATA_DIR=$O/source/data
n=0
for f in ../inputs_soc_off_on/*.inp; do
  inp=$(basename $f .inp)
  ( mkdir -p $inp && cd $inp && cp ../../inputs_soc_off_on/$inp.inp . && s=$SECONDS && srun --exact -n 32 -c 1 --mem=60G $O/runtime_$1/cp2k.psmp -i $inp.inp > $inp.out 2> $inp.err; echo "WALL $((SECONDS-s)) s" >> $inp.err ) &
  n=$((n+1)); [ $((n % 4)) -eq 0 ] && wait
done
wait
