#!/bin/bash
# timing.sh: two preconditioners (MAX_SCF 1, two outer steps) on 16 cores, binaries alternating, three times per node
W=$PWD; H=$(hostname -s); source ../86_cosx_in_cp2k/env.sh; export OMP_NUM_THREADS=16 OMP_PROC_BIND=close OMP_PLACES=cores
for i in 1 2 3; do for v in master pr; do d=timing4/${v}_${H}_$i; mkdir -p $d; (cd $d; sed 's/MAX_SCF 4$/MAX_SCF 1/' $W/dump/32_admm-dzp_4c5.inp > in.inp; LD_LIBRARY_PATH=$W/runtime_$v:$LD_LIBRARY_PATH CP2K_DATA_DIR=$W/runtime_$v/data nice mpirun -np 1 --bind-to none $W/runtime_$v/cp2k.psmp -i in.inp -o out > err 2>&1 < /dev/null); done; done; touch timing4/done_$H
