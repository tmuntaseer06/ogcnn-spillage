#!/usr/bin/env bash
# End-to-end: two SCF runs + spillage.  Run from inside this directory, in WSL/Linux.
# Usage:  bash run_all.sh [NPROC]      (default 12 = one MPI process per k-point pool)
set -euo pipefail
NP=${1:-12}
export OMP_NUM_THREADS=1
PW=${PW:-pw.x}
MPI=${MPI:-mpirun}
[ -f pseudo_nc/Bi_FR.upf ] || bash get_pseudos.sh

echo "[1/3] non-SOC SCF (scalar-relativistic) ..."
$MPI -np $NP $PW -npool $NP -in BaMg2Bi2.scf.nosoc.nc.in > nosoc_nc_BaMg2Bi2.out
grep -q "convergence has been achieved" nosoc_nc_BaMg2Bi2.out || { echo "non-SOC run did not converge"; exit 1; }
grep -E "number of k points|Kohn-Sham Wavefunctions|PWSCF.*WALL" nosoc_nc_BaMg2Bi2.out | tail -3

echo "[2/3] SOC SCF (fully-relativistic, noncolin + lspinorb) ..."
$MPI -np $NP $PW -npool $NP -in BaMg2Bi2.scf.soc.nc.in > soc_nc_BaMg2Bi2.out
grep -q "convergence has been achieved" soc_nc_BaMg2Bi2.out || { echo "SOC run did not converge"; exit 1; }
grep -E "number of k points|Kohn-Sham Wavefunctions|PWSCF.*WALL" soc_nc_BaMg2Bi2.out | tail -3

echo "[3/3] spillage ..."
SPILLAGE_NELEC=60 python3 compute_spillage.py \
    out_nosoc_nc_BaMg2Bi2/BaMg2Bi2_nosoc_nc.save \
    out_soc_nc_BaMg2Bi2/BaMg2Bi2_soc_nc.save | tee spillage_BaMg2Bi2.txt
