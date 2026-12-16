#!/usr/bin/env bash
source /usr/lib/openfoam/openfoam2412/etc/bashrc || true
set -e

SRC_CASE="rectChannel_particles"
BENCH_CASE="rectChannel_gpu_bench"
SOLVER="$HOME/Документы/OPENSOURCE_PROJ/cudaParticles/build/solver/neoPimpleFoam_particles"
NP_LIST="1000 10000 50000 100000"

rm -rf "$BENCH_CASE"
cp -r "$SRC_CASE" "$BENCH_CASE"
cd "$BENCH_CASE"
rm -rf [1-9]* 0.[0-9]* particles_*.vtu *.png *.pvd postProcessing processor* log.*

# Отключаем запись полей и VTU на диск
sed -i -E 's/(writeInterval\s+)[0-9.eE+-]+;/\199999;/' system/controlDict

echo ">>> Running CUDA/Kokkos solver (neoPimpleFoam_particles, no disk I/O)..."
printf "%-10s | %-16s | %-16s\n" "N_p" "Wall GPU (s)" "ExecTime GPU (s)"
printf -- "-------------------------------------------------\n"

for NP in $NP_LIST; do
    # Обновляем число частиц в constant/particleProperties
    sed -i -E "s/((nParticles|numberOfParticles)\s+)[0-9]+;/\1${NP};/" constant/particleProperties

    T_START=$(date +%s.%N)
    "$SOLVER" -case . -executor_fluid GPU -executor_particles GPU > "log.gpu_${NP}" 2>&1
    T_END=$(date +%s.%N)

    T_WALL=$(awk -v s="$T_START" -v e="$T_END" 'BEGIN {printf "%.3f", e - s}')
    T_EXEC=$(grep "ExecutionTime" "log.gpu_${NP}" | tail -n 1 | awk '{print $3}')
    T_EXEC=${T_EXEC:-"N/A"}

    printf "%-10s | %-16s | %-16s\n" "$NP" "$T_WALL" "$T_EXEC"
done
