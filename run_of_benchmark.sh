#!/usr/bin/env bash
set -e

source /usr/lib/openfoam/openfoam2412/etc/bashrc || true

SRC_CASE="rectChannel_particles"
BENCH_CASE="rectChannel_of_bench"
# Подставьте сюда нужные числа частиц из отчёта:
NP_LIST="1000 10000 50000 100000"

rm -rf "$BENCH_CASE"
cp -r "$SRC_CASE" "$BENCH_CASE"
cd "$BENCH_CASE"
rm -rf [1-9]* 0.[0-9]* particles_*.vtu *.png *.pvd postProcessing processor* log.*

# 1. Отключаем промежуточную запись на диск, чтобы мерить чистый расчёт
sed -i -E 's/(writeInterval\s+)[0-9.eE+-]+;/\199999;/' system/controlDict

# 2. Добавляем rho в transportProperties (требуется для icoUncoupledKinematicParcelFoam)
if ! grep -qE '^\s*rhoInf\b' constant/transportProperties; then
    echo -e "\nrhoInf          [1 -3 0 0 0 0 0] 1000;" >> constant/transportProperties
fi

# 3. Задаём гравитацию
cat << 'EOG' > constant/g
FoamFile
{
    version     2.0;
    format      ascii;
    class       uniformDimensionedVectorField;
    location    "constant";
    object      g;
}
dimensions      [0 1 -2 0 0 0 0];
value           (0 -9.81 0);
EOG

# 4. Настраиваем облако частиц (аналог neoPimpleFoam_particles)
cat << 'EOK' > constant/kinematicCloudProperties
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    location    "constant";
    object      kinematicCloudProperties;
}

solution
{
    active          true;
    coupled         false;
    transient       yes;
    cellValueSourceCorrection off;
    maxCo           0.5;

    interpolationSchemes
    {
        rho         cell;
        U           cell;
        mu          cell;
    }

    integrationSchemes
    {
        U           analytical;
    }

    sourceTerms
    {
        schemes
        {
            U       semiImplicit 1;
        }
    }
}

constantProperties
{
    parcelTypeId    1;
    rhoMin          1e-15;
    rho0            2500;
    minParcelMass   1e-15;
    youngsModulus   1e9;
    poissonsRatio   0.35;
}

subModels
{
    particleForces
    {
        sphereDrag;
        gravity;
    }

    injectionModels
    {
        model1
        {
            type            manualInjection;
            massTotal       0;
            parcelBasisType fixed;
            nParticle       1;
            SOI             0;
            positionsFile   "kinematicCloudPositions";
            U0              (0 0 0);
            sizeDistribution
            {
                type        fixedValue;
                fixedValueDistribution
                {
                    value   1e-4;
                }
            }
        }
    }

    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs
    {
        type            rebound; // или escape для свободного выхода
        e               0.9;
        mu              0;
    }

    heatTransferModel none;
    surfaceFilmModel none;
    collisionModel none;
    stochasticCollisionModel none;
    radiation off;
}
EOK

echo ">>> [1/2] Running classic OpenFOAM fluid solver (pimpleFoam)..."
pimpleFoam > log.pimple 2>&1
T_FLUID=$(grep "ExecutionTime" log.pimple | tail -n 1 | awk '{print $3}')
echo "Fluid ExecutionTime = ${T_FLUID} s"

echo ""
echo ">>> [2/2] Running classic OpenFOAM particle solver (icoUncoupledKinematicParcelFoam)..."
printf "%-10s | %-14s | %-16s | %-14s\n" "N_p" "Fluid CPU (s)" "Particles CPU (s)" "Total CPU (s)"
printf -- "---------------------------------------------------------------\n"

for NP in $NP_LIST; do
    # Генерируем NP начальных координат внутри сетки
    python3 - "$NP" << 'EOP'
import sys, numpy as np

N = int(sys.argv[1])
with open("constant/polyMesh/points") as f:
    lines = [l.strip() for l in f if l.strip().startswith("(") and l.strip().endswith(")")]
pts = np.array([[float(x) for x in l.strip("()").split()] for l in lines])
mins, maxs = pts.min(axis=0), pts.max(axis=0)

rng = np.random.default_rng(42)
pos = rng.uniform(mins + 1e-6, maxs - 1e-6, size=(N, 3))

with open("constant/kinematicCloudPositions", "w") as out:
    out.write(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       vectorField;
    location    "constant";
    object      kinematicCloudPositions;
}}
{N}
(
""")
    for x, y, z in pos:
        out.write(f"({x:.8g} {y:.8g} {z:.8g})\n")
    out.write(")\n")
EOP

    icoUncoupledKinematicParcelFoam > "log.parcels_${NP}" 2>&1
    T_PART=$(grep "ExecutionTime" "log.parcels_${NP}" | tail -n 1 | awk '{print $3}')
    T_TOT=$(awk -v a="$T_FLUID" -v b="$T_PART" 'BEGIN {printf "%.3f", a + b}')
    printf "%-10s | %-14s | %-16s | %-14s\n" "$NP" "$T_FLUID" "$T_PART" "$T_TOT"
done
