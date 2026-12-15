# Three-dimensional flow past a cylinder with incompressibleVoF

This OpenFOAM 14 case uses `snappyHexMesh` to mesh a cylinder in a water–air
channel and `incompressibleVoF` to solve the flow with adaptive mesh
refinement (AMR).

## Reference study

Patel, K., Sun, J., Yang, Z., and Zhu, X. (2025). “Coupled liquid–gas flow
over a submerged cylinder: interface topology, wake structure and
hydrodynamic lift.” *Journal of Fluid Mechanics*, **1008**, A10.
[DOI 10.1017/jfm.2025.162](https://doi.org/10.1017/jfm.2025.162)

The paper studies how the free surface, cylinder wake, and lift respond to
changes in submergence and surface tension. Its main two-dimensional sweep
uses `Re = 150` and `We = 1000`, with `Bo` from 100 to 5000 and `h/D` from
1 to 2.5. Section 3.6 presents a three-dimensional gas entrainment case
at `Re = 150`, `We = 1000`, `Bo = 1000`, and `h/D = 1`.

This OpenFOAM case takes its submerged-cylinder setup from Figure 1 and its
nondimensional definitions from equation (2.4). With cylinder diameter $D$,
liquid inlet speed $U$, water density $\rho_w$, water kinematic viscosity
$\nu_w$, surface tension $\sigma$, and gravity magnitude $g$, these are
$Re = UD/\nu_w$, $We = \rho_w U^2 D/\sigma$, and $Bo = \rho_w g D^2/\sigma$.
The case defaults are `Re = 150`, `We = 1000`, `Bo = 100`, and `h/D = 1.25`.
It uses $D = 1\,\mathrm{m}$ and computes both phase viscosities from `Re`,
surface tension from `We`, and gravity from `Bo/We`. The liquid-to-gas
density and dynamic-viscosity ratios are both 100. Edit these inputs in
[`constant/caseParameters`](constant/caseParameters).

## Geometry and boundary conditions

- Channel bounds in metres are x = [-7, 20], y = [-5, 5], and z = [-0.1, 0.1].
- The cylinder has diameter 1, is centred at the origin, and spans the channel
  in z. The force coefficient reference area is the diameter times the span.
- The initial free surface is at y = 1.25 m. The liquid inlet ends at the
  same height because `waterInletTopY` follows `initialFreeSurfaceY`.
- `minZ` and `maxZ` are symmetry planes. They impose zero normal flow at the
  spanwise ends and allow spanwise variation in the interior.
- `createPatch` splits the upstream boundary into `liquidInlet` and `gasInlet`.
  `inletWall` is retained if there are faces in the gap between the inlet and
  the initial free surface. The default configuration has no gap.

## Meshing

`Allmesh` builds and checks the mesh in this order.

1. `blockMesh` creates a 108 × 40 × 1 background grid with 0.25 m spacing
   in x and y. The two y sections meet at `waterInletTopY`.
2. `surfaceTransformPoints` scales the reference cylinder STL to diameter
   1 m and places its caps beyond the spanwise boundaries. `surfaceFeatures`
   extracts edges for snapping.
3. `snappyHexMesh` fits the cylinder with level-2 surface refinement and
   targets four wall layers with an expansion ratio of 1.2.
4. `createPatch` splits the inlet. `refineMesh` then applies two `hexRef8`
   passes to cells whose centres lie within 0.15 m of `initialFreeSurfaceY`,
   across the channel length and span. This resolves the interface before
   the solver starts, since runtime AMR skips the initial time step.
5. `checkMesh -allTopology -meshQuality` checks the resulting 3D mesh.

Set the target background spacing in [`system/blockMeshDict`](system/blockMeshDict)
and the initial refinement band in [`system/refineMeshDict`](system/refineMeshDict).
If the inlet height and free-surface height differ, use mesh face rows at the
desired patch edges because `createPatch` selects faces by centre height.

## Adaptive mesh refinement

During the solve, `constant/dynamicMeshDict` uses the
`damBreak3D` tutorial's refiner to adapt around `alpha.water` between 0.001
and 0.999 each time step. It uses one buffer layer, up to three refinement
levels, and a `maxCells` setting of 200,000. Refinement levels are saved
with the output mesh in `polyMesh/cellLevel`.

## Run

After sourcing OpenFOAM 14, choose one command from this directory.

- `./Allrun` generates the mesh and runs the solver in serial.
- `./Allrun-parallel` generates the mesh in serial, runs the solver on eight
  processes by default, and reconstructs the latest time.

The configured end time is 50 s and the write interval is 0.5 s. Edit run
controls in [`system/controlDict`](system/controlDict) and the processor count
in [`system/decomposeParDict`](system/decomposeParDict).

For meshing alone, use `./Allmesh` to generate and check the mesh.
`./Allclean` removes the generated mesh, geometry, logs, and simulation output.
Use a clean copy to keep existing results when regenerating the mesh.
OpenFOAM's RunFunctions skips stages with existing logs.

The cylinder force coefficients use `p_rgh` and are recorded at write times.
The case also writes vorticity. See [the solver notes](incompressibleVoF-notes.md)
for the VoF equations, AMR flux correction, and hydrostatic pressure setup.
