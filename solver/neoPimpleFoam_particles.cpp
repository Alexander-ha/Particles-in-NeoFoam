// SPDX-License-Identifier: GPL-3.0-or-later
// SPDX-FileCopyrightText: 2026 NeoFOAM authors
///home/alexa2/Документы/OPENSOURCE_PROJ/cudaParticles/solver/neoPimpleFoam_particles.cpp
/*---------------------------------------------------------------------------*\
Application
    neoPimpleFoam

Description
    Transient incompressible PIMPLE solver (PISO inner correctors inside an outer
    under-relaxed PIMPLE loop), the NeoFOAM/NeoN port of OpenFOAM's pimpleFoam.
\*---------------------------------------------------------------------------*/
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <utility>

#include "fluidParticleCoupling.hpp"
#include "readParticleConfig.hpp"
#include "NeoN/NeoN.hpp"
#include "NeoFOAM/NeoFOAM.hpp"
#include "NeoFOAM/solutionControl/pimpleControl.hpp"
#include "NeoFOAM/turbulenceModels/turbulenceModel.hpp"

#define namespaceFoam
#include "fvCFD.H"
#include "pisoControl.H"
#include "singlePhaseTransportModel.H"
#include "wallPolyPatch.H"

#include "particles.hpp"   

using Foam::Info;
using Foam::endl;
using Foam::nl;

namespace fvc = Foam::fvc;
namespace dsl = NeoN::dsl;
namespace fvcc = NeoN::finiteVolume::cellCentred;
namespace nf = NeoFOAM;

/**************************************************************************** */
CellLocator buildCellLocator(const Foam::fvMesh& mesh, int gridRes = 32)
{
    CellLocator loc;
    const auto& bb = mesh.bounds();
    loc.minX = bb.min().x(); loc.minY = bb.min().y(); loc.minZ = bb.min().z();
    loc.nx = loc.ny = loc.nz = gridRes;
    loc.invHx = gridRes / std::max(1e-12, bb.max().x() - loc.minX);
    loc.invHy = gridRes / std::max(1e-12, bb.max().y() - loc.minY);
    loc.invHz = gridRes / std::max(1e-12, bb.max().z() - loc.minZ);

    const Foam::label nCells = mesh.nCells();
    const auto& C        = mesh.cellCentres();
    const auto& pts      = mesh.points();
    const auto& cellPts  = mesh.cellPoints();

    loc.cellCentres = CellLocator::Vec3View("loc_cc", nCells);
    auto h_cc = Kokkos::create_mirror_view(loc.cellCentres);

    std::vector<std::vector<int>> buckets(loc.nx * loc.ny * loc.nz);

    for (Foam::label c = 0; c < nCells; ++c) {
        h_cc(c, 0) = C[c].x();
        h_cc(c, 1) = C[c].y();
        h_cc(c, 2) = C[c].z();

        // boundingbox of cell points
        double cMinX = 1e300, cMinY = 1e300, cMinZ = 1e300;
        double cMaxX = -1e300, cMaxY = -1e300, cMaxZ = -1e300;
        for (Foam::label pI : cellPts[c]) {
            const auto& p = pts[pI];
            cMinX = std::min(cMinX, p.x()); cMaxX = std::max(cMaxX, p.x());
            cMinY = std::min(cMinY, p.y()); cMaxY = std::max(cMaxY, p.y());
            cMinZ = std::min(cMinZ, p.z()); cMaxZ = std::max(cMaxZ, p.z());
        }

        int ix0 = std::clamp(int((cMinX - loc.minX) * loc.invHx), 0, loc.nx - 1);
        int ix1 = std::clamp(int((cMaxX - loc.minX) * loc.invHx), 0, loc.nx - 1);
        int iy0 = std::clamp(int((cMinY - loc.minY) * loc.invHy), 0, loc.ny - 1);
        int iy1 = std::clamp(int((cMaxY - loc.minY) * loc.invHy), 0, loc.ny - 1);
        int iz0 = std::clamp(int((cMinZ - loc.minZ) * loc.invHz), 0, loc.nz - 1);
        int iz1 = std::clamp(int((cMaxZ - loc.minZ) * loc.invHz), 0, loc.nz - 1);

        for (int iz = iz0; iz <= iz1; ++iz)
            for (int iy = iy0; iy <= iy1; ++iy)
                for (int ix = ix0; ix <= ix1; ++ix)
                    buckets[ix + loc.nx * (iy + loc.ny * iz)].push_back(static_cast<int>(c));
    }
    Kokkos::deep_copy(loc.cellCentres, h_cc);

    // CSR
    std::vector<int> offsets(buckets.size() + 1, 0);
    std::vector<int> flatCells;
    for (size_t b = 0; b < buckets.size(); ++b) {
        offsets[b] = static_cast<int>(flatCells.size());
        flatCells.insert(flatCells.end(), buckets[b].begin(), buckets[b].end());
    }
    offsets.back() = static_cast<int>(flatCells.size());

    loc.voxelOffsets = CellLocator::IntView("loc_voff", offsets.size());
    loc.voxelCells   = CellLocator::IntView("loc_vcells", flatCells.size());
    auto h_off = Kokkos::create_mirror_view(loc.voxelOffsets);
    auto h_vc  = Kokkos::create_mirror_view(loc.voxelCells);
    for (size_t i = 0; i < offsets.size(); ++i)   h_off(i) = offsets[i];
    for (size_t i = 0; i < flatCells.size(); ++i) h_vc(i)  = flatCells[i];
    Kokkos::deep_copy(loc.voxelOffsets, h_off);
    Kokkos::deep_copy(loc.voxelCells, h_vc);

    return loc;
}
//*************************************************************************** */
WallFaceCollision buildWallCollision(const Foam::fvMesh& mesh, double restitution, int gridRes = 32)
{
    WallFaceCollision w;
    w.restitution = restitution;

    const auto& bb = mesh.bounds();
    w.minX = bb.min().x(); w.minY = bb.min().y(); w.minZ = bb.min().z();
    w.nx = w.ny = w.nz = gridRes;
    w.invHx = gridRes / std::max(1e-12, bb.max().x() - w.minX);
    w.invHy = gridRes / std::max(1e-12, bb.max().y() - w.minY);
    w.invHz = gridRes / std::max(1e-12, bb.max().z() - w.minZ);

    std::vector<Foam::point> centres;
    std::vector<Foam::vector> normals;
    std::vector<std::vector<int>> buckets(w.nx * w.ny * w.nz);

    const auto& patches = mesh.boundaryMesh();
    const auto& points  = mesh.points();
    std::vector<double> radiiSq;
    forAll(patches, patchI) {
        const Foam::polyPatch& pp = patches[patchI];
        if (!Foam::isA<Foam::wallPolyPatch>(pp)) continue;

        const auto& fc = pp.faceCentres();
        const auto& fn = pp.faceNormals();

        forAll(pp, i) {
            int fIdx = static_cast<int>(centres.size());
            centres.push_back(fc[i]);
            // INVERTING NORMALS INSIDE
            normals.push_back(-fn[i]);
            double maxR2 = 0.0;
            const auto fPts = pp[i].points(points);
            forAll(fPts, pI) {
                maxR2 = std::max(maxR2, Foam::magSqr(fPts[pI] - fc[i]));
            }
            radiiSq.push_back(maxR2);

            // BOUNDING BOX OF FACE
            Foam::boundBox fbb(pp[i].points(points), false);
            int ix0 = std::clamp(int((fbb.min().x() - w.minX) * w.invHx) - 1, 0, w.nx - 1);
            int ix1 = std::clamp(int((fbb.max().x() - w.minX) * w.invHx) + 1, 0, w.nx - 1);
            int iy0 = std::clamp(int((fbb.min().y() - w.minY) * w.invHy) - 1, 0, w.ny - 1);
            int iy1 = std::clamp(int((fbb.max().y() - w.minY) * w.invHy) + 1, 0, w.ny - 1);
            int iz0 = std::clamp(int((fbb.min().z() - w.minZ) * w.invHz) - 1, 0, w.nz - 1);
            int iz1 = std::clamp(int((fbb.max().z() - w.minZ) * w.invHz) + 1, 0, w.nz - 1);

            for (int iz = iz0; iz <= iz1; ++iz)
                for (int iy = iy0; iy <= iy1; ++iy)
                    for (int ix = ix0; ix <= ix1; ++ix)
                        buckets[ix + w.nx * (iy + w.ny * iz)].push_back(fIdx);
        }
    }

    // GEOMETRY IS COPIED TO GPU
    w.faceCentres = WallFaceCollision::Vec3View("wall_fc", centres.size());
    w.faceNormals = WallFaceCollision::Vec3View("wall_fn", normals.size());
    auto h_fc = Kokkos::create_mirror_view(w.faceCentres);
    auto h_fn = Kokkos::create_mirror_view(w.faceNormals);
    for (size_t i = 0; i < centres.size(); ++i) {
        h_fc(i, 0) = centres[i].x(); h_fc(i, 1) = centres[i].y(); h_fc(i, 2) = centres[i].z();
        h_fn(i, 0) = normals[i].x(); h_fn(i, 1) = normals[i].y(); h_fn(i, 2) = normals[i].z();
    }
    w.faceRadiusSq = WallFaceCollision::ScalarView("wall_fr2", radiiSq.size());
    auto h_fr2 = Kokkos::create_mirror_view(w.faceRadiusSq);
    for (size_t i = 0; i < radiiSq.size(); ++i) h_fr2(i) = radiiSq[i];
    Kokkos::deep_copy(w.faceRadiusSq, h_fr2);
    Kokkos::deep_copy(w.faceCentres, h_fc);
    Kokkos::deep_copy(w.faceNormals, h_fn);

    // CSR ARRAY COLLTECTION AND COPYING
    std::vector<int> offsets(buckets.size() + 1, 0);
    std::vector<int> flatFaces;
    for (size_t b = 0; b < buckets.size(); ++b) {
        offsets[b] = static_cast<int>(flatFaces.size());
        flatFaces.insert(flatFaces.end(), buckets[b].begin(), buckets[b].end());
    }
    offsets.back() = static_cast<int>(flatFaces.size());

    w.voxelOffsets = WallFaceCollision::IntView("wall_voff", offsets.size());
    w.voxelFaces   = WallFaceCollision::IntView("wall_vfaces", flatFaces.size());
    auto h_off = Kokkos::create_mirror_view(w.voxelOffsets);
    auto h_vf  = Kokkos::create_mirror_view(w.voxelFaces);
    for (size_t i = 0; i < offsets.size(); ++i)   h_off(i) = offsets[i];
    for (size_t i = 0; i < flatFaces.size(); ++i) h_vf(i)  = flatFaces[i];
    Kokkos::deep_copy(w.voxelOffsets, h_off);
    Kokkos::deep_copy(w.voxelFaces, h_vf);

    return w;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char* argv[])
{
    using namespace Foam;
    Foam::argList::addOption("executor_fluid", "word", "NeoN executor type (Serial/CPU/GPU/default)");
    Foam::argList::addOption("executor_particles", "word", "NeoN executor type (Serial/CPU/GPU/default)");
    Foam::argList::addOption("collision_model", "word", "NeoN executor type (aabbc/wall/default)");



#include "addCheckCaseOptions.H"
#include "setRootCase.H"
#include "createTime.H"
    NeoN::initialize(argc, argv);
    {
        auto rt = nf::createAdapterRunTime(runTime, args);
        auto& mesh = rt.mesh;

        const std::string casePath = std::string(runTime.rootPath() / runTime.caseName());
        const auto pCfg = loadParticleConfigFromCase(casePath);
        Info << "CONFIG: injectionMode='" << pCfg.injectionMode
             << "' patch='" << pCfg.injectionPatch
             << "' rate=" << pCfg.injectionRate << endl;
        
        // Inner-loop counting (nCorrectors, nNonOrthogonalCorrectors) lives in the "PIMPLE"
        // subdict; read from there so a stock pimpleFoam case with no "PISO" block works.
        Foam::pisoControl piso(mesh, "PIMPLE");
        const auto& bb = mesh.bounds();

        const double restitution       = pCfg.restitution;
        const double particleStartTime = pCfg.startTime;
        const double particleEndTime   = pCfg.endTime;
        const std::size_t nParticles   = pCfg.nParticles;
        const double particleDt        = pCfg.particleDt;


        CollisionDispatcher collisionModel;
        if (pCfg.collisionModel == "wall") {
            collisionModel.type = CollisionType::Wall;
            collisionModel.wall = buildWallCollision(mesh, restitution, 32);
        } else {
            collisionModel.type = CollisionType::AABB;
            collisionModel.aabb = AABBCollisionModel{
                bb.min().x(), bb.min().y(), bb.min().z(),
                bb.max().x(), bb.max().y(), bb.max().z(),
                restitution
            };
        }        
        FluidParticleCoupling coupling(mesh.nCells());
        ParticlePhysics PHYS{
            pCfg.diameter,
            pCfg.particleDensity,
            pCfg.fluidDensity,
            pCfg.fluidViscosity,
            pCfg.gravity[0], pCfg.gravity[1], pCfg.gravity[2]
        };
        CellLocator cellLocator = buildCellLocator(mesh, 32);
        ParticleSystem particles(nParticles, collisionModel, PHYS, cellLocator, particleDt);
        PatchInjector patchInjector;
        
        if (pCfg.injectionMode == "patch") {
            Info << "No initial particles — will be injected at '" 
                 << pCfg.injectionPatch << "'" << endl;
            
            const auto& patches = mesh.boundaryMesh();
            auto patchID = patches.findPatchID(pCfg.injectionPatch);
            if (patchID < 0) {
                FatalErrorIn("main")
                    << "Injection patch '" << pCfg.injectionPatch 
                    << "' not found in mesh." << exit(FatalError);
            }
            
            patchInjector = PatchInjector(mesh, patchID, pCfg.injectionRate, PHYS.radius());
            Info << "Patch injector: rate=" << pCfg.injectionRate 
                 << " particles/s" << endl;
            
            particles.initEmpty();
        } else {
            Info << "Initializing particles throughout domain via mesh lookup" << endl;
            auto isInMesh = [&mesh](double x, double y, double z) {
                const Foam::fvMesh& fm = mesh;  
                return fm.findCell(Foam::point(x, y, z)) >= 0;
            };

            particles.initFromMesh(isInMesh);
        }
        
        #include "createFields.H"

        nf::createMappedFvSolutionDicts(rt);
        auto& schemesDict = rt.fvSchemesDict;
        schemesDict = nf::mapFvSchemes(rt.fvSchemesDict);
        NeoN::Logging::info(
            "Particle dimensionless numbers: St = {}, gamma = {}, Sv = {}, tau_p = {} s",
            pCfg.stokesNumber(),
            pCfg.densityRatio(),
            pCfg.terminalVelocity() / pCfg.refVelocity,
            pCfg.stokesRelaxationTime()
        );
        fvcc::VectorCollection& vectorCollection =fvcc::VectorCollection::instance(rt.db, "VectorCollection");

        auto& p = nf::constructAndRegister(vectorCollection, rt, ofP, false);
        auto& U = nf::constructAndRegister(vectorCollection, rt, ofU, false);

        NeoN::Logging::info("Creating phi");
        auto& phi = nf::constructAndRegister(vectorCollection, rt, ofPhi, false);

        auto nu = nf::constructFrom(rt.exec, rt.nfMesh, tnu());

        auto turb = nf::TurbulenceModel::create(rt, nu);

        turb->validate(U);

        // Hoisted reuse buffer for the 2nd+ outer correctors' current-U velocity gradient,
        // allocated ONCE here and refilled in place via gradTensor(U, localGradU) when needed —
        // so no VolumeField<Tensor> (~nCells*9 scalars) is allocated per outer corrector.
        fvcc::VolumeField<NeoN::Tensor> localGradU(
            rt.exec,
            "gradU",
            rt.nfMesh,
            fvcc::createCalculatedProcBCs<fvcc::VolumeBoundary<NeoN::Tensor>>(rt.nfMesh)
        );
        NeoN::fill(localGradU.internalVector(), NeoN::zero<NeoN::Tensor>());
        // grad(U) for the explicit deviatoric viscous-stress term: the full viscous term is
        // div(nuEff*(grad(U) + grad(U)^T)) = laplacian(nuEff,U) + div(nuEff*dev2(T(grad(U)))),
        // so the implicit laplacian alone is not sufficient. gradScheme caches the operator,
        // so resolving it per call is a lookup, not a rebuild.
        nf::gradScheme(rt, "grad(U)").gradTensor(U, localGradU, dsl::Coeff {});
        // Exchange the neighbour-cell gradient into the processor tail so the explicit
        // viscous-stress term sees correct proc-boundary gradients in parallel runs.
        localGradU.correctBoundaryConditions();

        // Hoist the surface interpolation once to avoid re-constructing it per inner corrector.
        auto surfInterpol = fvcc::SurfaceInterpolation<NeoN::scalar>(
            rt.exec,
            rt.nfMesh,
            NeoN::TokenList({std::string("linear")})
        );

        NeoN::scalar cumulativeContErr = 0.0;

        auto uSolver = nf::Solver(U, rt);
        auto pSolver = nf::Solver(p, rt);

        nf::PimpleControl pimpleLoop(rt.fvSolutionDict);

        // Max-component reduction: reduce Ux/Uy/Uz entries to a single {init, final} pair.
        auto reduceU = [](const NeoN::la::SolverStats& s) -> std::pair<NeoN::scalar, NeoN::scalar>
        {
            NeoN::scalar mi = 0.0;
            NeoN::scalar mf = 0.0;
            for (const auto& e : s.entries)
            {
                mi = std::max(mi, e.initResNorm);
                mf = std::max(mf, e.finalResNorm);
            }
            return {mi, mf};
        };

        // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

        NeoN::Logging::info("Starting time loop");
        while (runTime.loop())
        {
            NeoN::Logging::info("Time = {}", rt.t);

            fvcc::rotateOldTimes(U);
            fvcc::rotateOldTimes(phi);
            turb->rotateOldTimes();

            auto [maxCoNum, meanCoNum] = fvcc::computeCoNum(phi, rt.dt);
            NeoN::Logging::info("Courant Number mean: {} max: {}", meanCoNum, maxCoNum);
            nf::syncRunTimes(runTime, rt, maxCoNum);

            nf::ResidualMap residuals;
            while (pimpleLoop.loop(residuals))
            {
                NeoN::Logging::info("PIMPLE outer corrector");
                const bool finalIter = pimpleLoop.finalIter();

                // Snapshot p at the TOP of each outer corrector (deep copy of
                // the internal vector) so we can blend against it after the pressure solve.
                auto prevP = NeoN::dsl::fieldRelaxationSnapshot(p);

                // On the first outer corrector reuse turb->gradU() (already at U^n) to avoid
                // an extra grad(U) allocation; later correctors update localGradU in place.
                const fvcc::VolumeField<NeoN::Tensor>* gradUPtr = nullptr;
                if (pimpleLoop.firstIter())
                {
                    gradUPtr = &turb->gradU();
                }
                else
                {
                    nf::gradScheme(rt, "grad(U)").gradTensor(U, localGradU, dsl::Coeff {});
                    // Refill the processor tail with neighbour-cell gradients (see above).
                    localGradU.correctBoundaryConditions();
                    gradUPtr = &localGradU;
                }
                const auto& gradU = *gradUPtr;

                nf::PDE<NeoN::Vec3> UEqn(
                    dsl::imp::ddt(U) + dsl::imp::div(phi, U) - dsl::imp::laplacian(turb->nuEff(), U)
                    + dsl::exp::viscousStress(nu, turb->nut(), gradU)
                );

                const auto ddtScheme = UEqn.ddtScheme();
                NF_ASSERT(
                    ddtScheme != fvcc::DdtScheme::None,
                    "neoPimpleFoam: steadyState ddt unsupported in v1 (BDF1/BDF2 only)"
                );

                UEqn.setFinalIter(finalIter);
                UEqn.relax(); // pimpleFoam/UEqn.H: UEqn.relax()

                if (piso.momentumPredictor())
                {
                    auto statsU = uSolver.solve(UEqn, -1.0 * dsl::exp::grad(p));
                    residuals["U"] = reduceU(statsU);
                }
                else
                {
                    // Relax unconditionally so computeRAUandHByA reads the relaxed diagonal
                    // regardless of whether the momentum predictor runs.
                    uSolver.assembleAndRelax(UEqn);
                }

                std::pair<NeoN::scalar, NeoN::scalar> pRes {};
                bool havePRes = false;

                // --- PISO inner-corrector loop (Foam::pisoControl)
                while (piso.correct())
                {
                    NeoN::Logging::info("PISO loop");
                    auto [crAU, hByA] = nf::computeRAUandHByA(UEqn);
                    nf::constrainHbyA(U, p, hByA);

                    nnfvcc::SurfaceField<NeoN::scalar> rAU = surfInterpol.interpolate(crAU);
                    rAU.name = "rAUf";

                    auto phiHbyA =
                        nf::flux(hByA) + rAU * fvcc::ddtFluxCorr(U, phi, rt.dt, ddtScheme);

                    // TODO additionally missing:
                    // TODO adjustPhi(phiHbyA, U, p);
                    // TODO constrainPressure(p, U, phiHbyA, rAU);

                    // Non-orthogonal pressure corrector loop
                    while (piso.correctNonOrthogonal())
                    {
                        // Pressure corrector
                        nf::PDE<NeoN::scalar> pEqn(
                            NeoN::dsl::imp::laplacian(rAU, p) - NeoN::dsl::exp::div(phiHbyA)
                        );

                        pEqn.setFinalIter(finalIter);

                        if (ofP.needReference() && pRefCell >= 0)
                        {
                            pEqn.setReference(pRefCell, pRefValue);
                        }

                        auto statsP = pSolver.solve(pEqn);
                        if (!havePRes)
                        {
                            pRes = {statsP.entries[0].initResNorm, statsP.entries[0].finalResNorm};
                            havePRes = true;
                        }
                        p.correctBoundaryConditions();

                        if (piso.finalNonOrthogonalIter())
                        {
                            nf::updateFaceVelocity(phiHbyA, pEqn, phi);
                        }
                    }

                    NeoN::dsl::applyFieldRelaxation(
                        p,
                        prevP,
                        nf::lookupFieldRelaxation(rt.fvSolutionDict, p.name, finalIter)
                            .value_or(1.0)
                    );
                    p.correctBoundaryConditions();

                    nf::reportContinuityError(phi, rt, cumulativeContErr);

                    nf::updateVelocity(hByA, crAU, p, U, rt);
                    U.correctBoundaryConditions();
                }

                if (havePRes)
                {
                    residuals["p"] = pRes;
                }
            }
            if (runTime.value() >= particleStartTime && runTime.value() <= particleEndTime)
            {
                int injected = 0;
                if (pCfg.injectionMode == "patch") {
                    patchInjector.syncFaceVelocities(ofU);   
                    patchInjector.inject(particles, rt.dt);
                    injected = patchInjector.lastInjected();
                }

                coupling.syncVelocityToGPU(U);
                auto stats = particles.advance(coupling.velocityGPU(), rt.dt);
                NeoN::Logging::info("Particles step: injected = {}, wall collisions = {}",
                                    injected, stats.totalHits);
            }
            turb->correct(U, phi, rt);

            runTime.write();
            if (runTime.outputTime())
            {
                NeoN::Logging::info("Writing p");
                write(p, mesh);
                NeoN::Logging::info("Writing U");
                write(U, mesh);
                NeoN::Logging::info("Writing turbulence variables");
                turb->write(mesh);
                particles.writeVTU("particles_" + runTime.timeName() + ".vtu");
            }

            runTime.printExecutionTime(Info);
        }
    }
    NeoN::finalize();

    return 0;
}

// ************************************************************************* //
