//neoPimpleFoam-cuda-particles/particles/include/particles.hpp


#pragma once
#include <functional>
#include <iostream> 
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <random>
#include <string>

struct CollisionStats {
    int totalHits = 0;
};

struct CellLocator {
    using MemSpace = Kokkos::CudaSpace;
    using Vec3View = Kokkos::View<double*[3], MemSpace>;
    using IntView  = Kokkos::View<int*, MemSpace>;

    double minX = 0, minY = 0, minZ = 0;
    double invHx = 1, invHy = 1, invHz = 1;
    int nx = 1, ny = 1, nz = 1;

    Vec3View cellCentres;   // all cells centers (nCells x 3)
    IntView  voxelOffsets;  // size: nx*ny*nz + 1
    IntView  voxelCells;    // indices of cells in voxels

    KOKKOS_INLINE_FUNCTION
    int findCell(double x, double y, double z, int fallbackCell = 0) const
    {
        if (voxelOffsets.extent(0) == 0) return -1;

        int ix = static_cast<int>((x - minX) * invHx);
        int iy = static_cast<int>((y - minY) * invHy);
        int iz = static_cast<int>((z - minZ) * invHz);

        ix = ix < 0 ? 0 : (ix >= nx ? nx - 1 : ix);
        iy = iy < 0 ? 0 : (iy >= ny ? ny - 1 : iy);
        iz = iz < 0 ? 0 : (iz >= nz ? nz - 1 : iz);

        int voxelId = ix + nx * (iy + ny * iz);
        int start = voxelOffsets(voxelId);
        int end   = voxelOffsets(voxelId + 1);

        if (start == end) return fallbackCell;

        int bestCell = fallbackCell;
        double bestDistSq = 1e300;

        for (int idx = start; idx < end; ++idx) {
            int c = voxelCells(idx);
            double dx = x - cellCentres(c, 0);
            double dy = y - cellCentres(c, 1);
            double dz = z - cellCentres(c, 2);
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < bestDistSq) {
                bestDistSq = d2;
                bestCell = c;
            }
        }
        return bestCell;
    }
};


class PatchInjector {
public:
    using Vec3View  = Kokkos::View<double*[3], Kokkos::CudaSpace>;
    using IntView   = Kokkos::View<int*, Kokkos::CudaSpace>;
    using Vec3Host  = typename Vec3View::host_mirror_type;
    using IntHost   = typename IntView::host_mirror_type;

    PatchInjector() = default;

    PatchInjector(const Foam::fvMesh& mesh, int patchID, 
                  double injectionRate, double particleRadius)
        : mesh_(&mesh) 
        , patchID_(patchID)
        , rate_(injectionRate)
        , radius_(particleRadius)
        , lastInjected_(0)
        , gen_(42)
    {
        const auto& patch = mesh_->boundaryMesh()[patchID_];
        const auto& faceAreas = patch.magFaceAreas();
        const auto& faceCentres = patch.faceCentres();
        const int nFaces = patch.size();
        
        faceCentresHost_ = Vec3Host("inj_fc", nFaces);
        faceAreasHost_   = std::vector<double>(nFaces);
        
        for (int f = 0; f < nFaces; ++f) {
            faceCentresHost_(f, 0) = faceCentres[f].x();
            faceCentresHost_(f, 1) = faceCentres[f].y();
            faceCentresHost_(f, 2) = faceCentres[f].z();
            faceAreasHost_[f] = faceAreas[f];
        }
        
        faceDist_ = std::discrete_distribution<int>(
            faceAreasHost_.begin(), faceAreasHost_.end());
                    faceVelHost_ = Vec3Host("inj_fv", nFaces);
        for (int f = 0; f < nFaces; ++f) {
            faceVelHost_(f, 0) = 0.0;
            faceVelHost_(f, 1) = 0.0;
            faceVelHost_(f, 2) = 0.0;
        }

    }

    template <class ParticleSystemT>
    void inject(ParticleSystemT& particles, double dt)
    {
        lastInjected_ = 0;
        if (rate_ <= 0.0) return;
        
        const int nInject = std::max(0, static_cast<int>(rate_ * dt + 0.5));
        if (nInject == 0) return;
        auto [injPos, injVel] = sampleInjection(nInject);
        particles.injectAtHostIndices(injPos, injVel, nInject);
        lastInjected_ = nInject;
    }

    template <class VectorField>
    void syncFaceVelocities(const VectorField& U)
    {
        const auto& patch = mesh_->boundaryMesh()[patchID_];
        const auto& bf = U.boundaryField()[patchID_];
        for (int f = 0; f < patch.size(); ++f) {
            faceVelHost_(f, 0) = bf[f].x();
            faceVelHost_(f, 1) = bf[f].y();
            faceVelHost_(f, 2) = bf[f].z();
        }
    }

    int lastInjected() const { return lastInjected_; }

private:
    const Foam::fvMesh* mesh_ = nullptr;
    int patchID_ = -1;
    double rate_ = 0.0;
    double radius_ = 0.0;
    int lastInjected_ = 0;
    Vec3Host faceVelHost_;
    Vec3Host faceCentresHost_;
    std::vector<double> faceAreasHost_;
    std::discrete_distribution<int> faceDist_;
    std::mt19937 gen_;
    std::uniform_real_distribution<double> unitDist_{-1.0, 1.0};

    std::pair<Kokkos::View<double*[3], Kokkos::HostSpace>,
              Kokkos::View<double*[3], Kokkos::HostSpace>>
    sampleInjection(int nInject)
    {
        using HostVec3 = Kokkos::View<double*[3], Kokkos::HostSpace>;
        HostVec3 pos("inj_pos", nInject);
        HostVec3 vel("inj_vel", nInject);
        
        const auto& patch = mesh_->boundaryMesh()[patchID_];
        const auto& points = mesh_->points();
        
        for (int k = 0; k < nInject; ++k) {
            int f = faceDist_(gen_);
            
            double cx = faceCentresHost_(f, 0);
            double cy = faceCentresHost_(f, 1);
            double cz = faceCentresHost_(f, 2);
            
            const double jitter = radius_ * 0.1;
            double x = cx + unitDist_(gen_) * jitter;
            double y = cy + unitDist_(gen_) * jitter;
            double z = cz + unitDist_(gen_) * jitter;
            
            double ux = faceVelHost_(f, 0);
            double uy = faceVelHost_(f, 1);
            double uz = faceVelHost_(f, 2);
            
            pos(k, 0) = x; pos(k, 1) = y; pos(k, 2) = z;
            vel(k, 0) = ux; vel(k, 1) = uy; vel(k, 2) = uz;
        }
        
        return {pos, vel};
    }
};

struct ParticlePhysics {
    double diameter        = 1e-4;   // d_p [m]
    double particleDensity = 2500.0; // rho_p [kg/m^3]
    double fluidDensity    = 1000.0; // rho_f [kg/m^3]
    double fluidViscosity  = 1e-6;   // nu_f [m^2/s]
    double gx = 0.0, gy = -9.81, gz = 0.0;

    // computerd constant
    //  GPU
    double radius() const { return 0.5 * diameter; }
    double tauP() const {
        double mu = std::max(1e-30, fluidDensity * fluidViscosity);
        return (particleDensity * diameter * diameter) / (18.0 * mu);
    }
    double buoyancyFactor() const {
        return 1.0 - fluidDensity / std::max(1e-30, particleDensity);
    }
};

struct WallFaceCollision {
    using MemSpace   = Kokkos::CudaSpace;
    using Vec3View   = Kokkos::View<double*[3], MemSpace>;
    using ScalarView = Kokkos::View<double*, MemSpace>;
    using IntView    = Kokkos::View<int*, MemSpace>;

    double restitution = 1.0;

    // regular grid for O1 search
    double minX = 0, minY = 0, minZ = 0;
    double invHx = 1, invHy = 1, invHz = 1;
    int nx = 1, ny = 1, nz = 1;

    Vec3View   faceCentres;
    Vec3View   faceNormals;   // еNORMALS INSIDE!
    ScalarView faceRadiusSq;  // RADIUS OF CIRCLE INSCRIBED IN FACE (FOR TRIANGLES)
    IntView voxelOffsets;     // SIZE: nx*ny*nz + 1
    IntView voxelFaces;

    KOKKOS_INLINE_FUNCTION
    bool resolve(double& x, double& y, double& z,
                 double& dx, double& dy, double& dz,
                 double& vx, double& vy, double& vz,
                 double radius) const
    {
        double nextX = x + dx;
        double nextY = y + dy;
        double nextZ = z + dz;

        int ix = static_cast<int>((nextX - minX) * invHx);
        int iy = static_cast<int>((nextY - minY) * invHy);
        int iz = static_cast<int>((nextZ - minZ) * invHz);

        ix = ix < 0 ? 0 : (ix >= nx ? nx - 1 : ix);
        iy = iy < 0 ? 0 : (iy >= ny ? ny - 1 : iy);
        iz = iz < 0 ? 0 : (iz >= nz ? nz - 1 : iz);

        int voxelId = ix + nx * (iy + ny * iz);
        int start = voxelOffsets(voxelId);
        int end   = voxelOffsets(voxelId + 1);

        if (start == end) return false;

        bool hit = false;
        for (int idx = start; idx < end; ++idx) {
            int f = voxelFaces(idx);

            double fcX = faceCentres(f, 0), fcY = faceCentres(f, 1), fcZ = faceCentres(f, 2);
            double nx_f = faceNormals(f, 0), ny_f = faceNormals(f, 1), nz_f = faceNormals(f, 2);

            // DISTANCE FROM PARTICLE CENTER TO FACE PLANE (NEGATIVE INSIDE)
            double dot0 = (x - fcX) * nx_f + (y - fcY) * ny_f + (z - fcZ) * nz_f - radius;
            double dot1 = (nextX - fcX) * nx_f + (nextY - fcY) * ny_f + (nextZ - fcZ) * nz_f - radius;

            // CHECK REAL INTERSECTION (DELETE FAKE INTERSECTIONS IN STL)
            if (dot0 >= -1e-12 && dot1 < 0.0) {
                double denom = dot0 - dot1;
                double t = (denom > 1e-15) ? (dot0 / denom) : 0.0;
                double hitX = x + t * dx;
                double hitY = y + t * dy;
                double hitZ = z + t * dz;

                // PROJECT HIT POINT ONTO FACE PLANE AND CHECK DISTANCE TO FACE CENTRE
                double rx = hitX - fcX - radius * nx_f;
                double ry = hitY - fcY - radius * ny_f;
                double rz = hitZ - fcZ - radius * nz_f;
                double distSq = rx * rx + ry * ry + rz * rz;

                // SMALL CAPACITY CHECK: IF DISTANCE TO FACE CENTRE IS LESS THAN INSCRIBED CIRCLE RADIUS, THEN HIT
                double maxR = std::sqrt(faceRadiusSq(f)) + radius;
                if (distSq <= maxR * maxR) {
                    double vDotN = vx * nx_f + vy * ny_f + vz * nz_f;
                    if (vDotN < 0.0) {
                        vx -= (1.0 + restitution) * vDotN * nx_f;
                        vy -= (1.0 + restitution) * vDotN * ny_f;
                        vz -= (1.0 + restitution) * vDotN * nz_f;
                    }

                    dx -= (1.0 + restitution) * dot1 * nx_f;
                    dy -= (1.0 + restitution) * dot1 * ny_f;
                    dz -= (1.0 + restitution) * dot1 * nz_f;

                    nextX = x + dx;
                    nextY = y + dy;
                    nextZ = z + dz;
                    hit = true;
                }
            }
        }
        return hit;
    }
};

struct AABBCollisionModel {
    double minX, minY, minZ;
    double maxX, maxY, maxZ;
    double restitution = 1.0;

    KOKKOS_INLINE_FUNCTION
    bool checkAxis(double p, double& dp, double& v, double lo, double hi) const {
        double next = p + dp;
        if (next < lo) {
            dp = (lo - p) - restitution * (next - lo);
            v  = -restitution * v;
            return true;
        }
        if (next > hi) {
            dp = (hi - p) - restitution * (next - hi);
            v  = -restitution * v;
            return true;
        }
        return false;
    }

    KOKKOS_INLINE_FUNCTION
    bool resolve(double& x, double& y, double& z,
                 double& dx, double& dy, double& dz,
                 double& vx, double& vy, double& vz,
                 double radius) const
    {
        bool hit = false;
        hit |= checkAxis(x, dx, vx, minX + radius, maxX - radius);
        hit |= checkAxis(y, dy, vy, minY + radius, maxY - radius);
        hit |= checkAxis(z, dz, vz, minZ + radius, maxZ - radius);
        return hit;
    }
};

enum class CollisionType { None, AABB, Wall };

struct CollisionDispatcher {
    CollisionType type = CollisionType::None;
    AABBCollisionModel aabb;
    WallFaceCollision wall;

    KOKKOS_INLINE_FUNCTION
    bool resolve(double& x, double& y, double& z,
                 double& dx, double& dy, double& dz,
                 double& vx, double& vy, double& vz,
                 double radius) const
    {
        if (type == CollisionType::AABB) {
            return aabb.resolve(x, y, z, dx, dy, dz, vx, vy, vz, radius);
        }
        if (type == CollisionType::Wall) {
            return wall.resolve(x, y, z, dx, dy, dz, vx, vy, vz, radius);
        }
        return false;
    }
};

class ParticleSystem {
public:
    using ExecSpace = Kokkos::Cuda;
    using MemSpace  = Kokkos::CudaSpace;
    using Vec3View  = Kokkos::View<double*[3], MemSpace>;
    using IntView   = Kokkos::View<int*, MemSpace>;
    using Vec3Host  = typename Vec3View::host_mirror_type;
    using IntHost   = typename IntView::host_mirror_type;

    ParticleSystem(std::size_t nParticles,
                   const CollisionDispatcher& model,
                   const ParticlePhysics& phys,
                   const CellLocator& locator,
                   double dtL = 1e-4)
        : n_(nParticles)
        , dtL_(dtL)
        , model_(model)
        , phys_(phys)
        , pos_("p_pos", nParticles)
        , vel_("p_vel", nParticles)
        , disp_("p_disp", nParticles)
        , cellId_("p_cellId", nParticles)
        , hitCount_("p_hitCount", nParticles)
        , locator_(locator)
        , h_pos_(Kokkos::create_mirror_view(pos_))
        , h_vel_(Kokkos::create_mirror_view(vel_))
        , h_hitCount_(Kokkos::create_mirror_view(hitCount_))
    {}

    void initEmpty()
    {
        const double r = phys_.radius();
        
        const double outOfDomain = 1e10;
        
        for (std::size_t i = 0; i < n_; ++i) {
            h_pos_(i, 0) = outOfDomain;
            h_pos_(i, 1) = outOfDomain;
            h_pos_(i, 2) = outOfDomain;
            h_vel_(i, 0) = h_vel_(i, 1) = h_vel_(i, 2) = 0.0;
            h_hitCount_(i) = 0;
        }
        injectCursor_ = 0;
        Kokkos::deep_copy(pos_, h_pos_);
        Kokkos::deep_copy(vel_, h_vel_);
        Kokkos::deep_copy(hitCount_, h_hitCount_);
        
        auto pos    = pos_;
        auto cellId = cellId_;
        auto locator = locator_;
        Kokkos::parallel_for(
            "particles_init_empty_cells",
            Kokkos::RangePolicy<ExecSpace>(0, n_),
            KOKKOS_LAMBDA(const std::size_t k) {
                cellId(k) = locator.findCell(pos(k, 0), pos(k, 1), pos(k, 2), -1);
            });
        ExecSpace().fence();
    }

    void initFromMesh(const std::function<bool(double, double, double)>& isInMesh, unsigned int seed = 42)
    {
        const double r = phys_.radius();
        
        const double minX = locator_.minX + r;
        const double minY = locator_.minY + r;
        const double minZ = locator_.minZ + r;
        const double maxX = locator_.minX + (locator_.nx / locator_.invHx) - r;
        const double maxY = locator_.minY + (locator_.ny / locator_.invHy) - r;
        const double maxZ = locator_.minZ + (locator_.nz / locator_.invHz) - r;
        
        std::mt19937 gen(seed);
        std::uniform_real_distribution<double> rx(minX, maxX);
        std::uniform_real_distribution<double> ry(minY, maxY);
        std::uniform_real_distribution<double> rz(minZ, maxZ);

        std::size_t i = 0;
        const std::size_t maxAttempts = 100 * n_;
        std::size_t attempts = 0;

        while (i < n_) {
            if (++attempts > maxAttempts) {
                std::cerr << "initFromMesh: warning - only placed " << i
                        << "/" << n_ << " particles after "
                        << attempts << " attempts\n";
                break;
            }
            double x = rx(gen);
            double y = ry(gen);
            double z = rz(gen);

            if (!isInMesh(x, y, z)) continue;

            h_pos_(i, 0) = x;
            h_pos_(i, 1) = y;
            h_pos_(i, 2) = z;
            h_vel_(i, 0) = h_vel_(i, 1) = h_vel_(i, 2) = 0.0;
            h_hitCount_(i) = 0;
            ++i;
        }

        for (std::size_t j = i; j < n_; ++j) {
            h_pos_(j, 0) = h_pos_(i - 1, 0);
            h_pos_(j, 1) = h_pos_(i - 1, 1);
            h_pos_(j, 2) = h_pos_(i - 1, 2);
            h_vel_(j, 0) = h_vel_(j, 1) = h_vel_(j, 2) = 0.0;
            h_hitCount_(j) = 0;
        }

        Kokkos::deep_copy(pos_, h_pos_);
        Kokkos::deep_copy(vel_, h_vel_);
        Kokkos::deep_copy(hitCount_, h_hitCount_);

        auto pos    = pos_;
        auto cellId = cellId_;
        auto locator = locator_;
        Kokkos::parallel_for(
            "particles_init_mesh_cells",
            Kokkos::RangePolicy<ExecSpace>(0, n_),
            KOKKOS_LAMBDA(const std::size_t k) {
                cellId(k) = locator.findCell(pos(k, 0), pos(k, 1), pos(k, 2), 0);
            });
        ExecSpace().fence();
    }

    void injectAtHostIndices(
        const Kokkos::View<double*[3], Kokkos::HostSpace>& injPos,
        const Kokkos::View<double*[3], Kokkos::HostSpace>& injVel,
        std::size_t nInject)
    {
        const std::size_t actual = std::min(nInject, n_);
        std::vector<std::size_t> updatedIndices(actual);
        
        for (std::size_t k = 0; k < actual; ++k) {
            std::size_t i = injectCursor_;
            updatedIndices[k] = i;
            
            h_pos_(i, 0) = injPos(k, 0);
            h_pos_(i, 1) = injPos(k, 1);
            h_pos_(i, 2) = injPos(k, 2);
            h_vel_(i, 0) = injVel(k, 0);
            h_vel_(i, 1) = injVel(k, 1);
            h_vel_(i, 2) = injVel(k, 2);
            h_hitCount_(i) = 0;
            
            injectCursor_ = (injectCursor_ + 1) % n_;
        }
        
        Kokkos::deep_copy(pos_, h_pos_);
        Kokkos::deep_copy(vel_, h_vel_);
        Kokkos::deep_copy(hitCount_, h_hitCount_);
        
        Kokkos::View<std::size_t*, Kokkos::HostSpace> h_indices("h_idx", actual);
        for(std::size_t k = 0; k < actual; ++k) h_indices(k) = updatedIndices[k];
        auto d_indices = Kokkos::create_mirror_view_and_copy(Kokkos::CudaSpace(), h_indices);

        auto pos    = pos_;
        auto cellId = cellId_;
        auto locator = locator_;
        Kokkos::parallel_for(
            "particles_inject_cellids",
            Kokkos::RangePolicy<ExecSpace>(0, actual),
            KOKKOS_LAMBDA(const std::size_t k) {
                std::size_t i = d_indices(k);
                cellId(i) = locator.findCell(pos(i, 0), pos(i, 1), pos(i, 2), 0);
            });
        ExecSpace().fence();
    }

    template <typename InDomain>
    void initBox(double x0, double y0, double z0,
                double x1, double y1, double z1,
                InDomain isInDomain,
                unsigned int seed = 42)
    {
        const double r = phys_.radius();
        std::mt19937 gen(seed);
        std::uniform_real_distribution<double> rx(x0 + r, x1 - r);
        std::uniform_real_distribution<double> ry(y0 + r, y1 - r);
        std::uniform_real_distribution<double> rz(z0 + r, z1 - r);

        std::size_t i = 0;
        const std::size_t maxAttempts = 100 * n_;  
        std::size_t attempts = 0;

        while (i < n_) {
            if (++attempts > maxAttempts) {
                std::cerr << "initBox: warning - only placed " << i
                        << "/" << n_ << " particles after "
                        << attempts << " attempts\n";
                break;
            }
            double x = rx(gen);
            double y = ry(gen);
            double z = rz(gen);

            if (!isInDomain(x, y, z)) continue;   // ← rejection

            h_pos_(i, 0) = x;
            h_pos_(i, 1) = y;
            h_pos_(i, 2) = z;
            h_vel_(i, 0) = h_vel_(i, 1) = h_vel_(i, 2) = 0.0;
            h_hitCount_(i) = 0;
            ++i;
        }

        for (std::size_t j = i; j < n_; ++j) {
            h_pos_(j, 0) = h_pos_(i - 1, 0);
            h_pos_(j, 1) = h_pos_(i - 1, 1);
            h_pos_(j, 2) = h_pos_(i - 1, 2);
            h_vel_(j, 0) = h_vel_(j, 1) = h_vel_(j, 2) = 0.0;
            h_hitCount_(j) = 0;
        }

        Kokkos::deep_copy(pos_, h_pos_);
        Kokkos::deep_copy(vel_, h_vel_);
        Kokkos::deep_copy(hitCount_, h_hitCount_);

        auto pos    = pos_;
        auto cellId = cellId_;
        auto locator = locator_;
        Kokkos::parallel_for(
            "particles_init_cells",
            Kokkos::RangePolicy<ExecSpace>(0, n_),
            KOKKOS_LAMBDA(const std::size_t k) {
                cellId(k) = locator.findCell(pos(k, 0), pos(k, 1), pos(k, 2), 0);
            });
        ExecSpace().fence();
    }

    // LAGRANGE STEP ADVANCE: EXPONENTIAL INTEGRATOR + COLLIDE + MOVE
    template <class VelFieldView>
    CollisionStats advance(const VelFieldView& uDev, double dtE)
    {
        const double tauP = phys_.tauP();

        const double dtTauLimit  = std::max(1e-6, 0.2 * tauP);
        const double targetDtL   = std::min(dtL_, dtTauLimit);
        const int    nCycles     = std::max(1, static_cast<int>(std::ceil(dtE / targetDtL)));
        const double cycleDt     = dtE / static_cast<double>(nCycles);
        const std::size_t nCells = uDev.extent(0);

        const double dp     = phys_.diameter;
        const double radius = phys_.radius();
        const double invNu  = 1.0 / std::max(1e-30, phys_.fluidViscosity);
        const double bFact  = phys_.buoyancyFactor();
        const double gxEff  = phys_.gx * bFact;
        const double gyEff  = phys_.gy * bFact;
        const double gzEff  = phys_.gz * bFact;

        auto pos      = pos_;
        auto vel      = vel_;
        auto disp     = disp_;
        auto cellId   = cellId_;
        auto hitCount = hitCount_;
        auto model    = model_;
        auto locator  = locator_;

        CollisionStats stats;

        for (int c = 0; c < nCycles; ++c) {
            // 1. Exponential integration (Schiller-Naumann drag + buoyancy)
            Kokkos::parallel_for(
                "particles_advect",
                Kokkos::RangePolicy<ExecSpace>(0, n_),
                KOKKOS_LAMBDA(const std::size_t i) {
                    int cid = cellId(i);
                    double ufx = 0.0, ufy = 0.0, ufz = 0.0;
                    if (cid >= 0 && static_cast<std::size_t>(cid) < nCells) {
                        ufx = uDev(cid, 0);
                        ufy = uDev(cid, 1);
                        ufz = uDev(cid, 2);
                    }

                    double vx0 = vel(i, 0);
                    double vy0 = vel(i, 1);
                    double vz0 = vel(i, 2);

                    double relX = ufx - vx0;
                    double relY = ufy - vy0;
                    double relZ = ufz - vz0;
                    double relSpeed = std::sqrt(relX*relX + relY*relY + relZ*relZ);

                    // Schiller-Naumann drag factor f(Re_p)
                    double ReP = relSpeed * dp * invNu;
                    double fDrag = (ReP < 1000.0)
                                 ? (1.0 + 0.15 * std::pow(ReP, 0.687))
                                 : (0.0183 * ReP);
                    double tauEff = tauP / fDrag;

                    // exponential integrator
                    double alpha = std::exp(-cycleDt / std::max(1e-30, tauEff));
                    double oneMinusAlpha = 1.0 - alpha;

                    double vx1 = vx0 * alpha + (ufx + tauEff * gxEff) * oneMinusAlpha;
                    double vy1 = vy0 * alpha + (ufy + tauEff * gyEff) * oneMinusAlpha;
                    double vz1 = vz0 * alpha + (ufz + tauEff * gzEff) * oneMinusAlpha;

                    vel(i, 0) = vx1;
                    vel(i, 1) = vy1;
                    vel(i, 2) = vz1;

                    // trapezoidal rule for dusolaceemtn 
                    disp(i, 0) = 0.5 * (vx0 + vx1) * cycleDt;
                    disp(i, 1) = 0.5 * (vy0 + vy1) * cycleDt;
                    disp(i, 2) = 0.5 * (vz0 + vz1) * cycleDt;
                });

            // 2. Collide / Reflect CHECK
            int cycleHits = 0;
            Kokkos::parallel_reduce(
                "particles_collide",
                Kokkos::RangePolicy<ExecSpace>(0, n_),
                KOKKOS_LAMBDA(const std::size_t i, int& localHits) {
                    double x = pos(i, 0), y = pos(i, 1), z = pos(i, 2);
                    double dx = disp(i, 0), dy = disp(i, 1), dz = disp(i, 2);
                    double vx = vel(i, 0), vy = vel(i, 1), vz = vel(i, 2);

                    if (model.resolve(x, y, z, dx, dy, dz, vx, vy, vz, radius)) {
                        disp(i, 0) = dx; disp(i, 1) = dy; disp(i, 2) = dz;
                        vel(i, 0)  = vx; vel(i, 1)  = vy; vel(i, 2)  = vz;
                        hitCount(i) += 1;
                        localHits += 1;
                    }
                },
                cycleHits);
            stats.totalHits += cycleHits;

            // 3. MAKE MOVE+cellid
            Kokkos::parallel_for(
                            "particles_move",
                            Kokkos::RangePolicy<ExecSpace>(0, n_),
                            KOKKOS_LAMBDA(const std::size_t i) {
                                double nx = pos(i, 0) + disp(i, 0);
                                double ny = pos(i, 1) + disp(i, 1);
                                double nz = pos(i, 2) + disp(i, 2);
                                pos(i, 0) = nx;
                                pos(i, 1) = ny;
                                pos(i, 2) = nz;
                                cellId(i) = locator.findCell(nx, ny, nz, -1);
                            });
        }

        ExecSpace().fence();
        return stats;
    }

    void writeVTU(const std::string& filename) const
    {
        Kokkos::deep_copy(h_pos_, pos_);
        Kokkos::deep_copy(h_vel_, vel_);
        Kokkos::deep_copy(h_hitCount_, hitCount_);

        std::size_t nAlive = 0;
        for (std::size_t i = 0; i < n_; ++i) {
            if (h_pos_(i, 0) < 1e9 && h_pos_(i, 1) < 1e9) {
                nAlive++;
            }
        }

        std::ofstream out(filename);
        out << "<?xml version=\"1.0\"?>\n"
            << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
            << "  <UnstructuredGrid>\n"
            << "    <Piece NumberOfPoints=\"" << nAlive << "\" NumberOfCells=\"" << nAlive << "\">\n"
            << "      <Points>\n"
            << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        
        for (std::size_t i = 0; i < n_; ++i) {
            if (h_pos_(i, 0) < 1e9 && h_pos_(i, 1) < 1e9) {
                out << "          " << h_pos_(i, 0) << " " << h_pos_(i, 1) << " " << h_pos_(i, 2) << "\n";
            }
        }

        out << "        </DataArray>\n"
            << "      </Points>\n"
            << "      <PointData Vectors=\"U_p\" Scalars=\"hitCount\">\n"
            << "        <DataArray type=\"Float64\" Name=\"U_p\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        
        for (std::size_t i = 0; i < n_; ++i) {
            if (h_pos_(i, 0) < 1e9 && h_pos_(i, 1) < 1e9) {
                out << "          " << h_vel_(i, 0) << " " << h_vel_(i, 1) << " " << h_vel_(i, 2) << "\n";
            }
        }

        out << "        </DataArray>\n"
            << "        <DataArray type=\"Int32\" Name=\"hitCount\" format=\"ascii\">\n";
        
        for (std::size_t i = 0; i < n_; ++i) {
            if (h_pos_(i, 0) < 1e9 && h_pos_(i, 1) < 1e9) {
                out << "          " << h_hitCount_(i) << "\n";
            }
        }

        out << "        </DataArray>\n"
            << "      </PointData>\n"
            << "      <Cells>\n"
            << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < nAlive; ++i) out << " " << i;
        out << "\n        </DataArray>\n"
            << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < nAlive; ++i) out << " " << (i + 1);
        out << "\n        </DataArray>\n"
            << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < nAlive; ++i) out << " 1";
        out << "\n        </DataArray>\n"
            << "      </Cells>\n"
            << "    </Piece>\n"
            << "  </UnstructuredGrid>\n"
            << "</VTKFile>\n";
    }

private:
    std::size_t n_;
    double dtL_;
    CollisionDispatcher model_;
    ParticlePhysics phys_;
    CellLocator locator_;
    Vec3View pos_, vel_, disp_;
    IntView  cellId_, hitCount_;

    Vec3Host h_pos_, h_vel_;
    IntHost  h_hitCount_;
    std::size_t injectCursor_ = 0;
};