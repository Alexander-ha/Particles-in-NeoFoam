#pragma once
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
        if (voxelOffsets.extent(0) == 0) return fallbackCell;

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

    void initBox(double x0, double y0, double z0,
                 double x1, double y1, double z1,
                 unsigned int seed = 42)
    {
        const double r = phys_.radius();
        std::mt19937 gen(seed);
        std::uniform_real_distribution<double> rx(x0 + r, x1 - r);
        std::uniform_real_distribution<double> ry(y0 + r, y1 - r);
        std::uniform_real_distribution<double> rz(z0 + r, z1 - r);

        
        for (std::size_t i = 0; i < n_; ++i) {
            h_pos_(i, 0) = rx(gen);
            h_pos_(i, 1) = ry(gen);
            h_pos_(i, 2) = rz(gen);
            h_vel_(i, 0) = h_vel_(i, 1) = h_vel_(i, 2) = 0.0;
            
            h_hitCount_(i) = 0;
        }
        Kokkos::deep_copy(pos_, h_pos_);
        Kokkos::deep_copy(vel_, h_vel_);
        Kokkos::deep_copy(hitCount_, h_hitCount_);

        auto pos = pos_;
        auto cellId = cellId_;
        auto locator = locator_;
        Kokkos::parallel_for(
            "particles_init_cells",
            Kokkos::RangePolicy<ExecSpace>(0, n_),
            KOKKOS_LAMBDA(const std::size_t i) {
                cellId(i) = locator.findCell(pos(i, 0), pos(i, 1), pos(i, 2), 0);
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
                                cellId(i) = locator.findCell(nx, ny, nz, cellId(i));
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

        std::ofstream out(filename);
        out << "<?xml version=\"1.0\"?>\n"
            << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
            << "  <UnstructuredGrid>\n"
            << "    <Piece NumberOfPoints=\"" << n_ << "\" NumberOfCells=\"" << n_ << "\">\n"
            << "      <Points>\n"
            << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < n_; ++i)
            out << "          " << h_pos_(i, 0) << " " << h_pos_(i, 1) << " " << h_pos_(i, 2) << "\n";

        out << "        </DataArray>\n"
            << "      </Points>\n"
            << "      <PointData Vectors=\"U_p\" Scalars=\"hitCount\">\n"
            << "        <DataArray type=\"Float64\" Name=\"U_p\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < n_; ++i)
            out << "          " << h_vel_(i, 0) << " " << h_vel_(i, 1) << " " << h_vel_(i, 2) << "\n";

        out << "        </DataArray>\n"
            << "        <DataArray type=\"Int32\" Name=\"hitCount\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < n_; ++i)
            out << "          " << h_hitCount_(i) << "\n";

        out << "        </DataArray>\n"
            << "      </PointData>\n"
            << "      <Cells>\n"
            << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < n_; ++i) out << " " << i;
        out << "\n        </DataArray>\n"
            << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < n_; ++i) out << " " << (i + 1);
        out << "\n        </DataArray>\n"
            << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < n_; ++i) out << " 1";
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
};