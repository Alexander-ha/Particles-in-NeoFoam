#pragma once
#include <array>
#include <cmath>
#include <cstddef>
#include <string>

struct ParticleConfig
{
    // --- numerical params ---
    std::size_t nParticles = 1000;
    double restitution     = 1.0;
    double startTime       = 0.0;
    double endTime         = 1e5;
    double particleDt      = 1e-4;
    std::string collisionModel = "wall"; // "aabbc" | "wall"
    std::string injectionMode  = "none";
    std::string injectionPatch = "";
    double      injectionRate  = 0.0;

    // --- pphysical phase props ---
    double diameter        = 1e-4;       // d_p [м] 
    double particleDensity = 2500.0;     // rho_p [kg/m^3] 
    double fluidDensity    = 1000.0;     // rho_f [kg/m^3] 
    double fluidViscosity  = 1e-6;       // nu_f [m^2/s] 

    // --- mass forces ---
    std::array<double, 3> gravity = {0.0, -9.81, 0.0}; // g [м/с^2]

    // --- chearactic scales St и Sv ---
    double refVelocity     = 1.0;        // U_ref [m/s]
    double refLength       = 1.0;        // L_ref [m]

    // --- computable params ---
    double dynamicViscosity() const { return fluidDensity * fluidViscosity; }

    // stokes relaxation timetau_p [с]
    double stokesRelaxationTime() const
    {
        return (particleDensity * diameter * diameter) / (18.0 * dynamicViscosity());
    }

    // densities raltion gamma = rho_p / rho_f
    double densityRatio() const { return particleDensity / fluidDensity; }

    // stokes number St = tau_p / (L_ref / U_ref)
    double stokesNumber() const
    {
        return stokesRelaxationTime() * refVelocity / refLength;
    }

    // teminal settlement velocit from stokes
    double terminalVelocity() const
    {
        double gMag = std::sqrt(gravity[0]*gravity[0] + gravity[1]*gravity[1] + gravity[2]*gravity[2]);
        return stokesRelaxationTime() * gMag * std::abs(1.0 - fluidDensity / particleDensity);
    }

    // settlement parameter Sv = v_t / U_ref
    double settlingNumber() const { return terminalVelocity() / std::max(1e-30, refVelocity); }
};

ParticleConfig loadParticleConfigFromCase(const std::string& casePath);