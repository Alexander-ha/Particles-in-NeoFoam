#include "readParticleConfig.hpp"
#include <fstream>
#include <sstream>
#include <string>

namespace
{
std::string stripFoamCommentsAndDelimiters(const std::string& content)
{
    std::string out;
    out.reserve(content.size());

    bool inLineComment = false;
    bool inBlockComment = false;

    for (std::size_t i = 0; i < content.size(); ++i)
    {
        char c = content[i];
        char next = (i + 1 < content.size()) ? content[i + 1] : '\0';

        if (inLineComment)
        {
            if (c == '\n')
            {
                inLineComment = false;
                out.push_back(c);
            }
            continue;
        }

        if (inBlockComment)
        {
            if (c == '*' && next == '/')
            {
                inBlockComment = false;
                ++i;
            }
            continue;
        }

        if (c == '/' && next == '/')
        {
            inLineComment = true;
            ++i;
            continue;
        }

        if (c == '/' && next == '*')
        {
            inBlockComment = true;
            ++i;
            continue;
        }

        
        if (c == ';' || c == '(' || c == ')')
        {
            out.push_back(' ');
            continue;
        }

        out.push_back(c);
    }

    return out;
}
} // namespace

ParticleConfig loadParticleConfigFromCase(const std::string& casePath)
{
    ParticleConfig cfg;
    const std::string dictPath = casePath + "/constant/particleProperties";

    std::ifstream in(dictPath);
    if (!in.is_open())
    {
        return cfg;
    }

    std::ostringstream buf;
    buf << in.rdbuf();
    const std::string cleaned = stripFoamCommentsAndDelimiters(buf.str());

    std::istringstream iss(cleaned);
    std::string token;
    std::string injectionMode = "none";
    std::string injectionPatch = "";
    double injectionRate = 0.0;
    while (iss >> token)
    {
        if (token == "nParticles")
        {
            long long val = 0;
            if (iss >> val && val > 0)
                cfg.nParticles = static_cast<std::size_t>(val);
        }
        else if (token == "restitution")
        {
            double val = 0.0;
            if (iss >> val)
                cfg.restitution = val;
        }
        else if (token == "startTime")
        {
            double val = 0.0;
            if (iss >> val)
                cfg.startTime = val;
        }
        else if (token == "endTime")
        {
            double val = 0.0;
            if (iss >> val)
                cfg.endTime = val;
        }
        else if (token == "particleDt")
        {
            double val = 0.0;
            if (iss >> val && val > 0.0)
                cfg.particleDt = val;
        }
        else if (token == "collisionModel")
        {
            std::string val;
            if (iss >> val)
                cfg.collisionModel = val;
        }
        else if (token == "diameter")
        {
            double val = 0.0;
            if (iss >> val && val > 0.0)
                cfg.diameter = val;
        }
        else if (token == "particleDensity")
        {
            double val = 0.0;
            if (iss >> val && val > 0.0)
                cfg.particleDensity = val;
        }
        else if (token == "fluidDensity")
        {
            double val = 0.0;
            if (iss >> val && val > 0.0)
                cfg.fluidDensity = val;
        }
        else if (token == "fluidViscosity")
        {
            double val = 0.0;
            if (iss >> val && val > 0.0)
                cfg.fluidViscosity = val;
        }
        else if (token == "gravity")
        {
            double gx = 0.0, gy = 0.0, gz = 0.0;
            if (iss >> gx >> gy >> gz)
                cfg.gravity = {gx, gy, gz};
        }
        else if (token == "refVelocity")
        {
            double val = 0.0;
            if (iss >> val && val > 0.0)
                cfg.refVelocity = val;
        }
        else if (token == "refLength")
        {
            double val = 0.0;
            if (iss >> val && val > 0.0)
                cfg.refLength = val;
        }

        else if (token == "injectionMode") {
            std::string val;
            if (iss >> val) cfg.injectionMode = val;
        }
        else if (token == "injectionPatch") {
            std::string val;
            if (iss >> val) cfg.injectionPatch = val;
        }
        else if (token == "injectionRate") {
            double val = 0.0;
            if (iss >> val && val >= 0.0) cfg.injectionRate = val;
        }
    }

    return cfg;
}