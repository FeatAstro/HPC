#pragma once

#include <functional>
#include <vector>

#include "grid.hpp"

// One species of ions as macro-particles: particle i is (x[i], vx[i], vy[i], vz[i], w[i]).
// Position in 1D, velocity in 3D because v x B needs all three components.
struct Population {
    double q = 1.0;
    double m = 1.0;

    std::vector<double> x;
    std::vector<double> vx, vy, vz;
    std::vector<double> w;  // statistical weight: the density this macro-particle deposits
};

// The ion fluid on the nodes, summed over the particles p with the shape function S (slide 4).
struct Moments {
    ScalarField density;        // n = sum_p S w_p
    VectorField bulk_velocity;  // u = sum_p S w_p v_p / n
    ScalarField temperature;    // T = (m / 3) (sum_p S w_p |v_p|^2 / n - |u|^2)
};

// A function of x, such as n(x) or T(x).
using Profile = std::function<double(double)>;

// Protons at random positions in each cell. Each one takes the profiles at its own position x:
// weight n(x) / particles_per_cell, velocity from a Maxwellian of mean u(x) and variance T(x) / m.
Population maxwellian_protons(const Grid& grid, int particles_per_cell, const Profile& density, const Profile& ux,
                        const Profile& uy, const Profile& uz, const Profile& temperature, unsigned seed);

// Boris step (slide 7): half a drift, the kick by E and B at that position, the other half drift.
// x stays in [0, L).
void push(Population& ions, const Fields& fields, const Grid& grid, double dt);

Moments deposit(const Population& ions, const Grid& grid);
