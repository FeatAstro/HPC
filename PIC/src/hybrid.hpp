#pragma once

#include "field_solver.hpp"
#include "grid.hpp"
#include "population.hpp"

// In seconds.
struct StepTimes {
    double particles = 0.0;  // push and deposit, the only parallel part
    double copies = 0.0;     // copies of the ions
    double fields = 0.0;     // Faraday, Ohm (with Ampere), averages
};

// Iterated Crank-Nicolson scheme (session 3, slide 7): two predictions, then a correction of the
// fields. Each prediction pushes the ions again from the start of the step, in the fields averaged
// over the step. fields.E must already come from Ohm's law. The time spent is added to `times`.
void advance_one_step(Population& ions, Fields& fields, const Grid& grid, const PlasmaParameters& parameters,
                      double dt, StepTimes& times);
