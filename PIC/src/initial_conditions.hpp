#pragma once

#include "field_solver.hpp"
#include "grid.hpp"
#include "population.hpp"

struct Setup {
    Grid grid;
    Population ions;
    Fields fields;
    PlasmaParameters parameters;
    double dt;
    int n_steps;
    int steps_between_outputs;
};

// Cold protons in a uniform B along x: no current, no pressure, no motion, so nothing should change.
Setup uniform_plasma_at_rest();

// Cold ions, warm electrons and a density ripple n = 1 + delta cos kx. The electron pressure pushes
// the ions out of the dense regions, so the ripple travels at the sound speed sqrt(T_e).
Setup ion_sound_wave();

// By = b (sin x + sin 2x) with no Bx and ions at rest: the field does not move, it fades.
// Each mode k decays as exp(-gamma t), gamma = eta k^2 + nu k^4.
Setup resistive_decay();

// Only to measure the speed of the code: many warm protons that cross cells, as in a real run.
Setup timing_run();
