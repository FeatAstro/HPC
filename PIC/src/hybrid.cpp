#include "hybrid.hpp"

#include "stopwatch.hpp"

void advance_one_step(Population& ions, Fields& fields, const Grid& grid, const PlasmaParameters& parameters,
                      double dt, StepTimes& times) {
    Stopwatch stopwatch;
    const Population ions_at_start = ions;
    times.copies += stopwatch.lap_seconds();
    Moments moments = deposit(ions, grid);
    times.particles += stopwatch.lap_seconds();

    const Fields start = fields;

    // first prediction, from the guess that the fields do not change during the step
    const VectorField B_at_end_1 = faraday(start.B, start.E, grid, dt);
    const VectorField E_at_end_1 = ohm(moments, B_at_end_1, grid, parameters);
    const Fields mid_step_1 = {average(start.E, E_at_end_1), average(start.B, B_at_end_1)};
    times.fields += stopwatch.lap_seconds();

    ions = ions_at_start;
    times.copies += stopwatch.lap_seconds();
    push(ions, mid_step_1, grid, dt);
    moments = deposit(ions, grid);
    times.particles += stopwatch.lap_seconds();

    // second prediction, from the fields of the first
    const VectorField B_at_end_2 = faraday(start.B, mid_step_1.E, grid, dt);
    const VectorField E_at_end_2 = ohm(moments, B_at_end_2, grid, parameters);
    const Fields mid_step = {average(start.E, E_at_end_2), average(start.B, B_at_end_2)};
    times.fields += stopwatch.lap_seconds();

    ions = ions_at_start;
    times.copies += stopwatch.lap_seconds();
    push(ions, mid_step, grid, dt);
    moments = deposit(ions, grid);
    times.particles += stopwatch.lap_seconds();

    // correction
    fields.B = faraday(start.B, mid_step.E, grid, dt);
    fields.E = ohm(moments, fields.B, grid, parameters);
    times.fields += stopwatch.lap_seconds();
}
