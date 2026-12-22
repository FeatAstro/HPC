#pragma once

#include <chrono>

// steady_clock only goes forward, whereas the system clock can be reset during a run.
class Stopwatch {
public:
    // Time since the previous lap (or the creation of the stopwatch); starts a new lap.
    double lap_seconds() {
        const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
        const std::chrono::duration<double> elapsed = now - lap_start;
        lap_start = now;
        return elapsed.count();
    }

private:
    std::chrono::steady_clock::time_point lap_start = std::chrono::steady_clock::now();
};
