#pragma once
#include "comfort/grid.hpp"
#include <cstddef>
#include <functional>

namespace comfort {
class Laplacian {
public:
    Laplacian(const Grid& grid, double diffusivity);
    void apply(const Field& field, Field& output) const;
    double rate_bound() const noexcept;
    Tick stable_step() const;
    double outward_flux(const Field& field) const;
private:
    const Grid& grid_;
    double diffusivity_;
    double coefficient_x_;
    double coefficient_y_;
};
struct Balance {
    double input = 0.;
    double outward = 0.;
    double integrated = 0.;
};
struct Snapshot {
    Tick time;
    Field field;
    Balance balance;
    std::size_t steps;
};
struct Progress {
    std::size_t steps = 0;
    std::size_t shortened = 0;
    std::size_t source_intervals = 0;
    Tick stable_step = 0;
};
using SnapshotHandler = std::function<void(const Snapshot&)>;
using StepHandler = std::function<void(Tick, Tick)>;
class Solver {
public:
    explicit Solver(const Problem& problem);
    Progress solve(const SnapshotHandler& output, const StepHandler& step = {}) const;
    Progress resume(const Snapshot& initial, const SnapshotHandler& output, const StepHandler& step = {}) const;
    const Grid& grid() const noexcept;
private:
    Problem problem_;
    Grid grid_;
    Laplacian laplacian_;
};
} // namespace comfort
