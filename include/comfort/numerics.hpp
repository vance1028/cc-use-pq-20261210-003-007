#pragma once
#include "comfort/grid.hpp"
#include "comfort/law.hpp"
#include <cstddef>
#include <functional>
#include <memory>

namespace comfort {
// Common surface for the constant-D fourth-order stencil and the
// temperature-dependent conservative operator.  The RK4 workspace depends
// only on this interface, so the legacy constant path keeps its exact
// arithmetic and operation order.
class DiffusionOperator {
public:
    virtual ~DiffusionOperator() = default;
    virtual void apply(const Field& field, Field& output) const = 0;
    virtual double outward_flux(const Field& field) const = 0;
    virtual Tick stable_step() const = 0;
    // Called once per accepted time step with the new field; variable-law
    // operators use it to count genuine segment crossings between states.
    virtual void note_accepted(const Field& /*field*/) const {}
    // Non-null only for operators that collect material-law diagnostics.
    virtual const LawStats* law_stats() const noexcept { return nullptr; }
};

class Laplacian : public DiffusionOperator {
public:
    Laplacian(const Grid& grid, double diffusivity);
    void apply(const Field& field, Field& output) const override;
    double rate_bound() const noexcept;
    Tick stable_step() const override;
    double outward_flux(const Field& field) const override;
private:
    const Grid& grid_;
    double diffusivity_;
    double coefficient_x_;
    double coefficient_y_;
};

// Builds the operator for a plan: the original constant-D Laplacian when no
// law is declared or the law degenerates to one constant diffusivity,
// otherwise the temperature-dependent conservative operator.
std::unique_ptr<DiffusionOperator> make_diffusion_operator(const Grid& grid,
                                                          const Problem& problem);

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
    LawStats law_statistics() const;
private:
    Problem problem_;
    Grid grid_;
    std::unique_ptr<DiffusionOperator> diffusion_;
};
} // namespace comfort
