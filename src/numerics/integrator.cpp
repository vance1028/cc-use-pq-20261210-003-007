#include "comfort/numerics.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace comfort {
namespace {
constexpr std::size_t max_steps = 2000000;
constexpr long double max_work = 1200000000.L;

class Workspace {
public:
    Workspace(const Grid& grid, const DiffusionOperator& laplacian)
        : grid_(grid), laplacian_(laplacian), scratch_(grid.empty()), source_(grid.empty()),
          k_{grid.empty(),grid.empty(),grid.empty(),grid.empty()} {}

    void set_source(Field source) {
        grid_.require_field(source);
        source_ = std::move(source);
        source_integral_ = grid_.integral(source_);
    }

    void advance(Field& field, double dt, Balance& balance) {
        const double old_flux = laplacian_.outward_flux(field);
        derivative(field,k_[0]);
        stage(field,k_[0],0.5*dt);
        const double middle_a = laplacian_.outward_flux(scratch_);
        derivative(scratch_,k_[1]);
        stage(field,k_[1],0.5*dt);
        const double middle_b = laplacian_.outward_flux(scratch_);
        derivative(scratch_,k_[2]);
        stage(field,k_[2],dt);
        const double final_flux = laplacian_.outward_flux(scratch_);
        derivative(scratch_,k_[3]);

        for (std::size_t i = 0; i < field.size(); ++i) {
            const double delta = (k_[0][i] + 2.*k_[1][i] + 2.*k_[2][i] + k_[3][i]) * dt / 6.;
            scratch_[i] = delta;
            field[i] += delta;
            if (!std::isfinite(field[i])) throw std::overflow_error("时间推进产生非有限数");
        }
        balance.integrated += grid_.integral(scratch_);
        balance.input += source_integral_ * dt;
        balance.outward += (old_flux + 2.*middle_a + 2.*middle_b + final_flux) * dt / 6.;
    }
private:
    const Grid& grid_;
    const DiffusionOperator& laplacian_;
    Field scratch_;
    Field source_;
    std::array<Field,4> k_;
    double source_integral_ = 0.;

    void derivative(const Field& field, Field& result) {
        laplacian_.apply(field,result);
        for (std::size_t i = 0; i < field.size(); ++i) result[i] += source_[i];
    }

    void stage(const Field& field, const Field& k, double scale) {
        for (std::size_t i = 0; i < field.size(); ++i)
            scratch_[i] = field[i] + scale*k[i];
    }
};

void verify_start(const Problem& problem, const Grid& grid, const Snapshot& start) {
    grid.require_field(start.field);
    if (!std::binary_search(problem.outputs.begin(),problem.outputs.end(),start.time))
        throw std::invalid_argument("起始时刻须是计划的输出时点");
    for (double value : start.field)
        if (!std::isfinite(value)) throw std::invalid_argument("起始场存在非有限数");
    for (auto value : {start.balance.input,start.balance.outward,start.balance.integrated})
        if (!std::isfinite(value)) throw std::invalid_argument("起始热量记录无效");
    if (start.steps > max_steps) throw std::invalid_argument("起始步数超出限制");
}

std::size_t estimate_steps(const Problem& problem, Tick at, Tick step) {
    auto events = problem.events();
    std::size_t result = 0;
    for (auto next : events) {
        if (next <= at) continue;
        const auto count = static_cast<std::uint64_t>((next-at-1)/step)+1;
        if (count > max_steps-result) throw std::length_error("运行步数预算超限");
        result += static_cast<std::size_t>(count);
        at = next;
    }
    return result;
}
} // namespace

Solver::Solver(const Problem& problem)
    : problem_(problem), grid_(problem_),
      diffusion_(make_diffusion_operator(grid_, problem_)) {}
const Grid& Solver::grid() const noexcept { return grid_; }

LawStats Solver::law_statistics() const {
    const LawStats* stats = diffusion_->law_stats();
    return stats == nullptr ? LawStats{} : *stats;
}

Progress Solver::solve(const SnapshotHandler& output, const StepHandler& step) const {
    return resume({0,synthesize(grid_, problem_, problem_.initial),{},0},output,step);
}

Progress Solver::resume(const Snapshot& initial, const SnapshotHandler& output,
                        const StepHandler& step) const {
    verify_start(problem_,grid_,initial);
    Progress progress;
    progress.steps = initial.steps;
    progress.stable_step = std::min(problem_.max_step,diffusion_->stable_step());
    const std::size_t count = estimate_steps(problem_,initial.time,progress.stable_step);
    if (count > max_steps-progress.steps ||
        static_cast<long double>(count) * grid_.size() > max_work)
        throw std::length_error("网格与步数的组合工作量超限");
    Workspace workspace(grid_,*diffusion_);
    Field value = initial.field;
    Balance balance = initial.balance;
    Tick at = initial.time;
    output(initial);
    diffusion_->note_accepted(initial.field);

    for (Tick next : problem_.events()) {
        if (next <= at) continue;
        workspace.set_source(synthesize(grid_,problem_,active_sources(problem_,at)));
        ++progress.source_intervals;
        while (at < next) {
            const Tick length = std::min(progress.stable_step,next-at);
            if (length < progress.stable_step) ++progress.shortened;
            if (step) step(at,length);
            try {
                workspace.advance(value,seconds(length),balance);
            } catch (const LawRangeError& error) {
                throw LawRangeError("推进至 t=" + std::to_string(at) +
                                   " us 的时间步时物性规律失效: " + error.what());
            }
            ++progress.steps;
            at += length;
            diffusion_->note_accepted(value);
        }
        if (std::binary_search(problem_.outputs.begin(),problem_.outputs.end(),at))
            output({at,value,balance,progress.steps});
    }
    return progress;
}
} // namespace comfort
