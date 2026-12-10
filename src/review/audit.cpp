#include "comfort/audit.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <ostream>
#include <stdexcept>
#include <tuple>

namespace comfort {
namespace {
constexpr long double pi = 3.141592653589793238462643383279502884L;
using Key = std::pair<int,int>;
using Coefficients = std::map<Key,long double>;

long double sine_integral(int mode, double length) {
    if (mode % 2 == 0) return 0.L;
    return 2.L*length/(pi*mode);
}

long double decay_rate(const Key& key, const Problem& problem) {
    const auto x = pi*key.first/problem.width;
    const auto y = pi*key.second/problem.height;
    return problem.diffusivity * (x*x + y*y);
}

long double overlap(const Window& window, Tick time, long double decay) {
    const Tick end = std::min(time,window.end);
    if (end <= window.begin) return 0.L;
    const long double width = seconds(end-window.begin);
    const long double lag = seconds(time-end);
    return std::exp(-decay*lag) * (-std::expm1(-decay*width)) / decay;
}

Coefficients coefficients_at(const Problem& problem, Tick time) {
    if (time < 0 || time > problem.duration) throw std::out_of_range("参考时间超出计划");
    Coefficients states;
    for (const auto& mode : problem.initial) {
        Key name{mode.x,mode.y};
        states[name] += mode.amplitude * std::exp(-decay_rate(name,problem)*seconds(time));
    }
    for (const auto& window : problem.sources) {
        Key name{window.source.x,window.source.y};
        states[name] += window.source.amplitude*overlap(window,time,decay_rate(name,problem));
    }
    return states;
}

long double continuous_value(const Coefficients& values, double x, double y, const Problem& p) {
    if (x == 0. || x == p.width || y == 0. || y == p.height) return 0.L;
    long double total = 0.L;
    for (const auto& entry : values)
        total += entry.second*std::sin(pi*entry.first.first*x/p.width)*
            std::sin(pi*entry.first.second*y/p.height);
    return total;
}

long double continuous_integral(const Coefficients& values, const Problem& p) {
    long double result = 0.;
    for (const auto& entry : values) {
        result += entry.second*sine_integral(entry.first.first,p.width)*
            sine_integral(entry.first.second,p.height);
    }
    return result;
}

double max_error(const Grid& grid, const Field& state, const Coefficients& values,
                 const Problem& problem, double& rms) {
    long double squared = 0.;
    double maximum = 0.;
    for (int j = 1; j < grid.ny(); ++j) {
        for (int i = 1; i < grid.nx(); ++i) {
            const long double expected = continuous_value(values,grid.x(i),grid.y(j),problem);
            const double delta = static_cast<double>(state[grid.index(i,j)]-expected);
            maximum = std::max(maximum,std::abs(delta));
            squared += static_cast<long double>(delta)*delta;
        }
    }
    rms = static_cast<double>(std::sqrt(squared/state.size()));
    return maximum;
}

double boundary_error(const Grid& grid, const Field& field) {
    double maximum = 0.;
    for (int i = 0; i <= grid.nx(); ++i) {
        maximum = std::max(maximum,std::abs(grid.node(field,i,0)));
        maximum = std::max(maximum,std::abs(grid.node(field,i,grid.ny())));
    }
    for (int j = 0; j <= grid.ny(); ++j) {
        maximum = std::max(maximum,std::abs(grid.node(field,0,j)));
        maximum = std::max(maximum,std::abs(grid.node(field,grid.nx(),j)));
    }
    return maximum;
}

RunResult execute(const Problem& problem, const Snapshot* start) {
    Solver solver(problem);
    Auditor auditor(problem);
    RunResult result{};
    result.plan = problem;
    result.passed = true;
    const auto accept = [&](const Snapshot& snapshot) {
        auto row = auditor.inspect(snapshot);
        result.final = snapshot;
        result.maximum_error = std::max({result.maximum_error,row.max_error,row.max_sensor_error});
        result.maximum_physical_residual =
            std::max(result.maximum_physical_residual,std::abs(row.physical_residual));
        result.passed = result.passed && row.accuracy_pass;
        result.samples.push_back(std::move(row));
    };
    result.progress = start ? solver.resume(*start,accept) : solver.solve(accept);
    result.nonlinear = problem.law.active() && !problem.law.is_constant();
    result.law_stats = solver.law_statistics();
    return result;
}
} // namespace

Reference::Reference(const Problem& problem) : problem_(problem) {
    problem_.validate();
}
std::vector<Mode> Reference::modes_at(Tick time) const {
    std::vector<Mode> result;
    for (const auto& entry : coefficients_at(problem_,time))
        result.push_back({entry.first.first,entry.first.second,static_cast<double>(entry.second)});
    return result;
}
double Reference::evaluate(Tick time, double x, double y) const {
    if (!std::isfinite(x) || !std::isfinite(y) || x < 0 || y < 0 ||
        x > problem_.width || y > problem_.height) throw std::out_of_range("参考坐标超出区域");
    return static_cast<double>(continuous_value(coefficients_at(problem_,time),x,y,problem_));
}
ReferencePoint Reference::budget(Tick time) const {
    const auto original = continuous_integral(coefficients_at(problem_,0),problem_);
    const auto current = continuous_integral(coefficients_at(problem_,time),problem_);
    long double input = 0.;
    for (const auto& window : problem_.sources) {
        const Tick stop = std::min(time,window.end);
        if (stop > window.begin) {
            input += window.source.amplitude * seconds(stop-window.begin) *
                sine_integral(window.source.x,problem_.width) *
                sine_integral(window.source.y,problem_.height);
        }
    }
    return {static_cast<double>(input),static_cast<double>(current),
        static_cast<double>(original+input-current)};
}

Auditor::Auditor(const Problem& problem)
    : problem_(problem),grid_(problem_),reference_(problem_),
      initial_integral_(grid_.integral(synthesize(grid_,problem_,problem_.initial))) {}

Assessment Auditor::inspect(const Snapshot& snapshot) const {
    grid_.require_field(snapshot.field);
    if (snapshot.time < 0 || snapshot.time > problem_.duration)
        throw std::out_of_range("结果时点不属于计划");
    for (auto value : snapshot.field)
        if (!std::isfinite(value)) throw std::invalid_argument("无法核验非有限场");
    if (problem_.law.active() && !problem_.law.is_constant())
        return inspect_nonlinear(snapshot);
    Assessment row{};
    row.time = snapshot.time;
    row.steps = snapshot.steps;
    const auto coefficients = coefficients_at(problem_,snapshot.time);
    row.max_error = max_error(grid_,snapshot.field,coefficients,problem_,row.rms_error);
    row.max_boundary_error = boundary_error(grid_,snapshot.field);
    row.integral = grid_.integral(snapshot.field);
    const auto ref = reference_.budget(snapshot.time);
    row.reference_integral = ref.integral;
    row.input = snapshot.balance.input;
    row.outward = snapshot.balance.outward;
    row.reference_input = ref.excess;
    row.reference_outward = ref.outward;
    row.accounting_residual = row.integral-initial_integral_-snapshot.balance.integrated;
    row.physical_residual = row.integral-initial_integral_-row.input+row.outward;
    const auto extrema = std::minmax_element(snapshot.field.begin(),snapshot.field.end());
    row.minimum = problem_.ambient + std::min(0.,*extrema.first);
    row.maximum = problem_.ambient + std::max(0.,*extrema.second);
    for (const Sensor& sensor : problem_.sensors) {
        const double value = grid_.sample(snapshot.field,sensor.x,sensor.y);
        const double expected = static_cast<double>(continuous_value(coefficients,sensor.x,sensor.y,problem_));
        row.sensors.push_back({sensor.name,problem_.ambient+value,problem_.ambient+expected,std::abs(value-expected)});
        row.max_sensor_error = std::max(row.max_sensor_error,std::abs(value-expected));
    }
    const double energy_budget = problem_.accuracy * grid_.width()*grid_.height();
    row.accuracy_pass = row.max_error <= problem_.accuracy &&
        row.max_sensor_error <= problem_.accuracy &&
        row.max_boundary_error <= 1e-12 &&
        std::abs(row.integral-row.reference_integral) <= energy_budget &&
        std::abs(row.input-row.reference_input) <= energy_budget &&
        std::abs(row.outward-row.reference_outward) <= energy_budget &&
        std::abs(row.physical_residual) <= energy_budget &&
        std::abs(row.accounting_residual) <= 1e-10*(1.+std::abs(row.integral)+std::abs(initial_integral_));
    return row;
}

Assessment Auditor::inspect_nonlinear(const Snapshot& snapshot) const {
    Assessment row{};
    row.time = snapshot.time;
    row.steps = snapshot.steps;
    row.nonlinear = true;
    row.max_error = 0.;
    row.rms_error = grid_.rms(snapshot.field);
    row.max_sensor_error = 0.;
    row.max_boundary_error = boundary_error(grid_, snapshot.field);
    row.integral = grid_.integral(snapshot.field);
    row.reference_integral = row.integral; // 非线性规律没有内置解析参考
    row.input = snapshot.balance.input;
    row.outward = snapshot.balance.outward;
    row.reference_input = row.input;
    row.reference_outward = row.outward;
    row.accounting_residual =
        row.integral - initial_integral_ - snapshot.balance.integrated;
    row.physical_residual =
        row.integral - initial_integral_ - row.input + row.outward;
    const auto extrema = std::minmax_element(snapshot.field.begin(), snapshot.field.end());
    const double min_excess = std::min(0., *extrema.first);
    const double max_excess = std::max(0., *extrema.second);
    row.minimum = problem_.ambient + min_excess;
    row.maximum = problem_.ambient + max_excess;
    row.law_minimum = row.minimum;
    row.law_maximum = row.maximum;
    // 测点仍给出物理温度读数；独立参考数据由 nlcheck/非线性测试比对。
    for (const Sensor& sensor : problem_.sensors) {
        const double value = grid_.sample(snapshot.field, sensor.x, sensor.y);
        row.sensors.push_back({sensor.name, problem_.ambient + value,
                               problem_.ambient + value, 0.});
    }
    const double energy_budget = problem_.accuracy * grid_.width() * grid_.height();
    row.accuracy_pass = row.max_boundary_error <= 1e-12 &&
        std::isfinite(row.physical_residual) &&
        std::abs(row.accounting_residual) <= 1e-10 * (1. + std::abs(row.integral) +
                                                     std::abs(initial_integral_)) &&
        std::abs(row.physical_residual) <= energy_budget;
    return row;
}

RunResult run_problem(const Problem& problem) { return execute(problem,nullptr); }
RunResult continue_problem(const Problem& problem, const Snapshot& initial) { return execute(problem,&initial); }

void write_report(std::ostream& stream, const RunResult& result) {
    stream.imbue(std::locale::classic());
    stream << std::setprecision(12);
    stream << "grid=" << result.plan.nx << 'x' << result.plan.ny
           << " plan=" << hex_fingerprint(fingerprint(canonical_problem(result.plan))) << '\n';
    if (result.nonlinear) {
        stream << "law=" << result.plan.law.describe() << '\n';
        for (const auto& row : result.samples) {
            stream << "time_us=" << row.time << " steps=" << row.steps
                   << " integral=" << row.integral
                   << " input=" << row.input << " outward=" << row.outward
                   << " accounting_residual=" << row.accounting_residual
                   << " physical_residual=" << row.physical_residual
                   << " range=" << row.minimum << ',' << row.maximum
                   << " law_range=" << row.law_minimum << ',' << row.law_maximum
                   << " balance_pass=" << (row.accuracy_pass ? "yes" : "no") << '\n';
        }
        const auto& stats = result.law_stats;
        stream << "max_physical_residual=" << result.maximum_physical_residual
               << " steps=" << result.progress.steps
               << " stable_step_us=" << result.progress.stable_step
               << " shortened=" << result.progress.shortened
               << " source_intervals=" << result.progress.source_intervals
               << " law_tmin=" << stats.min_temperature
               << " law_tmax=" << stats.max_temperature
               << " segment_crossings=" << stats.segment_transitions;
        if (!stats.segment_hits.empty()) {
            stream << " segment_hits=";
            for (std::size_t i = 0; i < stats.segment_hits.size(); ++i) {
                if (i) stream << ',';
                stream << stats.segment_hits[i];
            }
        }
        stream << " nonlinear_balance_pass=" << (result.passed ? "yes" : "no") << '\n';
        return;
    }
    for (const auto& row : result.samples) {
        stream << "time_us=" << row.time << " steps=" << row.steps
               << " max_error=" << row.max_error << " rms_error=" << row.rms_error
               << " sensor_error=" << row.max_sensor_error << " boundary_error=" << row.max_boundary_error
               << " integral=" << row.integral << " reference_integral=" << row.reference_integral
               << " input=" << row.input << " reference_input=" << row.reference_input
               << " outward=" << row.outward << " reference_outward=" << row.reference_outward
               << " accounting_residual=" << row.accounting_residual
               << " physical_residual=" << row.physical_residual
               << " range=" << row.minimum << ',' << row.maximum
               << " accuracy_pass=" << (row.accuracy_pass ? "yes":"no") << '\n';
        for (const auto& sensor : row.sensors)
            stream << "sensor=" << sensor.name << " computed=" << sensor.computed
                   << " reference=" << sensor.expected << " error=" << sensor.absolute_error << '\n';
    }
    stream << "max_error=" << result.maximum_error
           << " max_physical_residual=" << result.maximum_physical_residual
           << " steps=" << result.progress.steps
           << " stable_step_us=" << result.progress.stable_step
           << " shortened=" << result.progress.shortened
           << " passed=" << (result.passed ? "yes":"no") << '\n';
    if (!stream) throw std::runtime_error("报告写入失败");
}
} // namespace comfort
