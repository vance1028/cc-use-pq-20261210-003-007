#pragma once
#include "comfort/numerics.hpp"
#include <string>
#include <vector>

namespace comfort {
struct ReferencePoint {
    double excess;
    double integral;
    double outward;
};

class Reference {
public:
    explicit Reference(const Problem& problem);
    std::vector<Mode> modes_at(Tick time) const;
    double evaluate(Tick time, double x, double y) const;
    ReferencePoint budget(Tick time) const;
private:
    Problem problem_;
};

struct SensorReading {
    std::string name;
    double computed;
    double expected;
    double absolute_error;
};
struct Assessment {
    Tick time;
    std::size_t steps;
    double max_error;
    double rms_error;
    double max_sensor_error;
    double max_boundary_error;
    double integral;
    double reference_integral;
    double input;
    double outward;
    double reference_input;
    double reference_outward;
    double accounting_residual;
    double physical_residual;
    double minimum;
    double maximum;
    bool nonlinear = false;
    double law_minimum = 0.;
    double law_maximum = 0.;
    std::size_t segment_crossings = 0;
    std::vector<SensorReading> sensors;
    bool accuracy_pass;
};
class Auditor {
public:
    explicit Auditor(const Problem& problem);
    Assessment inspect(const Snapshot& snapshot) const;
private:
    Assessment inspect_nonlinear(const Snapshot& snapshot) const;
    Problem problem_;
    Grid grid_;
    Reference reference_;
    double initial_integral_;
};

struct RunResult {
    Problem plan;
    std::vector<Assessment> samples;
    Snapshot final;
    Progress progress;
    double maximum_error;
    double maximum_physical_residual;
    bool passed;
    bool nonlinear = false;
    LawStats law_stats;
};
RunResult run_problem(const Problem& problem);
RunResult continue_problem(const Problem& problem, const Snapshot& initial);
void write_report(std::ostream& stream, const RunResult& result);
} // namespace comfort
