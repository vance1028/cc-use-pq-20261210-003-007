#pragma once
#include "comfort/audit.hpp"
#include <iosfwd>
#include <vector>
namespace comfort {
struct StudyRow {
    int nx;
    int ny;
    std::size_t steps;
    double final_linf;
    double final_rms;
    double maximum_error;
    double final_integral;
    double final_flux_error;
    double observed_order;
    bool accuracy_pass;
};
struct Study {
    std::vector<StudyRow> rows;
    bool convergence_pass;
    bool accuracy_pass;
};
Study run_study(const Problem& problem, const std::vector<int>& grid_sizes);
void write_study(std::ostream& stream, const Study& study);
struct PairReading {
    std::string name;
    double baseline;
    double candidate;
    double difference;
};
struct Comparison {
    double baseline_integral;
    double candidate_integral;
    double baseline_outward;
    double candidate_outward;
    std::vector<PairReading> sensors;
    bool both_accurate;
};
Comparison compare_runs(const RunResult& baseline, const RunResult& candidate);
void write_comparison(std::ostream& stream, const Comparison& comparison);
} // namespace comfort
