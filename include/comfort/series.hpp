#pragma once
#include "comfort/audit.hpp"
#include <iosfwd>
namespace comfort {
struct TimeRow {
    Tick time;
    bool qualified;
    double integral_difference;
    double outward_difference;
    double max_sensor_difference;
    std::vector<SensorReading> differences;
};
struct TimeComparison {
    std::vector<TimeRow> rows;
    double max_difference;
    double mean_absolute_integral_difference;
    Tick largest_difference_time;
    bool all_qualified;
};
TimeComparison inspect_series(const RunResult& a,const RunResult& b);
void write_series(std::ostream& stream,const TimeComparison& series);
struct TemporalRow {
    Tick requested_step;
    Tick allowed_step;
    std::size_t steps;
    double discrete_error;
    double reference_error;
    double order;
};
std::vector<TemporalRow> temporal_study(const Problem& problem,const std::vector<Tick>& steps);
void write_temporal(std::ostream& stream,const std::vector<TemporalRow>& rows);
} // namespace comfort
