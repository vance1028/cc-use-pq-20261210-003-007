#pragma once
#include "comfort/law.hpp"
#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

namespace comfort {
using Tick = std::int64_t;
constexpr double seconds_per_tick = 1e-6;
constexpr int max_cells = 256;
constexpr std::size_t max_modes = 256;
constexpr std::size_t max_windows = 1024;
constexpr std::size_t max_outputs = 1024;

struct Mode {
    int x;
    int y;
    double amplitude;
};
struct Window {
    Tick begin;
    Tick end;
    Mode source;
};
struct Sensor {
    std::string name;
    double x;
    double y;
};
struct Problem {
    double width = 1.0;
    double height = 1.0;
    double diffusivity = 0.1;
    double ambient = 20.0;
    int nx = 16;
    int ny = 16;
    Tick duration = 10000;
    Tick max_step = 100;
    double accuracy = 0.02;
    DiffusivityLaw law;
    std::vector<Mode> initial;
    std::vector<Window> sources;
    std::vector<Tick> outputs;
    std::vector<Sensor> sensors;
    void validate() const;
    std::vector<Tick> events() const;
};

Problem read_problem(std::istream& stream);
Problem load_problem(const std::string& path);
void write_problem(std::ostream& stream, const Problem& problem);
std::string canonical_problem(const Problem& problem);
std::vector<Mode> active_sources(const Problem& problem, Tick at);
double seconds(Tick ticks);
std::uint64_t fingerprint(const std::string& bytes);
std::string hex_fingerprint(std::uint64_t number);
double mode_value(const Mode& mode, double x, double y, const Problem& problem);
double mode_decay(const Mode& mode, const Problem& problem);
} // namespace comfort
