#include "comfort/nonlinear_ref.hpp"
#include "comfort/nonlinear.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>

namespace comfort {
namespace {
void require_ref(bool condition, const std::string& message) {
    if (!condition) throw std::invalid_argument("非线性参考数据无效: " + message);
}

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::string current;
    for (char c : line) {
        if (c == ',') {
            fields.push_back(current);
            current.clear();
        } else if (c != '\r') {
            current.push_back(c);
        }
    }
    fields.push_back(current);
    return fields;
}

double parse_double(const std::string& text) {
    std::istringstream stream(text);
    stream.imbue(std::locale::classic());
    double value = 0.;
    require_ref(static_cast<bool>(stream >> value) && std::isfinite(value),
                "无法解析数值 " + text);
    return value;
}

Tick parse_tick(const std::string& text) {
    std::istringstream stream(text);
    stream.imbue(std::locale::classic());
    long long value = 0;
    require_ref(static_cast<bool>(stream >> value), "无法解析时间 " + text);
    return static_cast<Tick>(value);
}

double order_ratio(double earlier, double later, int old_cells, int new_cells) {
    if (earlier <= 1e-13 && later <= 1e-13) return 4.;
    if (earlier <= 0. || later <= 0.) return 0.;
    return std::log(earlier / later) /
           std::log(static_cast<double>(new_cells) / old_cells);
}
} // namespace

const ReferenceNode* NonlinearReference::node_at(Tick time, int i, int j) const {
    for (const ReferenceNode& node : nodes)
        if (node.time == time && node.i == i && node.j == j) return &node;
    return nullptr;
}

const ReferenceProbe* NonlinearReference::probe_at(Tick time, double x, double y) const {
    const ReferenceProbe* best = nullptr;
    double best_distance = 1e-9;
    for (const ReferenceProbe& probe : probes) {
        if (probe.time != time) continue;
        const double distance = std::hypot(probe.x - x, probe.y - y);
        if (distance < best_distance) {
            best_distance = distance;
            best = &probe;
        }
    }
    return best;
}

const ReferenceScalar* NonlinearReference::scalar_at(
    const std::vector<ReferenceScalar>& values, Tick time) const {
    for (const ReferenceScalar& value : values)
        if (value.time == time) return &value;
    return nullptr;
}

NonlinearReference read_nonlinear_reference(std::istream& stream) {
    NonlinearReference reference;
    std::string line;
    bool header_seen = false;
    std::size_t line_number = 0;
    while (std::getline(stream, line)) {
        ++line_number;
        if (!line.empty() && line.front() == '#') {
            const std::string marker = "probe_lattice=";
            const auto position = line.find(marker);
            if (position != std::string::npos)
                reference.probe_lattice = static_cast<int>(
                    parse_double(line.substr(position + marker.size())));
            continue;
        }
        if (line.empty()) continue;
        const std::vector<std::string> fields = split_csv(line);
        if (!header_seen) {
            require_ref(fields.size() == 7 && fields[0] == "kind" &&
                            fields[1] == "time_us" && fields[2] == "i" &&
                            fields[3] == "j" && fields[4] == "x" &&
                            fields[5] == "y" && fields[6] == "value",
                        "CSV 表头不符合 comfort 非线性参考格式");
            header_seen = true;
            continue;
        }
        require_ref(fields.size() == 7, "第 " + std::to_string(line_number) +
                                            " 行字段数不为 7");
        const std::string& kind = fields[0];
        const Tick time = parse_tick(fields[1]);
        if (kind == "node") {
            ReferenceNode node;
            node.time = time;
            node.i = static_cast<int>(parse_double(fields[2]));
            node.j = static_cast<int>(parse_double(fields[3]));
            node.x = parse_double(fields[4]);
            node.y = parse_double(fields[5]);
            node.excess = parse_double(fields[6]);
            reference.nodes.push_back(node);
        } else if (kind == "probe") {
            ReferenceProbe probe;
            probe.time = time;
            probe.x = parse_double(fields[4]);
            probe.y = parse_double(fields[5]);
            probe.excess = parse_double(fields[6]);
            reference.probes.push_back(probe);
        } else if (kind == "edge") {
            reference.edge_rate.push_back({time, parse_double(fields[6])});
        } else if (kind == "outward") {
            reference.outward_cum.push_back({time, parse_double(fields[6])});
        } else if (kind == "input") {
            reference.input_cum.push_back({time, parse_double(fields[6])});
        } else {
            throw std::invalid_argument("非线性参考数据含未知记录类型 " + kind);
        }
    }
    require_ref(header_seen, "参考 CSV 缺少表头");
    require_ref(!reference.nodes.empty() && !reference.edge_rate.empty(),
                "参考数据缺少 node 或 edge 记录");
    require_ref(reference.probe_lattice >= 4 && reference.probe_lattice <= 512,
                "probe_lattice 无效");
    return reference;
}

NonlinearReference load_nonlinear_reference(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("无法打开非线性参考数据: " + path);
    return read_nonlinear_reference(file);
}

NonlinearStudy run_nonlinear_study(const Problem& input,
                                  const NonlinearReference& reference,
                                  const std::vector<int>& grid_sizes) {
    input.validate();
    require_ref(grid_sizes.size() >= 3 && grid_sizes.size() <= 8,
                "收敛验证需三至八个网格层级");
    for (std::size_t i = 0; i < grid_sizes.size(); ++i) {
        require_ref(grid_sizes[i] >= 4 && grid_sizes[i] <= max_cells &&
                        grid_sizes[i] % 2 == 0,
                    "无效网格层级");
        if (i) require_ref(grid_sizes[i] > grid_sizes[i - 1], "网格层级必须增大");
        require_ref(reference.probe_lattice % grid_sizes[i] == 0,
                    "参考探针晶格必须被每个研究网格整除");
    }
    NonlinearStudy study;
    double previous_rms = 0.;
    int old_cells = 0;
    for (int cells : grid_sizes) {
        Problem trial = input;
        trial.nx = trial.ny = cells;
        Grid grid(trial);
        auto operator_ = make_diffusion_operator(grid, trial);
        trial.max_step = std::min(
            input.max_step,
            std::max<Tick>(1, operator_->stable_step() / 8));
        const RunResult run = run_problem(trial);
        const Assessment& last = run.samples.back();
        const Tick final_time = run.final.time;

        double linf = 0.;
        long double squared = 0.;
        for (int j = 0; j <= cells; ++j) {
            for (int i = 0; i <= cells; ++i) {
                const double computed = grid.node(run.final.field, i, j);
                const int pi = i * (reference.probe_lattice / cells);
                const int pj = j * (reference.probe_lattice / cells);
                const ReferenceNode* expected = reference.node_at(final_time, pi, pj);
                require_ref(expected != nullptr,
                            "参考数据缺少终点节点 (" + std::to_string(pi) + "," +
                                std::to_string(pj) + ")");
                const double delta = computed - expected->excess;
                linf = std::max(linf, std::abs(delta));
                if (i > 0 && i < cells && j > 0 && j < cells)
                    squared += static_cast<long double>(delta) * delta;
            }
        }
        const double rms = static_cast<double>(
            std::sqrt(squared / static_cast<long double>((cells - 1) * (cells - 1))));

        double probe_max = 0.;
        for (std::size_t s = 0; s < run.samples.size(); ++s) {
            const Assessment& row = run.samples[s];
            for (std::size_t k = 0; k < trial.sensors.size(); ++k) {
                const Sensor& sensor = trial.sensors[k];
                const SensorReading& reading = row.sensors[k];
                const ReferenceProbe* expected =
                    reference.probe_at(row.time, sensor.x, sensor.y);
                if (expected != nullptr) {
                    const double computed_excess = reading.computed - trial.ambient;
                    probe_max = std::max(probe_max,
                                         std::abs(computed_excess - expected->excess));
                }
            }
        }

        const double computed_rate = operator_->outward_flux(run.final.field);
        const ReferenceScalar* ref_rate = reference.scalar_at(reference.edge_rate,
                                                             final_time);
        require_ref(ref_rate != nullptr, "参考数据缺少终点边缘通量");
        const double flux_rate_error = std::abs(computed_rate - ref_rate->value);

        double outward_error = 0.;
        double input_error = 0.;
        for (const Assessment& row : run.samples) {
            if (const ReferenceScalar* expected =
                    reference.scalar_at(reference.outward_cum, row.time))
                outward_error = std::max(outward_error, std::abs(row.outward - expected->value));
            if (const ReferenceScalar* expected =
                    reference.scalar_at(reference.input_cum, row.time))
                input_error = std::max(input_error, std::abs(row.input - expected->value));
        }

        const double slope = old_cells ? order_ratio(previous_rms, rms, old_cells, cells) : 0.;
        const double temperature_budget = input.accuracy;
        const double energy_budget = input.accuracy * input.width * input.height;
        const bool row_pass = linf <= temperature_budget &&
                              probe_max <= temperature_budget &&
                              flux_rate_error <= 1e-3 * (1. + std::abs(ref_rate->value)) &&
                              outward_error <= energy_budget &&
                              input_error <= energy_budget &&
                              run.passed;
        study.rows.push_back({cells, cells, last.steps, linf, rms, probe_max,
                               flux_rate_error, outward_error, input_error,
                               slope, row_pass});
        if (old_cells && slope < study.convergence_threshold)
            study.convergence_pass = false;
        previous_rms = rms;
        old_cells = cells;
    }
    study.convergence_pass = study.rows.size() >= 3 &&
        std::all_of(study.rows.begin() + 1, study.rows.end(),
                    [&](const NonlinearGridRow& row) {
                        return row.observed_order >= study.convergence_threshold;
                    });
    study.reference_pass = study.rows.back().reference_pass;
    return study;
}

void write_nonlinear_study(std::ostream& stream, const NonlinearStudy& study) {
    stream.imbue(std::locale::classic());
    stream << std::setprecision(12);
    for (const NonlinearGridRow& row : study.rows) {
        stream << "cells=" << row.nx << " steps=" << row.steps
               << " linf=" << row.linf_error << " rms=" << row.rms_error
               << " probe_max=" << row.probe_max_error
               << " flux_rate_error=" << row.flux_rate_error
               << " outward_cum_error=" << row.outward_cum_error
               << " input_cum_error=" << row.input_cum_error
               << " order=" << row.observed_order
               << " passed=" << (row.reference_pass ? "yes" : "no") << '\n';
    }
    stream << "nl_convergence_pass=" << (study.convergence_pass ? "yes" : "no") << '\n';
    stream << "nl_reference_pass=" << (study.reference_pass ? "yes" : "no") << '\n';
}
} // namespace comfort
