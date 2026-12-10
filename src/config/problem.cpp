#include "comfort/problem.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace comfort {
namespace {
constexpr double pi = 3.1415926535897932384626433832795;
constexpr Tick max_time = 1000000000;
constexpr double max_value = 1.0e6;
constexpr std::size_t max_lines = 5000;
constexpr std::size_t max_line = 4096;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::invalid_argument(message);
}

bool valid_number(double value, double low, double high) {
    return std::isfinite(value) && value >= low && value <= high;
}

void check_mode(const Mode& mode, const Problem& problem) {
    require(mode.x >= 1 && mode.y >= 1, "模态编号必须为正");
    require(mode.x < problem.nx && mode.y < problem.ny, "模态超出网格分辨率");
    require(valid_number(mode.amplitude, -max_value, max_value), "模态系数无效");
}

bool valid_name(const std::string& name) {
    return !name.empty() && name.size() <= 48 &&
        std::all_of(name.begin(), name.end(), [](unsigned char c) {
            return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
                (c >= '0' && c <= '9') || c == '_' || c == '-';
        });
}

template<class... T>
void parse(std::istringstream& line, T&... args) {
    require((static_cast<bool>(line >> args) && ...), "参数数量或类型有误");
    std::string trail;
    require(!(line >> trail), "参数行有多余字段");
}

struct Reader {
    Problem value;
    std::set<std::string> single;
    bool started = false;
    bool finished = false;
    bool curve_seen = false;

    void once(const std::string& name) {
        require(single.insert(name).second, "重复参数 " + name);
    }

    void consume(const std::string& text) {
        std::istringstream line(text);
        line.imbue(std::locale::classic());
        std::string tag;
        if (!(line >> tag) || tag.front() == '#') return;
        require(!finished, "END 之后存在数据");
        if (!started) {
            int version = 0;
            parse(line, version);
            require(tag == "PLATE" && version == 1, "不支持的计划格式");
            started = true;
            return;
        }
        if (tag == "domain") {
            once(tag);
            parse(line, value.width, value.height);
        } else if (tag == "grid") {
            once(tag);
            parse(line, value.nx, value.ny);
        } else if (tag == "material") {
            once(tag);
            parse(line, value.diffusivity, value.ambient);
        } else if (tag == "segment") {
            LawSegment segment{};
            parse(line, segment.t_low, segment.t_high, segment.diffusivity);
            value.law.enabled = true;
            value.law.smooth_curve = false;
            value.law.segments.push_back(segment);
        } else if (tag == "curve") {
            require(!curve_seen, "重复参数 curve");
            curve_seen = true;
            double d_ref = 0., slope = 0., t_ref = 0., t_low = 0., t_high = 0.;
            parse(line, d_ref, slope, t_ref, t_low, t_high);
            value.law.enabled = true;
            value.law.smooth_curve = true;
            value.law.curve_declared = true;
            value.law.d_ref = d_ref;
            value.law.slope = slope;
            value.law.t_ref = t_ref;
            value.law.t_low = t_low;
            value.law.t_high = t_high;
        } else if (tag == "time") {
            once(tag);
            parse(line, value.duration, value.max_step);
        } else if (tag == "accuracy") {
            once(tag);
            parse(line, value.accuracy);
        } else if (tag == "mode") {
            Mode mode{};
            parse(line, mode.x, mode.y, mode.amplitude);
            value.initial.push_back(mode);
        } else if (tag == "source") {
            Window window{};
            parse(line, window.begin, window.end, window.source.x, window.source.y,
                  window.source.amplitude);
            value.sources.push_back(window);
        } else if (tag == "output") {
            Tick output = 0;
            parse(line, output);
            value.outputs.push_back(output);
        } else if (tag == "sensor") {
            Sensor sensor{};
            parse(line, sensor.name, sensor.x, sensor.y);
            value.sensors.push_back(sensor);
        } else if (tag == "END") {
            parse(line);
            finished = true;
        } else {
            throw std::invalid_argument("未知计划字段 " + tag);
        }
    }
};
} // namespace

void Problem::validate() const {
    require(valid_number(width, 0.01, 100.0) && valid_number(height, 0.01, 100.0),
            "板材尺寸超出范围");
    require(valid_number(diffusivity, 1e-8, 10.0), "热扩散率超出范围");
    require(valid_number(ambient, -1000.0, 1000.0), "环境温度超出范围");
    require(!(law.curve_declared && !law.segments.empty()),
            "segment 分段规律与 curve 平滑规律不能同时声明");
    law.validate(ambient);
    require(nx >= 4 && nx <= max_cells && nx % 2 == 0 &&
            ny >= 4 && ny <= max_cells && ny % 2 == 0, "网格须为偶数且在允许范围");
    require(duration > 0 && duration <= max_time && max_step > 0 && max_step <= duration,
            "试验时长或最大步长无效");
    require(valid_number(accuracy, 1e-10, 100.0), "误差预算无效");
    require(initial.size() <= max_modes && sources.size() <= max_windows, "空间模态或热源窗口过多");
    require(!outputs.empty() && outputs.size() <= max_outputs, "计划需要输出时点");
    require(outputs.front() == 0 && outputs.back() == duration, "输出时点必须包含起点与终点");
    require(std::adjacent_find(outputs.begin(), outputs.end(),
            [](Tick a, Tick b) { return a >= b; }) == outputs.end(), "输出时点须严格递增");
    for (const Mode& mode : initial) check_mode(mode, *this);
    for (const Window& window : sources) {
        require(window.begin >= 0 && window.begin < window.end && window.end <= duration,
                "源项有效时段有误");
        check_mode(window.source, *this);
    }
    require(sensors.size() <= max_outputs, "测点过多");
    std::set<std::string> names;
    for (const Sensor& sensor : sensors) {
        require(valid_name(sensor.name) && names.insert(sensor.name).second, "测点名称无效或重复");
        require(valid_number(sensor.x, 0., width) && valid_number(sensor.y, 0., height), "测点在板材之外");
    }
    std::set<std::pair<int,int>> modes;
    for (const Mode& mode : initial) modes.emplace(mode.x, mode.y);
    for (const Window& window : sources) modes.emplace(window.source.x, window.source.y);
    require(modes.size() <= max_modes, "不同模态过多");
    const auto nodes = static_cast<std::uint64_t>(nx - 1) * (ny - 1);
    require(nodes * static_cast<std::uint64_t>(outputs.size()) <= 20000000ULL,
            "档案空间预算超出范围");
}

std::vector<Tick> Problem::events() const {
    std::vector<Tick> result = outputs;
    for (const Window& window : sources) {
        result.push_back(window.begin);
        result.push_back(window.end);
    }
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
}

Problem read_problem(std::istream& stream) {
    Reader reader;
    std::string line;
    std::size_t number = 0;
    while (std::getline(stream, line)) {
        ++number;
        require(number <= max_lines && line.size() <= max_line, "计划输入超出限制");
        try {
            reader.consume(line);
        } catch (const std::invalid_argument& error) {
            throw std::invalid_argument("第 " + std::to_string(number) + " 行: " + error.what());
        }
    }
    require(stream.eof() && !stream.bad(), "读取计划失败");
    require(reader.started && reader.finished && reader.single.size() == 5, "计划字段不完整");
    reader.value.validate();
    return reader.value;
}

Problem load_problem(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("无法打开计划: " + path);
    return read_problem(file);
}

void write_problem(std::ostream& stream, const Problem& problem) {
    problem.validate();
    stream.imbue(std::locale::classic());
    stream << std::setprecision(std::numeric_limits<double>::max_digits10);
    stream << "PLATE 1\n"
           << "domain " << problem.width << ' ' << problem.height << '\n'
           << "grid " << problem.nx << ' ' << problem.ny << '\n'
           << "material " << problem.diffusivity << ' ' << problem.ambient << '\n';
    if (problem.law.enabled) {
        if (problem.law.smooth_curve) {
            stream << "curve " << problem.law.d_ref << ' ' << problem.law.slope << ' '
                   << problem.law.t_ref << ' ' << problem.law.t_low << ' '
                   << problem.law.t_high << '\n';
        } else {
            for (const LawSegment& segment : problem.law.segments)
                stream << "segment " << segment.t_low << ' ' << segment.t_high << ' '
                       << segment.diffusivity << '\n';
        }
    }
    stream << "time " << problem.duration << ' ' << problem.max_step << '\n'
           << "accuracy " << problem.accuracy << '\n';
    for (const auto& mode : problem.initial)
        stream << "mode " << mode.x << ' ' << mode.y << ' ' << mode.amplitude << '\n';
    for (const auto& window : problem.sources)
        stream << "source " << window.begin << ' ' << window.end << ' ' << window.source.x
               << ' ' << window.source.y << ' ' << window.source.amplitude << '\n';
    for (Tick output : problem.outputs) stream << "output " << output << '\n';
    for (const auto& sensor : problem.sensors)
        stream << "sensor " << sensor.name << ' ' << sensor.x << ' ' << sensor.y << '\n';
    stream << "END\n";
    if (!stream) throw std::runtime_error("写入计划失败");
}

std::string canonical_problem(const Problem& problem) {
    std::ostringstream stream;
    write_problem(stream, problem);
    return stream.str();
}

std::vector<Mode> active_sources(const Problem& problem, Tick at) {
    std::map<std::pair<int,int>, double> sums;
    for (const Window& window : problem.sources) {
        if (window.begin <= at && at < window.end)
            sums[{window.source.x, window.source.y}] += window.source.amplitude;
    }
    std::vector<Mode> result;
    for (const auto& pair : sums) {
        if (pair.second != 0.)
            result.push_back({pair.first.first, pair.first.second, pair.second});
    }
    return result;
}

double seconds(Tick ticks) {
    return static_cast<double>(ticks) * seconds_per_tick;
}

std::uint64_t fingerprint(const std::string& bytes) {
    std::uint64_t state = 14695981039346656037ULL;
    for (unsigned char byte : bytes) {
        state ^= byte;
        state *= 1099511628211ULL;
    }
    return state;
}

std::string hex_fingerprint(std::uint64_t number) {
    std::ostringstream stream;
    stream << std::hex << std::setw(16) << std::setfill('0') << number;
    return stream.str();
}

double mode_value(const Mode& mode, double x, double y, const Problem& problem) {
    return mode.amplitude * std::sin(pi * mode.x * x / problem.width) *
        std::sin(pi * mode.y * y / problem.height);
}

double mode_decay(const Mode& mode, const Problem& problem) {
    const double wave_x = pi * mode.x / problem.width;
    const double wave_y = pi * mode.y / problem.height;
    return problem.diffusivity * (wave_x * wave_x + wave_y * wave_y);
}
} // namespace comfort
