#include "comfort/law.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace comfort {
namespace {
void require_law(bool condition, const std::string& message) {
    if (!condition) throw std::invalid_argument(message);
}

bool finite_between(double value, double low, double high) {
    return std::isfinite(value) && value >= low && value <= high;
}
} // namespace

void LawStats::observe_temperature(double temperature) {
    if (!std::isfinite(temperature))
        throw LawRangeError("温度场出现非有限温度");
    if (!has_temperature) {
        min_temperature = max_temperature = temperature;
        has_temperature = true;
    } else {
        min_temperature = std::min(min_temperature, temperature);
        max_temperature = std::max(max_temperature, temperature);
    }
}

void LawStats::add_segment_hit(int index) {
    if (index < 0) return;
    if (segment_hits.size() <= static_cast<std::size_t>(index))
        segment_hits.resize(static_cast<std::size_t>(index) + 1, 0);
    ++segment_hits[static_cast<std::size_t>(index)];
}

void LawStats::merge(const LawStats& other) {
    evaluations += other.evaluations;
    segment_transitions += other.segment_transitions;
    if (other.has_temperature) {
        if (!has_temperature) {
            min_temperature = other.min_temperature;
            max_temperature = other.max_temperature;
            has_temperature = true;
        } else {
            min_temperature = std::min(min_temperature, other.min_temperature);
            max_temperature = std::max(max_temperature, other.max_temperature);
        }
    }
    if (segment_hits.size() < other.segment_hits.size())
        segment_hits.resize(other.segment_hits.size(), 0);
    for (std::size_t i = 0; i < other.segment_hits.size(); ++i)
        segment_hits[i] += other.segment_hits[i];
}

bool DiffusivityLaw::is_constant() const {
    if (!enabled) return true; // absent law is the legacy constant material
    if (smooth_curve) return slope == 0.0;
    if (segments.empty()) return true;
    const double value = segments.front().diffusivity;
    for (const LawSegment& segment : segments)
        if (segment.diffusivity != value) return false;
    return true;
}

double DiffusivityLaw::constant_value() const {
    if (!enabled) return 0.0; // caller uses Problem::diffusivity in that case
    if (smooth_curve) return d_ref; // slope == 0 when is_constant
    return segments.front().diffusivity;
}

double DiffusivityLaw::range_low() const {
    return smooth_curve ? t_low : (segments.empty() ? 0.0 : segments.front().t_low);
}

double DiffusivityLaw::range_high() const {
    return smooth_curve ? t_high : (segments.empty() ? 0.0 : segments.back().t_high);
}

double DiffusivityLaw::max_diffusivity() const {
    if (!enabled) return 0.0;
    if (smooth_curve) {
        const double edge = slope >= 0.0 ? t_high : t_low;
        return d_ref * std::exp(slope * (edge - t_ref));
    }
    double result = 0.0;
    for (const LawSegment& segment : segments)
        result = std::max(result, segment.diffusivity);
    return result;
}

int DiffusivityLaw::segment_index_at(double temperature) const {
    if (!enabled || smooth_curve) return -1;
    for (int i = 0; i < static_cast<int>(segments.size()); ++i) {
        const LawSegment& segment = segments[static_cast<std::size_t>(i)];
        const bool last = i + 1 == static_cast<int>(segments.size());
        if (temperature >= segment.t_low &&
            (temperature < segment.t_high || (last && temperature <= segment.t_high)))
            return i;
    }
    return -1;
}

double DiffusivityLaw::diffusivity_at(double temperature) const {
    if (!enabled) return 0.0;
    if (!std::isfinite(temperature))
        throw LawRangeError("物性规律查询温度非有限");
    if (smooth_curve) {
        if (temperature < t_low || temperature > t_high) {
            std::ostringstream out;
            out << "温度 " << temperature << " 超出平滑扩散规律有效区间 [" << t_low
                << ", " << t_high << "]";
            throw LawRangeError(out.str());
        }
        const double value = d_ref * std::exp(slope * (temperature - t_ref));
        if (!std::isfinite(value) || value <= 0.0)
            throw LawRangeError("扩散系数规律产生非正或非有限值");
        return value;
    }
    const int index = segment_index_at(temperature);
    if (index < 0) {
        std::ostringstream out;
        out << "温度 " << temperature << " 超出分段扩散规律有效区间 [" << range_low()
            << ", " << range_high() << "]（分段点之间按左闭右开办理）";
        throw LawRangeError(out.str());
    }
    const double value = segments[static_cast<std::size_t>(index)].diffusivity;
    if (!std::isfinite(value) || value <= 0.0)
        throw LawRangeError("分段扩散系数必须始终为正");
    return value;
}

void DiffusivityLaw::validate(double ambient) const {
    if (!enabled) return;
    require_law(std::isfinite(ambient) && ambient >= -1000.0 && ambient <= 1000.0,
                "环境温度超出范围，无法核验物性规律边界");
    if (smooth_curve) {
        require_law(finite_between(d_ref, 1e-8, 10.0), "曲线参考扩散率超出范围");
        require_law(std::isfinite(slope) && std::abs(slope) <= 2.0,
                    "曲线温度斜率超出允许范围");
        require_law(finite_between(t_ref, -1000.0, 1000.0), "曲线参考温度超出范围");
        require_law(finite_between(t_low, -1000.0, 1000.0) &&
                        finite_between(t_high, -1000.0, 1000.0) && t_low < t_high,
                    "曲线有效温度区间无效");
        require_law(ambient >= t_low && ambient <= t_high,
                    "恒温边界温度不在扩散规律有效区间内");
        const double d_low = d_ref * std::exp(slope * (t_low - t_ref));
        const double d_high = d_ref * std::exp(slope * (t_high - t_ref));
        require_law(std::isfinite(d_low) && std::isfinite(d_high) &&
                        d_low > 0.0 && d_high > 0.0 &&
                        std::max(d_low, d_high) <= 100.0,
                    "曲线在有效区间内的扩散率超出可计算范围");
        return;
    }
    require_law(!segments.empty(), "分段扩散规律至少需要一个 segment 记录");
    double previous_high = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < segments.size(); ++i) {
        const LawSegment& segment = segments[i];
        require_law(finite_between(segment.t_low, -1000.0, 1000.0) &&
                        finite_between(segment.t_high, -1000.0, 1000.0) &&
                        segment.t_low < segment.t_high,
                    "分段温度区间无效");
        require_law(finite_between(segment.diffusivity, 1e-8, 10.0),
                    "分段扩散系数必须为正且在允许范围内");
        if (i == 0) {
            previous_high = segment.t_low;
        } else {
            require_law(segment.t_low == previous_high,
                        "分段温度区间必须首尾相接且互不重叠（分段点连续）");
        }
        previous_high = segment.t_high;
    }
    require_law(ambient >= segments.front().t_low &&
                    ambient <= segments.back().t_high,
                "恒温边界温度不在分段扩散规律有效区间内");
}

std::string DiffusivityLaw::describe() const {
    std::ostringstream out;
    out << std::setprecision(6);
    if (!enabled) return "constant";
    if (smooth_curve) {
        out << "curve D=" << d_ref << "*exp(" << slope << "*(T-" << t_ref
            << ")) valid=[" << t_low << "," << t_high << "]";
    } else {
        out << "piecewise " << segments.size() << " segment(s) [" << range_low()
            << "," << range_high() << "]";
    }
    return out.str();
}
} // namespace comfort
