#pragma once
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace comfort {

// One piecewise-constant diffusivity segment valid for physical temperature
// T (degrees Celsius) in the half-open interval [t_low, t_high); the final
// segment also accepts its closed upper endpoint.
struct LawSegment {
    double t_low = 0.0;
    double t_high = 0.0;
    double diffusivity = 1.0;
};

// Diagnostics collected while a variable-law operator advances a run.
struct LawStats {
    double min_temperature = 0.0;
    double max_temperature = 0.0;
    bool has_temperature = false;
    std::size_t evaluations = 0;
    std::size_t segment_transitions = 0;
    std::vector<std::size_t> segment_hits; // one counter per piecewise segment
    void observe_temperature(double temperature);
    void add_segment_hit(int index);
    void merge(const LawStats& other);
};

class LawRangeError : public std::runtime_error {
public:
    explicit LawRangeError(const std::string& message) : std::runtime_error(message) {}
};

// Temperature-dependent effective diffusion coefficient law.
//
// Two declared forms are supported by the PLATE 1 extension:
//   * piecewise-constant contiguous segments ("segment t_lo t_hi D" lines),
//   * a smooth exponential curve D(T) = d_ref * exp(k*(T - t_ref))
//     ("curve d_ref k t_ref t_lo t_hi"), valid only on [t_lo, t_hi].
//
// When no law is declared the plan keeps using the constant
// Problem::diffusivity path.  A law that is constant over its whole valid
// range is treated as the degenerate case and is routed through the original
// constant-D operator so results are bit-identical to the legacy calculation.
struct DiffusivityLaw {
    bool enabled = false;
    bool smooth_curve = false;
    bool curve_declared = false;
    std::vector<LawSegment> segments;
    double d_ref = 0.12;
    double slope = 0.0;
    double t_ref = 20.0;
    double t_low = 0.0;
    double t_high = 0.0;

    bool active() const noexcept { return enabled; }
    bool is_constant() const;
    double constant_value() const;
    double range_low() const;
    double range_high() const;
    double max_diffusivity() const;
    int segment_count() const { return static_cast<int>(segments.size()); }

    // Returns the positive diffusivity at physical temperature T, or throws
    // LawRangeError when T is outside the declared valid interval.
    double diffusivity_at(double temperature) const;
    // Piecewise segment index for T; -1 for a smooth curve or out of range.
    int segment_index_at(double temperature) const;

    void validate(double ambient) const;
    std::string describe() const;
};

} // namespace comfort
