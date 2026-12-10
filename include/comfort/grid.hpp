#pragma once
#include "comfort/problem.hpp"
#include <vector>

namespace comfort {
using Field = std::vector<double>;

class Grid {
public:
    explicit Grid(const Problem& problem);
    int nx() const noexcept;
    int ny() const noexcept;
    double width() const noexcept;
    double height() const noexcept;
    double dx() const noexcept;
    double dy() const noexcept;
    double x(int i) const noexcept;
    double y(int j) const noexcept;
    std::size_t size() const noexcept;
    std::size_t index(int i, int j) const;
    bool interior(int i, int j) const noexcept;
    double node(const Field& field, int i, int j) const;
    double reflected(const Field& field, int i, int j) const;
    double sample(const Field& field, double x, double y) const;
    double integral(const Field& field) const;
    double rms(const Field& field) const;
    double maximum(const Field& field) const;
    void require_field(const Field& field) const;
    Field empty() const;
private:
    int nx_, ny_;
    double width_, height_;
};

Field synthesize(const Grid& grid, const Problem& problem, const std::vector<Mode>& modes);
Field difference(const Field& left, const Field& right);
} // namespace comfort
