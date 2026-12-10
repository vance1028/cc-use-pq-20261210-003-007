#include "comfort/grid.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace comfort {
namespace {
int weight(int index, int length) {
    if (index == 0 || index == length) return 1;
    return index % 2 == 0 ? 2 : 4;
}

struct Axis {
    int start;
    std::array<double,4> weights;
};

Axis interpolate(double coordinate, double spacing, int cells) {
    const double scaled = std::clamp(coordinate / spacing, 0., static_cast<double>(cells));
    if (scaled == 0.) return {0, {1., 0., 0., 0.}};
    if (scaled == cells) return {cells - 3, {0., 0., 0., 1.}};
    const int begin = std::clamp(static_cast<int>(std::floor(scaled)) - 1, 0, cells - 3);
    const double position = scaled - begin;
    Axis result{begin, {1., 1., 1., 1.}};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            if (i != j) result.weights[i] *= (position - j) / (i - j);
    return result;
}

void assert_coordinate(double coordinate, double limit) {
    if (!std::isfinite(coordinate) || coordinate < 0. || coordinate > limit)
        throw std::out_of_range("测点坐标超出区域");
}
} // namespace

Grid::Grid(const Problem& problem)
    : nx_(problem.nx), ny_(problem.ny), width_(problem.width), height_(problem.height) {
    problem.validate();
}
int Grid::nx() const noexcept { return nx_; }
int Grid::ny() const noexcept { return ny_; }
double Grid::width() const noexcept { return width_; }
double Grid::height() const noexcept { return height_; }
double Grid::dx() const noexcept { return width_ / nx_; }
double Grid::dy() const noexcept { return height_ / ny_; }
double Grid::x(int i) const noexcept { return dx() * i; }
double Grid::y(int j) const noexcept { return dy() * j; }
std::size_t Grid::size() const noexcept {
    return static_cast<std::size_t>(nx_-1) * static_cast<std::size_t>(ny_-1);
}
bool Grid::interior(int i, int j) const noexcept {
    return i > 0 && i < nx_ && j > 0 && j < ny_;
}
std::size_t Grid::index(int i, int j) const {
    if (!interior(i,j)) throw std::out_of_range("节点不在待求解区域");
    return static_cast<std::size_t>(j-1) * (nx_-1) + (i-1);
}
void Grid::require_field(const Field& field) const {
    if (field.size() != size()) throw std::invalid_argument("温度场大小与网格不一致");
}
Field Grid::empty() const { return Field(size(), 0.); }

double Grid::node(const Field& field, int i, int j) const {
    if (i < 0 || i > nx_ || j < 0 || j > ny_)
        throw std::out_of_range("网格坐标超出区域");
    return interior(i,j) ? field[index(i,j)] : 0.;
}

double Grid::reflected(const Field& field, int i, int j) const {
    double sign = 1.;
    if (i < 0) { i = -i; sign = -sign; }
    if (i > nx_) { i = 2*nx_ - i; sign = -sign; }
    if (j < 0) { j = -j; sign = -sign; }
    if (j > ny_) { j = 2*ny_ - j; sign = -sign; }
    return sign * node(field,i,j);
}

double Grid::sample(const Field& field, double px, double py) const {
    require_field(field);
    assert_coordinate(px,width_);
    assert_coordinate(py,height_);
    if (px == 0. || px == width_ || py == 0. || py == height_) return 0.;
    const auto ax = interpolate(px, dx(), nx_);
    const auto ay = interpolate(py, dy(), ny_);
    double result = 0.;
    for (int k = 0; k < 4; ++k)
        for (int l = 0; l < 4; ++l)
            result += ax.weights[k] * ay.weights[l] * node(field,ax.start+k,ay.start+l);
    return result;
}

double Grid::integral(const Field& field) const {
    require_field(field);
    long double sum = 0.;
    for (int j = 1; j < ny_; ++j)
        for (int i = 1; i < nx_; ++i)
            sum += static_cast<long double>(weight(i,nx_) * weight(j,ny_)) * node(field,i,j);
    return static_cast<double>(sum * dx() * dy() / 9.0L);
}

double Grid::rms(const Field& field) const {
    require_field(field);
    long double sum = 0.;
    for (double value : field) sum += static_cast<long double>(value) * value;
    return std::sqrt(static_cast<double>(sum / field.size()));
}

double Grid::maximum(const Field& field) const {
    require_field(field);
    double result = 0.;
    for (double value : field) result = std::max(result, std::abs(value));
    return result;
}

Field synthesize(const Grid& grid, const Problem& problem, const std::vector<Mode>& modes) {
    Field field = grid.empty();
    for (int j = 1; j < grid.ny(); ++j) {
        for (int i = 1; i < grid.nx(); ++i) {
            double total = 0.;
            for (const Mode& mode : modes)
                total += mode_value(mode, grid.x(i), grid.y(j), problem);
            if (!std::isfinite(total)) throw std::overflow_error("场值不再有限");
            field[grid.index(i,j)] = total;
        }
    }
    return field;
}

Field difference(const Field& left, const Field& right) {
    if (left.size() != right.size()) throw std::invalid_argument("温度场尺寸不同");
    Field delta(left.size());
    for (std::size_t i = 0; i < left.size(); ++i) delta[i] = left[i] - right[i];
    return delta;
}
} // namespace comfort
