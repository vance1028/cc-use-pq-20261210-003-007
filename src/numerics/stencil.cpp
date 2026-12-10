#include "comfort/numerics.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <limits>
#include <stdexcept>

namespace comfort {
namespace {
double second(const Grid& grid, const Field& field, int i, int j, bool x_axis) {
    auto take = [&](int offset) {
        return grid.reflected(field, i + (x_axis ? offset : 0), j + (x_axis ? 0 : offset));
    };
    return -take(-2) + 16.*take(-1) - 30.*take(0) + 16.*take(1) - take(2);
}

double derivative(const Grid& grid, const Field& field, int index, bool x_axis, bool far) {
    const int extent = x_axis ? grid.nx() : grid.ny();
    auto take = [&](int distance) {
        const int coordinate = far ? extent-distance : distance;
        return x_axis ? grid.node(field,coordinate,index) : grid.node(field,index,coordinate);
    };
    const double delta = x_axis ? grid.dx() : grid.dy();
    return (48.*take(1) - 36.*take(2) + 16.*take(3) - 3.*take(4)) / (12.*delta);
}

template<class Function>
double integrate_edge(int cells, double delta, Function evaluate) {
    long double sum = 0.;
    for (int n = 0; n <= cells; ++n) {
        const int w = n == 0 || n == cells ? 1 : n%2 == 0 ? 2 : 4;
        sum += static_cast<long double>(w) * evaluate(n);
    }
    return static_cast<double>(sum * delta / 3.L);
}
} // namespace

Laplacian::Laplacian(const Grid& grid, double diffusivity)
    : grid_(grid), diffusivity_(diffusivity),
      coefficient_x_(diffusivity/(12.*grid.dx()*grid.dx())),
      coefficient_y_(diffusivity/(12.*grid.dy()*grid.dy())) {
    if (!std::isfinite(diffusivity) || diffusivity <= 0.)
        throw std::invalid_argument("扩散率须为正");
}

void Laplacian::apply(const Field& field, Field& output) const {
    grid_.require_field(field);
    grid_.require_field(output);
    if (&field == &output) throw std::invalid_argument("空间运算不允许原地覆盖");
    for (int j = 1; j < grid_.ny(); ++j) {
        for (int i = 1; i < grid_.nx(); ++i) {
            output[grid_.index(i,j)] =
                coefficient_x_ * second(grid_,field,i,j,true) +
                coefficient_y_ * second(grid_,field,i,j,false);
        }
    }
}

double Laplacian::rate_bound() const noexcept {
    return 64. * (coefficient_x_ + coefficient_y_);
}

Tick Laplacian::stable_step() const {
    const double ticks = 2.6 / (rate_bound() * seconds_per_tick);
    if (!(ticks >= 1.)) throw std::invalid_argument("最小时间单位已大于稳定步长");
    if (ticks >= static_cast<double>(std::numeric_limits<Tick>::max()/2))
        return std::numeric_limits<Tick>::max()/2;
    return static_cast<Tick>(std::floor(ticks));
}

double Laplacian::outward_flux(const Field& field) const {
    grid_.require_field(field);
    const double vertical = integrate_edge(grid_.ny(), grid_.dy(), [&](int j) {
        return derivative(grid_,field,j,true,false) + derivative(grid_,field,j,true,true);
    });
    const double horizontal = integrate_edge(grid_.nx(), grid_.dx(), [&](int i) {
        return derivative(grid_,field,i,false,false) + derivative(grid_,field,i,false,true);
    });
    return diffusivity_ * (vertical + horizontal);
}
} // namespace comfort
