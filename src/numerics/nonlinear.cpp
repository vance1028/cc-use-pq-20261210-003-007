#include "comfort/nonlinear.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace comfort {
namespace {

// Weights w_k for  D^r u(x_p h) ~= h^{-r} sum_k w_k u(k h)  with the
// stencil node positions k (0..m-1) and evaluation at node p.  Solves the
// moment system sum_k w_k (k-p)^q = r! * [q == r], q = 0..m-1.
std::vector<double> derivative_weights(const std::vector<double>& positions,
                                     int evaluation_node, int order) {
    const int m = static_cast<int>(positions.size());
    std::vector<std::vector<long double>> matrix(
        m, std::vector<long double>(m + 1, 0.L));
    for (int q = 0; q < m; ++q) {
        for (int k = 0; k < m; ++k) {
            const long double offset =
                static_cast<long double>(positions[static_cast<std::size_t>(k)]) -
                static_cast<long double>(evaluation_node);
            long double power = 1.L;
            for (int d = 0; d < q; ++d) power *= offset;
            matrix[q][k] = power;
        }
        long double factorial = 1.L;
        for (int d = 2; d <= order; ++d) factorial *= static_cast<long double>(d);
        matrix[q][m] = (q == order ? factorial : 0.L);
    }
    for (int col = 0; col < m; ++col) {
        int pivot = col;
        for (int row = col + 1; row < m; ++row)
            if (std::abs(matrix[row][col]) > std::abs(matrix[pivot][col])) pivot = row;
        if (std::abs(matrix[pivot][col]) < 1e-30L)
            throw std::invalid_argument("边界导数权值矩阵奇异");
        std::swap(matrix[pivot], matrix[col]);
        for (int row = col + 1; row < m; ++row) {
            const long double factor = matrix[row][col] / matrix[col][col];
            for (int k = col; k <= m; ++k)
                matrix[row][k] -= factor * matrix[col][k];
        }
    }
    std::vector<double> weights(m, 0.0);
    for (int row = m - 1; row >= 0; --row) {
        long double value = matrix[row][m];
        for (int k = row + 1; k < m; ++k)
            value -= matrix[row][k] * static_cast<long double>(weights[static_cast<std::size_t>(k)]);
        weights[static_cast<std::size_t>(row)] =
            static_cast<double>(value / matrix[row][row]);
    }
    return weights;
}
} // namespace

VariableLaplacian::VariableLaplacian(const Grid& grid, const DiffusivityLaw& law,
                                     double ambient)
    : grid_(grid), law_(law), ambient_(ambient),
      boundary_diffusivity_(law.diffusivity_at(ambient)),
      hx_(grid.dx()), hy_(grid.dy()) {
    law_.validate(ambient_);
    if (!(boundary_diffusivity_ > 0.0) || !std::isfinite(boundary_diffusivity_))
        throw std::invalid_argument("边界温度处的扩散系数必须为正");

    // Symmetric fourth-order half-face gradient:
    // g at (i+1/2)h = (u_{i-1} - 27 u_i + 27 u_{i+1} - u_{i+2}) / (24 h).
    interior_face_.span = 4;
    interior_face_.w.fill(0.0);
    interior_face_.w[0] = 1.0 / 24.0;
    interior_face_.w[1] = -27.0 / 24.0;
    interior_face_.w[2] = 27.0 / 24.0;
    interior_face_.w[3] = -1.0 / 24.0;

    // Fifth-point one-sided fourth-order derivative at xi = 1/2 using nodes
    // xi = 0..4; weights are Lagrange basis derivatives L_k'(1/2).
    const std::array<double, 5> boundary_weights = {
        -11.0 / 12.0, 17.0 / 24.0, 3.0 / 8.0, -5.0 / 24.0, 1.0 / 24.0};
    for (FaceStencil* stencil : {&west_face_, &east_face_, &south_face_, &north_face_}) {
        stencil->span = 5;
        stencil->w.fill(0.0);
        for (int k = 0; k < 5; ++k) stencil->w[static_cast<std::size_t>(k)] = boundary_weights[static_cast<std::size_t>(k)];
    }

    // Fourth-order midpoint value interpolation at (i+1/2)h from nodes
    // i-1..i+2: u_face = (-u_{i-1} + 9 u_i + 9 u_{i+1} - u_{i+2}) / 16.
    value_interior_.span = 4;
    value_interior_.w.fill(0.0);
    value_interior_.w[0] = -1.0 / 16.0;
    value_interior_.w[1] = 9.0 / 16.0;
    value_interior_.w[2] = 9.0 / 16.0;
    value_interior_.w[3] = -1.0 / 16.0;
    // One-sided fourth-order(+ ) face value at xi=1/2 from nodes 0..4,
    // Lagrange basis values L_k(1/2) = [35,140,-70,28,-5]/128.
    const std::array<double, 5> value_weights = {
        35.0 / 128.0, 140.0 / 128.0, -70.0 / 128.0, 28.0 / 128.0, -5.0 / 128.0};
    value_boundary_.span = 5;
    value_boundary_.w.fill(0.0);
    for (int k = 0; k < 5; ++k)
        value_boundary_.w[static_cast<std::size_t>(k)] = value_weights[static_cast<std::size_t>(k)];

    // Consistent one-sided derivatives at the first/last interior node
    // (evaluation at node 1 of the boundary stencil; mirrored at the far edge).
    first_boundary_w_ = derivative_weights({0., 1., 2., 3., 4.}, 1, 1);
    second_boundary_w5_ = derivative_weights({0., 1., 2., 3., 4.}, 1, 2);
    second_boundary_w6_ = derivative_weights({0., 1., 2., 3., 4., 5.}, 1, 2);

    const double dmax = law_.max_diffusivity();
    if (!std::isfinite(dmax) || dmax <= 0.0)
        throw std::invalid_argument("非线性规律的最大扩散率无效");
    if (law_.smooth_curve) {
        // Row-sum bound of the fourth-order node second-derivative stencil
        // used by the expanded smooth-law path (matches Laplacian::rate_bound).
        rate_bound_ = 64.0 * dmax *
                      (1.0 / (12.0 * hx_ * hx_) + 1.0 / (12.0 * hy_ * hy_));
    } else {
        const double interior_abs = 56.0 / 24.0; // sum |interior weights|
        const double boundary_abs = 2.25;       // sum |boundary weights|
        auto face_abs_x = [&](int face_i) {
            return (face_i == 0 || face_i == grid_.nx() - 1) ? boundary_abs : interior_abs;
        };
        auto face_abs_y = [&](int face_j) {
            return (face_j == 0 || face_j == grid_.ny() - 1) ? boundary_abs : interior_abs;
        };
        double row_x = 0.0;
        for (int i = 1; i < grid_.nx(); ++i)
            row_x = std::max(row_x, dmax / (hx_ * hx_) *
                                        (face_abs_x(i) + face_abs_x(i - 1)));
        double row_y = 0.0;
        for (int j = 1; j < grid_.ny(); ++j)
            row_y = std::max(row_y, dmax / (hy_ * hy_) *
                                        (face_abs_y(j) + face_abs_y(j - 1)));
        rate_bound_ = row_x + row_y;
    }
    if (!std::isfinite(rate_bound_) || rate_bound_ <= 0.0)
        throw std::invalid_argument("非线性算子稳定界无效");
    last_segment_.assign(grid_.size(), -1);
    stats_.segment_hits.assign(static_cast<std::size_t>(std::max(0, law_.segment_count())), 0);
}

double VariableLaplacian::x_face_gradient(const Field& field, int face_i, int j) const {
    if (face_i == 0) {
        double gradient = 0.0;
        for (int k = 0; k < west_face_.span; ++k)
            gradient += west_face_.w[static_cast<std::size_t>(k)] *
                        grid_.node(field, k, j);
        return gradient / hx_;
    }
    if (face_i == grid_.nx() - 1) {
        // Mirrored stencil: s = nx - x; u_x = -(1/h) d u / d s.
        double gradient = 0.0;
        for (int k = 0; k < east_face_.span; ++k)
            gradient += east_face_.w[static_cast<std::size_t>(k)] *
                        grid_.node(field, grid_.nx() - k, j);
        return -gradient / hx_;
    }
    double gradient = 0.0;
    for (int k = 0; k < interior_face_.span; ++k)
        gradient += interior_face_.w[static_cast<std::size_t>(k)] *
                     grid_.node(field, face_i - 1 + k, j);
    return gradient / hx_;
}

double VariableLaplacian::x_face_value(const Field& field, int face_i, int j) const {
    if (face_i == 0) {
        double value = 0.0;
        for (int k = 0; k < value_boundary_.span; ++k)
            value += value_boundary_.w[static_cast<std::size_t>(k)] *
                     grid_.node(field, k, j);
        return value;
    }
    if (face_i == grid_.nx() - 1) {
        double value = 0.0;
        for (int k = 0; k < value_boundary_.span; ++k)
            value += value_boundary_.w[static_cast<std::size_t>(k)] *
                     grid_.node(field, grid_.nx() - k, j);
        return value;
    }
    double value = 0.0;
    for (int k = 0; k < value_interior_.span; ++k)
        value += value_interior_.w[static_cast<std::size_t>(k)] *
                 grid_.node(field, face_i - 1 + k, j);
    return value;
}

double VariableLaplacian::y_face_gradient(const Field& field, int face_j, int i) const {
    if (face_j == 0) {
        double gradient = 0.0;
        for (int k = 0; k < south_face_.span; ++k)
            gradient += south_face_.w[static_cast<std::size_t>(k)] *
                        grid_.node(field, i, k);
        return gradient / hy_;
    }
    if (face_j == grid_.ny() - 1) {
        double gradient = 0.0;
        for (int k = 0; k < north_face_.span; ++k)
            gradient += north_face_.w[static_cast<std::size_t>(k)] *
                        grid_.node(field, i, grid_.ny() - k);
        return -gradient / hy_;
    }
    double gradient = 0.0;
    for (int k = 0; k < interior_face_.span; ++k)
        gradient += interior_face_.w[static_cast<std::size_t>(k)] *
                     grid_.node(field, i, face_j - 1 + k);
    return gradient / hy_;
}

double VariableLaplacian::y_face_value(const Field& field, int face_j, int i) const {
    if (face_j == 0) {
        double value = 0.0;
        for (int k = 0; k < value_boundary_.span; ++k)
            value += value_boundary_.w[static_cast<std::size_t>(k)] *
                     grid_.node(field, i, k);
        return value;
    }
    if (face_j == grid_.ny() - 1) {
        double value = 0.0;
        for (int k = 0; k < value_boundary_.span; ++k)
            value += value_boundary_.w[static_cast<std::size_t>(k)] *
                     grid_.node(field, i, grid_.ny() - k);
        return value;
    }
    double value = 0.0;
    for (int k = 0; k < value_interior_.span; ++k)
        value += value_interior_.w[static_cast<std::size_t>(k)] *
                 grid_.node(field, i, face_j - 1 + k);
    return value;
}

double VariableLaplacian::x_face_flux(const Field& field, int face_i, int j) const {
    const double gradient = x_face_gradient(field, face_i, j);
    const double face_temperature = ambient_ + x_face_value(field, face_i, j);
    return law_.diffusivity_at(face_temperature) * gradient;
}

double VariableLaplacian::y_face_flux(const Field& field, int face_j, int i) const {
    const double gradient = y_face_gradient(field, face_j, i);
    const double face_temperature = ambient_ + y_face_value(field, face_j, i);
    return law_.diffusivity_at(face_temperature) * gradient;
}

void VariableLaplacian::apply(const Field& field, Field& output) const {
    grid_.require_field(field);
    grid_.require_field(output);
    if (&field == &output) throw std::invalid_argument("空间运算不允许原地覆盖");
    for (int j = 1; j < grid_.ny(); ++j) {
        for (int i = 1; i < grid_.nx(); ++i) {
            const std::size_t index = grid_.index(i, j);
            const double temperature = ambient_ + field[index];
            stats_.observe_temperature(temperature);
            if (!law_.smooth_curve) {
                const int segment = law_.segment_index_at(temperature);
                if (segment < 0) law_.diffusivity_at(temperature); // throws explicit range error
                stats_.add_segment_hit(segment);
            }
            double divergence;
            if (law_.smooth_curve) {
                // Expanded node-centred form div(D(T) grad u)
                //   = D(T) * Laplacian(u) + D'(T) * |grad u|^2
                // for the analytic exponential curve D(T)=d0 exp(k(T-tref)),
                // D'(T) = k D(T).  Interior nodes use the same fourth-order
                // centered stencils as the constant Laplacian; the first and
                // last interior rows use consistent one-sided closures (the
                // nonlinear solution is not odd-symmetric across the boundary,
                // so reflected ghosts would only be second-order there).
                const double D = law_.diffusivity_at(temperature);
                const double D_prime = law_.slope * D;
                const int nx = grid_.nx();
                const int ny = grid_.ny();
                auto second_x = [&](int ii, int jj) {
                    if (ii >= 2 && ii <= nx - 2) {
                        auto t = [&](int offset) {
                            return grid_.node(field, ii + offset, jj);
                        };
                        return (-t(-2) + 16. * t(-1) - 30. * t(0) +
                                16. * t(1) - t(2)) / (12. * hx_ * hx_);
                    }
                    const std::vector<double>& w =
                        (nx >= 6 ? second_boundary_w6_ : second_boundary_w5_);
                    const int width = static_cast<int>(w.size());
                    double sum = 0.;
                    if (ii == 1) {
                        for (int k = 0; k < width; ++k)
                            sum += w[static_cast<std::size_t>(k)] *
                                   grid_.node(field, k, jj);
                    } else { // ii == nx - 1, mirrored stencil
                        for (int k = 0; k < width; ++k)
                            sum += w[static_cast<std::size_t>(k)] *
                                   grid_.node(field, nx - k, jj);
                    }
                    return sum / (hx_ * hx_);
                };
                auto second_y = [&](int ii, int jj) {
                    if (jj >= 2 && jj <= ny - 2) {
                        auto t = [&](int offset) {
                            return grid_.node(field, ii, jj + offset);
                        };
                        return (-t(-2) + 16. * t(-1) - 30. * t(0) +
                                16. * t(1) - t(2)) / (12. * hy_ * hy_);
                    }
                    const std::vector<double>& w =
                        (ny >= 6 ? second_boundary_w6_ : second_boundary_w5_);
                    const int width = static_cast<int>(w.size());
                    double sum = 0.;
                    if (jj == 1) {
                        for (int k = 0; k < width; ++k)
                            sum += w[static_cast<std::size_t>(k)] *
                                   grid_.node(field, ii, k);
                    } else { // jj == ny - 1, mirrored
                        for (int k = 0; k < width; ++k)
                            sum += w[static_cast<std::size_t>(k)] *
                                   grid_.node(field, ii, ny - k);
                    }
                    return sum / (hy_ * hy_);
                };
                auto first_x = [&](int ii, int jj) {
                    if (ii >= 2 && ii <= nx - 2) {
                        auto t = [&](int offset) {
                            return grid_.node(field, ii + offset, jj);
                        };
                        return (t(-2) - 8. * t(-1) + 8. * t(1) - t(2)) /
                               (12. * hx_);
                    }
                    double sum = 0.;
                    if (ii == 1) {
                        for (int k = 0; k < 5; ++k)
                            sum += first_boundary_w_[static_cast<std::size_t>(k)] *
                                   grid_.node(field, k, jj);
                        return sum / hx_;
                    }
                    for (int k = 0; k < 5; ++k)
                        sum += first_boundary_w_[static_cast<std::size_t>(k)] *
                               grid_.node(field, nx - k, jj);
                    return -sum / hx_; // mirror flips the first derivative sign
                };
                auto first_y = [&](int ii, int jj) {
                    if (jj >= 2 && jj <= ny - 2) {
                        auto t = [&](int offset) {
                            return grid_.node(field, ii, jj + offset);
                        };
                        return (t(-2) - 8. * t(-1) + 8. * t(1) - t(2)) /
                               (12. * hy_);
                    }
                    double sum = 0.;
                    if (jj == 1) {
                        for (int k = 0; k < 5; ++k)
                            sum += first_boundary_w_[static_cast<std::size_t>(k)] *
                                   grid_.node(field, ii, k);
                        return sum / hy_;
                    }
                    for (int k = 0; k < 5; ++k)
                        sum += first_boundary_w_[static_cast<std::size_t>(k)] *
                               grid_.node(field, ii, ny - k);
                    return -sum / hy_;
                };
                const double laplacian_u = second_x(i, j) + second_y(i, j);
                const double gradient_squared =
                    first_x(i, j) * first_x(i, j) + first_y(i, j) * first_y(i, j);
                divergence = D * laplacian_u + D_prime * gradient_squared;
            } else {
                // Conservative flux form for piecewise-constant laws with
                // temperature jumps: face coefficients are selected from the
                // effective temperature range at every RK stage.
                divergence =
                    (x_face_flux(field, i, j) - x_face_flux(field, i - 1, j)) / hx_ +
                    (y_face_flux(field, j, i) - y_face_flux(field, j - 1, i)) / hy_;
            }
            if (!std::isfinite(divergence))
                throw std::overflow_error("非线性空间算子产生非有限数");
            output[index] = divergence;
            ++stats_.evaluations;
        }
    }
}

void VariableLaplacian::note_accepted(const Field& field) const {
    grid_.require_field(field);
    if (law_.smooth_curve) return;
    for (int j = 1; j < grid_.ny(); ++j) {
        for (int i = 1; i < grid_.nx(); ++i) {
            const std::size_t index = grid_.index(i, j);
            const int segment = law_.segment_index_at(ambient_ + field[index]);
            if (segment < 0) law_.diffusivity_at(ambient_ + field[index]);
            if (last_segment_[index] != -1 && last_segment_[index] != segment)
                ++stats_.segment_transitions;
            last_segment_[index] = segment;
        }
    }
}

double VariableLaplacian::rate_bound() const noexcept { return rate_bound_; }

Tick VariableLaplacian::stable_step() const {
    const double ticks = 2.6 / (rate_bound_ * seconds_per_tick);
    if (!(ticks >= 1.)) throw std::invalid_argument("最小时间单位已大于稳定步长");
    if (ticks >= static_cast<double>(std::numeric_limits<Tick>::max() / 2))
        return std::numeric_limits<Tick>::max() / 2;
    return static_cast<Tick>(std::floor(ticks));
}

double VariableLaplacian::outward_flux(const Field& field) const {
    grid_.require_field(field);
    auto derivative_x = [&](int j, bool far) {
        const int extent = grid_.nx();
        auto take = [&](int distance) {
            const int coordinate = far ? extent - distance : distance;
            return grid_.node(field, coordinate, j);
        };
        const double delta = grid_.dx();
        return (48. * take(1) - 36. * take(2) + 16. * take(3) - 3. * take(4)) /
               (12. * delta);
    };
    auto derivative_y = [&](int i, bool far) {
        const int extent = grid_.ny();
        auto take = [&](int distance) {
            const int coordinate = far ? extent - distance : distance;
            return grid_.node(field, i, coordinate);
        };
        const double delta = grid_.dy();
        return (48. * take(1) - 36. * take(2) + 16. * take(3) - 3. * take(4)) /
               (12. * delta);
    };
    auto integrate_edge = [](int cells, double delta, auto evaluate) {
        long double sum = 0.;
        for (int n = 0; n <= cells; ++n) {
            const int weight = n == 0 || n == cells ? 1 : (n % 2 == 0 ? 2 : 4);
            sum += static_cast<long double>(weight) * evaluate(n);
        }
        return static_cast<double>(sum * delta / 3.L);
    };
    const double vertical = integrate_edge(grid_.ny(), grid_.dy(), [&](int j) {
        return derivative_x(j, false) + derivative_x(j, true);
    });
    const double horizontal = integrate_edge(grid_.nx(), grid_.dx(), [&](int i) {
        return derivative_y(i, false) + derivative_y(i, true);
    });
    return boundary_diffusivity_ * (vertical + horizontal);
}

std::unique_ptr<DiffusionOperator> make_diffusion_operator(const Grid& grid,
                                                          const Problem& problem) {
    if (!problem.law.active() || problem.law.is_constant()) {
        const double diffusivity = problem.law.active()
            ? problem.law.constant_value() : problem.diffusivity;
        return std::make_unique<Laplacian>(grid, diffusivity);
    }
    return std::make_unique<VariableLaplacian>(grid, problem.law, problem.ambient);
}
} // namespace comfort
