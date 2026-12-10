#pragma once
#include "comfort/numerics.hpp"
#include <array>
#include <vector>

namespace comfort {

// Conservative fourth-order finite-difference operator for
//   u_t = div( D(T_a + u) * grad u ) + q
// on the node-centred grid with homogeneous Dirichlet excess boundaries.
//
// Face fluxes use a fourth-order symmetric half-node gradient away from
// the boundaries and fifth-point one-sided fourth-order gradients on the
// two boundary-adjacent faces (weights built from Lagrange derivatives at
// construction).  The coefficient is evaluated at the arithmetic-mean face
// temperature from the plan's DiffusivityLaw.  The boundary loss rate uses
// the same fourth-order one-sided edge derivatives and Simpson quadrature
// as the constant Laplacian, multiplied by D(T_ambient).
class VariableLaplacian : public DiffusionOperator {
public:
    VariableLaplacian(const Grid& grid, const DiffusivityLaw& law, double ambient);
    void apply(const Field& field, Field& output) const override;
    double outward_flux(const Field& field) const override;
    void note_accepted(const Field& field) const override;
    double rate_bound() const noexcept;
    Tick stable_step() const override;
    const LawStats* law_stats() const noexcept override { return &stats_; }

private:
    struct FaceStencil {
        int span;                 // number of node weights (4 or 5)
        std::array<double, 5> w; // dimensionless weights, gradient = (1/delta)*sum w*u
    };
    const Grid& grid_;
    DiffusivityLaw law_;
    double ambient_;
    double boundary_diffusivity_;
    double hx_;
    double hy_;
    double rate_bound_;
    FaceStencil interior_face_;  // symmetric 4-point half-face
    FaceStencil west_face_;       // one-sided at x = hx/2
    FaceStencil east_face_;      // one-sided at x = (nx-1/2)*hx
    FaceStencil south_face_;
    FaceStencil north_face_;
    FaceStencil value_interior_;  // 4th-order midpoint value interpolation
    FaceStencil value_boundary_;  // one-sided face value interpolation
    std::vector<double> first_boundary_w_;   // 4th-order one-sided first derivative at node 1
    std::vector<double> second_boundary_w5_; // one-sided second derivative, 5 nodes
    std::vector<double> second_boundary_w6_; // one-sided second derivative, 6 nodes
    mutable LawStats stats_;
    mutable std::vector<int> last_segment_;

    double x_face_gradient(const Field& field, int face_i, int j) const;
    double y_face_gradient(const Field& field, int face_j, int i) const;
    double x_face_value(const Field& field, int face_i, int j) const;
    double y_face_value(const Field& field, int face_j, int i) const;
    double x_face_flux(const Field& field, int face_i, int j) const;
    double y_face_flux(const Field& field, int face_j, int i) const;
};

} // namespace comfort
