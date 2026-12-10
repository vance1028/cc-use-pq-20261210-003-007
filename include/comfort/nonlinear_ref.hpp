#pragma once
#include "comfort/audit.hpp"
#include <iosfwd>
#include <string>
#include <vector>

namespace comfort {

// Independent nonlinear reference data produced by
// tools/generate_nonlinear_reference.py.  The CSV schema is:
//   # comment / metadata lines
//   kind,time_us,i,j,x,y,value
// where kind is one of:
//   node     : Richardson-extrapolated excess temperature at probe-lattice
//              indices (i,j); the lattice is nested in the study grids
//   probe    : excess temperature at a plan sensor coordinate
//   edge     : instantaneous outward boundary loss rate (K*m^2/s)
//   outward  : cumulative outward loss (K*m^2)
//   input    : cumulative local-source input (K*m^2)

struct ReferenceNode {
    Tick time = 0;
    int i = 0;
    int j = 0;
    double x = 0.;
    double y = 0.;
    double excess = 0.;
};
struct ReferenceProbe {
    Tick time = 0;
    double x = 0.;
    double y = 0.;
    double excess = 0.;
};
struct ReferenceScalar {
    Tick time = 0;
    double value = 0.;
};
struct NonlinearReference {
    int probe_lattice = 64;
    std::vector<ReferenceNode> nodes;
    std::vector<ReferenceProbe> probes;
    std::vector<ReferenceScalar> edge_rate;
    std::vector<ReferenceScalar> outward_cum;
    std::vector<ReferenceScalar> input_cum;
    const ReferenceNode* node_at(Tick time, int i, int j) const;
    const ReferenceProbe* probe_at(Tick time, double x, double y) const;
    const ReferenceScalar* scalar_at(const std::vector<ReferenceScalar>& values,
                                     Tick time) const;
};

NonlinearReference load_nonlinear_reference(const std::string& path);
NonlinearReference read_nonlinear_reference(std::istream& stream);

struct NonlinearGridRow {
    int nx = 0;
    int ny = 0;
    std::size_t steps = 0;
    double linf_error = 0.;
    double rms_error = 0.;
    double probe_max_error = 0.;
    double flux_rate_error = 0.;
    double outward_cum_error = 0.;
    double input_cum_error = 0.;
    double observed_order = 0.;
    bool reference_pass = false;
};
struct NonlinearStudy {
    std::vector<NonlinearGridRow> rows;
    bool convergence_pass = false;
    bool reference_pass = false;
    double convergence_threshold = 3.0;
};

// Runs the nonlinear plan on each requested even grid (time step refined like
// run_study) and compares internal nodes, sensor probes and edge/balance
// fluxes against the independent reference.
NonlinearStudy run_nonlinear_study(const Problem& plan,
                                  const NonlinearReference& reference,
                                  const std::vector<int>& grid_sizes);
void write_nonlinear_study(std::ostream& stream, const NonlinearStudy& study);

} // namespace comfort
