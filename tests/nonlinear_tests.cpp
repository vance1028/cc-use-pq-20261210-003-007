#include "test.hpp"
#include "comfort/law.hpp"
#include "comfort/nonlinear.hpp"
#include "comfort/nonlinear_ref.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace comfort;
using namespace testing;

constexpr double PI = 3.14159265358979323846;

#ifndef COMFORT_FIXTURE_DIR
#define COMFORT_FIXTURE_DIR "../fixtures"
#endif

static std::string fixture_path(const std::string& name) {
    return std::string(COMFORT_FIXTURE_DIR) + "/" + name;
}

TEST(nonlinear_law_parsing_and_validation) {
    auto p = load_problem(fixture_path("nonlinear_smooth.plate"));
    REQUIRE(p.law.enabled);
    REQUIRE(p.law.smooth_curve);
    near(p.law.d_ref, 0.12, 1e-15);
    near(p.law.slope, 0.08, 1e-15);
    near(p.law.diffusivity_at(20.0), 0.12, 1e-15);
    REQUIRE(p.law.diffusivity_at(22.5) > 0.12);
    auto roundtrip = canonical_problem(p);
    REQUIRE(roundtrip.find("curve 0.12") != std::string::npos);
    std::istringstream recovered_stream(roundtrip);
    auto recovered = read_problem(recovered_stream);
    REQUIRE(canonical_problem(recovered) == roundtrip);

    auto seg = load_problem(fixture_path("nonlinear_segmented.plate"));
    REQUIRE(seg.law.enabled);
    REQUIRE(!seg.law.smooth_curve);
    REQUIRE(seg.law.segments.size() == 3);
    near(seg.law.diffusivity_at(20.0), 0.08, 0.);
    near(seg.law.diffusivity_at(24.0), 0.18, 0.); // 分段点左闭右开归上段
    near(seg.law.diffusivity_at(31.0), 0.34, 0.);
    near(seg.law.diffusivity_at(44.0), 0.34, 0.); // 末段上端闭合
    REQUIRE(seg.law.segment_index_at(23.999) == 0);
    REQUIRE(seg.law.segment_index_at(24.0) == 1);
    REQUIRE(seg.law.segment_index_at(31.0) == 2);
    bool threw = false;
    try { seg.law.diffusivity_at(44.0001); } catch (const LawRangeError&) { threw = true; }
    REQUIRE(threw);

    // 非正 D、区间不连续、环境温度越界都必须拒绝。
    auto bad = seg;
    bad.law.segments[1].diffusivity = 0.0;
    rejects([&]{ bad.validate(); });
    bad = seg;
    bad.law.segments[1].t_low = 25.0;
    rejects([&]{ bad.validate(); });
    bad = seg;
    bad.ambient = 100.0;
    rejects([&]{ bad.validate(); });
}

TEST(nonlinear_constant_law_matches_legacy) {
    auto legacy = example();
    legacy.nx = legacy.ny = 16;
    legacy.max_step = 64;
    legacy.outputs = {0, 3500, 6000, 9000};
    auto declared = legacy;
    declared.law.enabled = true;
    declared.law.smooth_curve = false;
    declared.law.segments = {{0.0, 100.0, legacy.diffusivity}};
    REQUIRE(declared.law.is_constant());
    auto a = run_problem(legacy);
    auto b = run_problem(declared);
    REQUIRE(a.passed);
    REQUIRE(b.passed);
    REQUIRE(b.nonlinear == false); // 常值规律走原有算子路径
    REQUIRE(b.final.field == a.final.field);
    near(b.final.balance.input, a.final.balance.input, 0.);
    near(b.final.balance.outward, a.final.balance.outward, 0.);
    near(b.final.balance.integrated, a.final.balance.integrated, 0.);

    // 平滑曲线退化为 k=0 的常值时同样相合。
    auto curve_const = legacy;
    curve_const.law.enabled = true;
    curve_const.law.smooth_curve = true;
    curve_const.law.curve_declared = true;
    curve_const.law.d_ref = legacy.diffusivity;
    curve_const.law.slope = 0.0;
    curve_const.law.t_ref = 20.0;
    curve_const.law.t_low = -100.0;
    curve_const.law.t_high = 200.0;
    auto c = run_problem(curve_const);
    REQUIRE(c.final.field == a.final.field);
}

TEST(nonlinear_segmented_balance_and_crossings) {
    auto p = load_problem(fixture_path("nonlinear_segmented.plate"));
    auto result = run_problem(p);
    REQUIRE(result.nonlinear);
    REQUIRE(result.passed);
    REQUIRE(result.samples.size() == p.outputs.size());
    for (const auto& row : result.samples) {
        REQUIRE(row.accuracy_pass);
        REQUIRE(std::abs(row.accounting_residual) < 1e-10);
        REQUIRE(std::abs(row.physical_residual) < p.accuracy * p.width * p.height);
    }
    REQUIRE(result.law_stats.segment_transitions > 0);
    REQUIRE(result.law_stats.max_temperature > 31.0);
    REQUIRE(result.law_stats.min_temperature >= 16.0);
    REQUIRE(result.law_stats.segment_hits.size() == 3);
    // 报告包含显式的非线性通过标记与分段穿越计数。
    std::ostringstream report;
    write_report(report, result);
    const std::string text = report.str();
    REQUIRE(text.find("nonlinear_balance_pass=yes") != std::string::npos);
    REQUIRE(text.find("segment_crossings=") != std::string::npos);
}

TEST(nonlinear_range_violation_is_explicit) {
    auto p = load_problem(fixture_path("nonlinear_segmented.plate"));
    // 边界温度 20 仍在规律区间内，但初始峰值约 23.6 超过规律上限 23，
    // 首个 RK 阶段查询物性时必须显式抛出 LawRangeError。
    p.law.segments.clear();
    p.law.segments.push_back({15.0, 20.0, 0.08});
    p.law.segments.push_back({20.0, 22.0, 0.18});
    p.law.segments.push_back({22.0, 23.0, 0.34});
    bool caught = false;
    std::string message;
    try {
        run_problem(p);
    } catch (const LawRangeError& error) {
        caught = true;
        message = error.what();
    }
    REQUIRE(caught);
    REQUIRE(message.find("有效区间") != std::string::npos);
}

TEST(nonlinear_smooth_reference_and_convergence) {
    auto p = load_problem(fixture_path("nonlinear_smooth.plate"));
    auto reference = load_nonlinear_reference(fixture_path("nonlinear_smooth.ref.csv"));
    REQUIRE(reference.probe_lattice == 128);
    REQUIRE(!reference.nodes.empty());
    auto study = run_nonlinear_study(p, reference, {16, 32, 64});
    REQUIRE(study.rows.size() == 3);
    for (const auto& row : study.rows) {
        std::cout << "nl-test cells=" << row.nx << " linf=" << row.linf_error
                  << " rms=" << row.rms_error << " probe=" << row.probe_max_error
                  << " flux_err=" << row.flux_rate_error
                  << " out_err=" << row.outward_cum_error
                  << " order=" << row.observed_order << " pass=" << row.reference_pass << "\n";
    }
    REQUIRE(study.reference_pass);
    REQUIRE(study.convergence_pass);
    REQUIRE(study.rows[2].rms_error < study.rows[1].rms_error);
    REQUIRE(study.rows[1].observed_order >= 3.0);
    REQUIRE(study.rows[2].observed_order >= 3.0);
}

TEST(nonlinear_asan_crossing_scenario) {
    // 与 ASan 验收同一计划：热源启停前后温度多次跨越 24.5/28.5 分段点。
    auto p = load_problem(fixture_path("nonlinear_asan_cross.plate"));
    auto result = run_problem(p);
    REQUIRE(result.nonlinear);
    REQUIRE(result.passed);
    REQUIRE(result.law_stats.segment_transitions > 100);
    REQUIRE(result.law_stats.max_temperature > 28.5);
    REQUIRE(result.law_stats.min_temperature >= 15.0);
    double max_before_start = 0.;
    for (const Assessment& row : result.samples)
        if (row.time <= 1500) max_before_start = std::max(max_before_start, row.maximum);
    REQUIRE(max_before_start < 24.5);
    REQUIRE(result.samples.back().maximum > 27.0);
    std::ostringstream report;
    write_report(report, result);
    const std::string text = report.str();
    REQUIRE(text.find("segment_crossings=") != std::string::npos);
    REQUIRE(text.find("nonlinear_balance_pass=yes") != std::string::npos);
}

TEST(nonlinear_operator_fourth_order_manufactured) {
    // 对平滑指数规律与给定正弦场，直接核验 VariableLaplacian 的空间收敛阶。
    auto p = load_problem(fixture_path("nonlinear_smooth.plate"));
    std::vector<double> rms_errors;
    for (int cells : {8, 16, 32}) {
        Problem trial = p;
        trial.nx = trial.ny = cells;
        Grid grid(trial);
        VariableLaplacian op(grid, trial.law, trial.ambient);
        Field u = synthesize(grid, trial, {{1, 1, 2.0}});
        Field lap = grid.empty();
        op.apply(u, lap);
        // 解析参考：div(D(T) grad u)，D(T)=D0 exp(k(T-Tref))，T=Ta+u，
        // 对 u=a sin(pi x/W) sin(pi y/H)：
        // D*u_xx + D*u_yy + D'(u)*(u_x^2+u_y^2)，D'=k D。
        long double squared = 0.;
        for (int j = 1; j < cells; ++j) {
            for (int i = 1; i < cells; ++i) {
                const double x = grid.x(i), y = grid.y(j);
                const double sx = std::sin(PI * x / p.width);
                const double sy = std::sin(PI * y / p.height);
                const double cx = std::cos(PI * x / p.width);
                const double cy = std::cos(PI * y / p.height);
                const double u = 2.0 * sx * sy;
                const double ux = 2.0 * (PI / p.width) * cx * sy;
                const double uy = 2.0 * (PI / p.height) * sx * cy;
                const double uxx = -2.0 * (PI / p.width) * (PI / p.width) * sx * sy;
                const double uyy = -2.0 * (PI / p.height) * (PI / p.height) * sx * sy;
                const double T = p.ambient + u;
                const double D = p.law.d_ref * std::exp(p.law.slope * (T - p.law.t_ref));
                const double Dp = p.law.slope * D;
                const double exact = D * (uxx + uyy) + Dp * (ux * ux + uy * uy);
                const double delta = lap[grid.index(i, j)] - exact;
                squared += static_cast<long double>(delta) * delta;
            }
        }
        rms_errors.push_back(static_cast<double>(std::sqrt(squared / u.size())));
    }
    std::cout << "mms rms errors: " << rms_errors[0] << ' ' << rms_errors[1]
              << ' ' << rms_errors[2] << "\n";
    REQUIRE(rms_errors[0] / rms_errors[1] > 10.);
    REQUIRE(rms_errors[1] / rms_errors[2] > 10.);
}
