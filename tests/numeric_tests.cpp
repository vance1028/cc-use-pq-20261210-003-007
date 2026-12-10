#include "test.hpp"
#include "comfort/series.hpp"
#include "comfort/study.hpp"
#include <algorithm>
#include <limits>

using namespace comfort;
using namespace testing;
constexpr double pi=3.14159265358979323846;

TEST(grid_geometry_and_boundary) {
    auto p=example();
    p.nx=8;
    p.ny=12;
    Grid grid(p);
    REQUIRE(grid.size()==77);
    near(grid.dx(),.125,1e-15);
    near(grid.dy(),.1,1e-15);
    near(grid.x(8),1.,1e-15);
    near(grid.y(12),1.2,1e-15);
    REQUIRE(grid.index(7,11)==76);
    rejects([&]{grid.index(0,2);});
    auto f=grid.empty();
    f[grid.index(1,1)]=12.;
    near(grid.node(f,1,1),12.,0.);
    near(grid.node(f,0,1),0.,0.);
    near(grid.reflected(f,-1,1),-12.,0.);
    near(grid.reflected(f,-1,-1),12.,0.);
    rejects([&]{grid.node(f,9,1);});
    rejects([&]{grid.sample(Field(2),.2,.2);});
    rejects([&]{grid.sample(f,-.001,.5);});
}

TEST(cubic_sample_and_simpson) {
    auto p=example();
    p.nx=p.ny=32;
    Grid grid(p);
    const auto field=synthesize(grid,p,{{1,1,2.}});
    const double expected=2.*std::sin(pi*.37)*std::sin(pi*.27/p.height);
    near(grid.sample(field,.37,.27),expected,.0001);
    near(grid.sample(field,p.width,.5),0.,0.);
    near(grid.integral(field),8.*p.width*p.height/(pi*pi),.00001);
    near(grid.maximum(field),2.,1e-13);
    REQUIRE(grid.rms(field)>0.);
    REQUIRE(grid.rms(field)<grid.maximum(field));
    rejects([&]{grid.integral(Field(1));});
}

TEST(fourth_order_eigenvalue_error) {
    std::vector<double> errors;
    for(int cells:{8,16,32}) {
        auto p=example();
        p.nx=p.ny=cells;
        Grid grid(p);
        auto f=synthesize(grid,p,{{1,1,2.}});
        auto lap=grid.empty();
        Laplacian op(grid,p.diffusivity);
        op.apply(f,lap);
        const double eigen=-p.diffusivity*pi*pi*(1./(p.width*p.width)+1./(p.height*p.height));
        for(std::size_t i=0;i<f.size();++i) lap[i]-=eigen*f[i];
        errors.push_back(grid.rms(lap));
    }
    REQUIRE(errors[0]/errors[1]>12.);
    REQUIRE(errors[1]/errors[2]>12.);
}

TEST(outward_flux_against_analytic) {
    auto p=example();
    p.nx=p.ny=32;
    Grid grid(p);
    Laplacian op(grid,p.diffusivity);
    auto f=synthesize(grid,p,{{1,1,2.}});
    const double heat=8.*p.width*p.height/(pi*pi);
    const double expected=heat*p.diffusivity*pi*pi*(1./(p.width*p.width)+1./(p.height*p.height));
    near(op.outward_flux(f),expected,.00015);
    auto negative=synthesize(grid,p,{{1,1,-2.}});
    near(op.outward_flux(negative),-expected,.00015);
}

TEST(time_step_clips_at_every_event) {
    auto p=example();
    Solver solver(p);
    std::vector<std::pair<Tick,Tick>> steps;
    std::vector<Tick> outputs;
    auto progress=solver.solve([&](const Snapshot& state){
        outputs.push_back(state.time);
    },[&](Tick start,Tick step){
        steps.emplace_back(start,step);
    });
    REQUIRE(outputs==p.outputs);
    REQUIRE(!steps.empty());
    REQUIRE(steps.front().first==0);
    REQUIRE(steps.back().first+steps.back().second==p.duration);
    REQUIRE(progress.steps==steps.size());
    REQUIRE(progress.shortened>0);
    REQUIRE(progress.source_intervals==p.events().size()-1);
    auto events=p.events();
    for(const auto& entry:steps) {
        const auto next=std::upper_bound(events.begin(),events.end(),entry.first);
        REQUIRE(entry.second>0);
        REQUIRE(entry.second<=p.max_step);
        REQUIRE(next!=events.end());
        REQUIRE(entry.first+entry.second<=*next);
    }
}

TEST(source_reference_and_balance) {
    auto p=example();
    p.initial={{1,1,1.}};
    p.sources={{0,2000,{1,1,20.}}};
    p.outputs={0,1000,2000,4000,p.duration};
    const double lambda=p.diffusivity*pi*pi*(1.+1./(p.height*p.height));
    Reference exact(p);
    const auto at1000=std::exp(-lambda*.001)+20.*(1.-std::exp(-lambda*.001))/lambda;
    near(exact.evaluate(1000,.5,.6),at1000,1e-13);
    const auto at2000=std::exp(-lambda*.002)+20.*(1.-std::exp(-lambda*.002))/lambda;
    near(exact.evaluate(4000,.5,.6),at2000*std::exp(-lambda*.002),1e-13);
    const auto run=run_problem(p);
    REQUIRE(run.passed);
    REQUIRE(run.samples.size()==p.outputs.size());
    const auto& mid=run.samples[2];
    const auto& end=run.samples.back();
    near(mid.input,20.*.002*4.*p.height/(pi*pi),.00001);
    near(end.input,mid.input,1e-13);
    REQUIRE(end.outward>mid.outward);
    REQUIRE(std::abs(end.accounting_residual)<1e-12);
    REQUIRE(std::abs(end.physical_residual)<.001);
    near(end.sensors[2].computed,p.ambient,0.);
}

TEST(convergence_and_absolute_budget) {
    auto p=example();
    auto study=run_study(p,{8,16,32});
    REQUIRE(study.rows.size()==3);
    REQUIRE(study.convergence_pass);
    REQUIRE(study.accuracy_pass);
    REQUIRE(study.rows[1].observed_order>3.5);
    REQUIRE(study.rows[2].observed_order>3.5);
    REQUIRE(study.rows[2].final_rms<study.rows[1].final_rms);
    REQUIRE(study.rows[2].final_flux_error<study.rows[0].final_flux_error);
    p.accuracy=1e-9;
    auto too_small=run_problem(p);
    REQUIRE(!too_small.passed);
    REQUIRE(!too_small.samples.back().accuracy_pass);
    rejects([&]{run_study(p,{8,8,16});});
    rejects([&]{run_study(p,{8,16});});
}

TEST(time_convergence_against_finer_discrete_reference) {
    auto p=example();
    p.nx=p.ny=8;
    p.initial={{3,3,1.}};
    p.sources.clear();
    p.duration=60000;
    p.outputs={0,60000};
    const auto rows=temporal_study(p,{8000,4000,2000});
    REQUIRE(rows.size()==3);
    REQUIRE(rows[0].discrete_error>rows[1].discrete_error);
    REQUIRE(rows[1].discrete_error>rows[2].discrete_error);
    REQUIRE(rows[1].order>3.5);
    REQUIRE(rows[2].order>3.5);
    REQUIRE(rows[2].reference_error>0.);
    REQUIRE(rows[2].steps>rows[0].steps);
    rejects([&]{temporal_study(p,{2000,4000,8000});});
}

TEST(resume_at_exact_output_preserves_field_and_budget) {
    auto p=example();
    Solver solver(p);
    Snapshot checkpoint{};
    solver.solve([&](const Snapshot& s){if(s.time==3500)checkpoint=s;});
    REQUIRE(checkpoint.time==3500);
    const auto continued=continue_problem(p,checkpoint);
    const auto full=run_problem(p);
    REQUIRE(continued.samples.front().time==3500);
    REQUIRE(continued.final.steps==full.final.steps);
    REQUIRE(continued.final.field==full.final.field);
    near(continued.final.balance.input,full.final.balance.input,0.);
    near(continued.final.balance.outward,full.final.balance.outward,0.);
    near(continued.final.balance.integrated,full.final.balance.integrated,0.);
    checkpoint.time=3501;
    rejects([&]{continue_problem(p,checkpoint);});
    checkpoint.time=3500;
    checkpoint.field.pop_back();
    rejects([&]{continue_problem(p,checkpoint);});
}

TEST(stability_guard_and_invalid_values) {
    auto p=example();
    p.width=p.height=.01;
    p.sensors.clear();
    p.nx=p.ny=256;
    p.diffusivity=10.;
    Solver invalid(p);
    rejects([&]{invalid.solve([](const Snapshot&){});});
    p=example();
    Grid grid(p);
    Laplacian op(grid,p.diffusivity);
    Field a=grid.empty();
    rejects([&]{op.apply(a,a);});
    a[10]=std::numeric_limits<double>::quiet_NaN();
    Auditor audit(p);
    rejects([&]{audit.inspect({0,a,{},0});});
}

TEST(compare_different_material_and_report_timing) {
    auto p=example();
    auto q=p;
    q.diffusivity=.2;
    auto a=run_problem(p);
    auto b=run_problem(q);
    auto comparison=compare_runs(a,b);
    REQUIRE(comparison.both_accurate);
    REQUIRE(comparison.candidate_integral<comparison.baseline_integral);
    REQUIRE(comparison.candidate_outward>comparison.baseline_outward);
    REQUIRE(comparison.sensors[0].difference<0.);
    near(comparison.sensors.back().difference,0.,0.);
    auto series=inspect_series(a,b);
    REQUIRE(series.rows.size()==p.outputs.size());
    near(series.rows.front().integral_difference,0.,0.);
    REQUIRE(series.rows.back().integral_difference<0.);
    REQUIRE(series.mean_absolute_integral_difference>0.);
    REQUIRE(series.largest_difference_time==p.duration);
    REQUIRE(series.all_qualified);
}

TEST(misaligned_comparisons_rejected) {
    auto p=example();
    auto q=p;
    q.sensors[0].x=.4;
    auto left=run_problem(p);
    auto right=run_problem(q);
    rejects([&]{compare_runs(left,right);});
    rejects([&]{inspect_series(left,right);});
    q=p;
    q.outputs={0,2000,q.duration};
    right=run_problem(q);
    rejects([&]{compare_runs(left,right);});
    q=p;
    q.ambient+=1.;
    right=run_problem(q);
    rejects([&]{compare_runs(left,right);});
}
