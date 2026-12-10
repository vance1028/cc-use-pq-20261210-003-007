#include "comfort/series.hpp"
#include "comfort/study.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <ostream>
#include <stdexcept>

namespace comfort {
namespace {
void require(bool condition,const std::string& message) {
    if (!condition) throw std::invalid_argument(message);
}

TimeRow make_row(const Assessment& a,const Assessment& b) {
    require(a.time==b.time && a.sensors.size()==b.sensors.size(),"观测时点或测点数量不匹配");
    TimeRow row{};
    row.time=b.time;
    row.qualified=a.accuracy_pass&&b.accuracy_pass;
    row.integral_difference=b.integral-a.integral;
    row.outward_difference=b.outward-a.outward;
    for(std::size_t i=0;i<a.sensors.size();++i) {
        const auto& left=a.sensors[i];
        const auto& right=b.sensors[i];
        require(left.name==right.name,"不同测点不能比较");
        const auto delta=right.computed-left.computed;
        row.differences.push_back({left.name,right.computed,left.computed,std::abs(delta)});
        row.max_sensor_difference=std::max(row.max_sensor_difference,std::abs(delta));
    }
    return row;
}

double trapezoid(Tick start,Tick end,double first,double last) {
    return (std::abs(first)+std::abs(last))*seconds(end-start)/2.;
}
} // namespace

TimeComparison inspect_series(const RunResult& baseline,const RunResult& candidate) {
    const auto comparison=compare_runs(baseline,candidate);
    require(baseline.samples.size()==candidate.samples.size(),"输出序列长度不同");
    TimeComparison result{};
    result.all_qualified=comparison.both_accurate;
    double integrated=0.;
    for(std::size_t i=0;i<baseline.samples.size();++i) {
        auto row=make_row(baseline.samples[i],candidate.samples[i]);
        if(row.max_sensor_difference>result.max_difference) {
            result.max_difference=row.max_sensor_difference;
            result.largest_difference_time=row.time;
        }
        if(!result.rows.empty()) {
            const auto& prior=result.rows.back();
            require(row.time>prior.time,"输出序列时点重复或逆序");
            integrated+=trapezoid(prior.time,row.time,prior.integral_difference,row.integral_difference);
        }
        result.all_qualified=result.all_qualified&&row.qualified;
        result.rows.push_back(std::move(row));
    }
    if(result.rows.size()>1)
        result.mean_absolute_integral_difference=integrated/seconds(result.rows.back().time-result.rows.front().time);
    return result;
}

void write_series(std::ostream& stream,const TimeComparison& series) {
    stream.imbue(std::locale::classic());
    stream<<std::setprecision(12);
    for(const auto& row:series.rows) {
        stream<<"time_us="<<row.time<<" qualified="<<(row.qualified?"yes":"no")
              <<" integral_difference="<<row.integral_difference
              <<" outward_difference="<<row.outward_difference
              <<" max_sensor_difference="<<row.max_sensor_difference<<'\n';
        for(const auto& sensor:row.differences)
            stream<<"sensor="<<sensor.name<<" baseline="<<sensor.expected
                  <<" candidate="<<sensor.computed<<" abs_difference="<<sensor.absolute_error<<'\n';
    }
    stream<<"largest_difference="<<series.max_difference
          <<" largest_at_us="<<series.largest_difference_time
          <<" mean_sample_integral_difference="<<series.mean_absolute_integral_difference
          <<" all_qualified="<<(series.all_qualified?"yes":"no")<<'\n';
}

std::vector<TemporalRow> temporal_study(const Problem& problem,const std::vector<Tick>& steps) {
    require(steps.size()>=3 && steps.size()<=8,"时间步研究需三至八级");
    Grid grid(problem);
    Laplacian op(grid,problem.diffusivity);
    for(std::size_t i=0;i<steps.size();++i) {
        require(steps[i]>1 && steps[i]<=problem.duration && steps[i]<=op.stable_step(),"研究步长无效或不稳定");
        if(i)require(steps[i]<steps[i-1],"研究步长须严格递减");
    }
    Problem fine=problem;
    fine.max_step=std::max<Tick>(1,steps.back()/8);
    const auto reference=run_problem(fine);
    std::vector<TemporalRow> rows;
    double older=0.;
    Tick previous=0;
    for(auto step:steps) {
        Problem trial=problem;
        trial.max_step=step;
        auto run=run_problem(trial);
        const double error=grid.rms(difference(run.final.field,reference.final.field));
        double slope=0.;
        if(previous&&older>1e-15&&error>1e-15)
            slope=std::log(older/error)/std::log(static_cast<double>(previous)/step);
        rows.push_back({step,run.progress.stable_step,run.progress.steps,error,
                        run.samples.back().rms_error,slope});
        older=error;
        previous=step;
    }
    return rows;
}

void write_temporal(std::ostream& stream,const std::vector<TemporalRow>& rows) {
    stream.imbue(std::locale::classic());
    stream<<std::setprecision(12);
    for(const auto& row:rows)
        stream<<"step_us="<<row.requested_step<<" stable_step_us="<<row.allowed_step
              <<" steps="<<row.steps<<" discrete_error="<<row.discrete_error
              <<" analytic_error="<<row.reference_error<<" order="<<row.order<<'\n';
}
} // namespace comfort
