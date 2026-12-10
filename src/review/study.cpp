#include "comfort/study.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <ostream>
#include <stdexcept>

namespace comfort {
namespace {
void check(bool condition, const std::string& message) {
    if (!condition) throw std::invalid_argument(message);
}

double order(double earlier, double later, int old_cells, int new_cells) {
    if (earlier <= 1e-13 && later <= 1e-13) return 4.;
    if (earlier <= 0. || later <= 0.) return 0.;
    return std::log(earlier/later)/std::log(static_cast<double>(new_cells)/old_cells);
}

void comparable(const Problem& left, const Problem& right) {
    check(left.width==right.width && left.height==right.height && left.ambient==right.ambient,
          "比较需要相同物理区域与环境温度");
    check(left.outputs==right.outputs && left.duration==right.duration,"比较需要相同的观测时点");
    check(left.sensors.size()==right.sensors.size(),"测点集合不同");
    for (std::size_t i=0;i<left.sensors.size();++i) {
        const auto& a=left.sensors[i]; const auto& b=right.sensors[i];
        check(a.name==b.name && a.x==b.x && a.y==b.y,"比较测点身份或位置不同");
    }
}
} // namespace

Study run_study(const Problem& input, const std::vector<int>& grid_sizes) {
    input.validate();
    check(grid_sizes.size()>=3 && grid_sizes.size()<=8,"收敛验证需三至八个网格层级");
    for (std::size_t i=0;i<grid_sizes.size();++i) {
        check(grid_sizes[i]>=4 && grid_sizes[i]<=max_cells && grid_sizes[i]%2==0,"无效网格层级");
        if (i) check(grid_sizes[i]>grid_sizes[i-1],"网格层级必须增大");
    }
    Study result{{},true,true};
    double previous = 0.;
    int old_cells=0;
    for (int cells : grid_sizes) {
        Problem trial=input;
        trial.nx=trial.ny=cells;
        Grid grid(trial);
        Laplacian op(grid,trial.diffusivity);
        // 逐级缩小时间步，避免时间误差遮蔽网格误差。
        trial.max_step=std::min(input.max_step,std::max<Tick>(1,op.stable_step()/8));
        const auto run=run_problem(trial);
        const auto& last=run.samples.back();
        const auto slope=old_cells ? order(previous,last.rms_error,old_cells,cells) : 0.;
        if (old_cells && slope<3.5) result.convergence_pass=false;
        result.accuracy_pass=last.accuracy_pass;
        result.rows.push_back({cells,cells,last.steps,last.max_error,last.rms_error,
            run.maximum_error,last.integral,std::abs(last.outward-last.reference_outward),slope,last.accuracy_pass});
        previous=last.rms_error;
        old_cells=cells;
    }
    return result;
}

void write_study(std::ostream& stream,const Study& study) {
    stream.imbue(std::locale::classic());
    stream<<std::setprecision(12);
    for (const auto& row:study.rows) {
        stream<<"cells="<<row.nx<<" steps="<<row.steps<<" linf="<<row.final_linf
              <<" rms="<<row.final_rms<<" all_error="<<row.maximum_error
              <<" integral="<<row.final_integral<<" flux_error="<<row.final_flux_error
              <<" order="<<row.observed_order<<" passed="<<(row.accuracy_pass?"yes":"no")<<'\n';
    }
    stream<<"convergence_pass="<<(study.convergence_pass?"yes":"no")
          <<" accuracy_pass="<<(study.accuracy_pass?"yes":"no")<<'\n';
}

Comparison compare_runs(const RunResult& baseline,const RunResult& candidate) {
    comparable(baseline.plan,candidate.plan);
    check(!baseline.samples.empty()&&!candidate.samples.empty(),"比较缺少结果");
    const auto& a=baseline.samples.back();
    const auto& b=candidate.samples.back();
    check(a.time==b.time && a.sensors.size()==b.sensors.size(),"比较的结果错位");
    Comparison result{a.integral,b.integral,a.outward,b.outward,{},baseline.passed&&candidate.passed};
    for (std::size_t i=0;i<a.sensors.size();++i) {
        check(a.sensors[i].name==b.sensors[i].name,"测点结果错位");
        result.sensors.push_back({a.sensors[i].name,a.sensors[i].computed,b.sensors[i].computed,
                                  b.sensors[i].computed-a.sensors[i].computed});
    }
    return result;
}

void write_comparison(std::ostream& stream,const Comparison& result) {
    stream.imbue(std::locale::classic());
    stream<<std::setprecision(12)<<"both_accurate="<<(result.both_accurate?"yes":"no")
          <<" baseline_integral="<<result.baseline_integral<<" candidate_integral="<<result.candidate_integral
          <<" baseline_outward="<<result.baseline_outward<<" candidate_outward="<<result.candidate_outward<<'\n';
    for(const auto& row:result.sensors)
        stream<<"sensor="<<row.name<<" baseline="<<row.baseline<<" candidate="<<row.candidate
              <<" difference="<<row.difference<<'\n';
}
} // namespace comfort
