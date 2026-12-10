#include "comfort/archive.hpp"
#include "comfort/study.hpp"
#include "comfort/series.hpp"
#include "comfort/nonlinear_ref.hpp"
#include <charconv>
#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <vector>

namespace {
using namespace comfort;

int number(const std::string& text) {
    int count=0;
    auto parsed=std::from_chars(text.data(),text.data()+text.size(),count);
    if(parsed.ec!=std::errc{} || parsed.ptr!=text.data()+text.size())
        throw std::invalid_argument("网格参数必须为整数");
    return count;
}

void memory() {
    rusage usage{};
    if(getrusage(RUSAGE_SELF,&usage)!=0) throw std::runtime_error("无法读取峰值内存");
    std::cout<<"peak_rss_kib="<<usage.ru_maxrss<<'\n';
}

void help() {
    std::cout<<"comfort_plate solve <计划> [结果档案]\n"
             <<"comfort_plate study <计划> <网格1> <网格2> <网格3> ...\n"
             <<"comfort_plate nlcheck <非线性计划> <独立参考CSV> <网格1> <网格2> <网格3> ...\n"
             <<"comfort_plate inspect <结果档案>\n"
             <<"comfort_plate verify <结果档案>\n"
             <<"comfort_plate export <结果档案>\n"
             <<"comfort_plate compare <基准计划> <候选计划>\n"
             <<"comfort_plate series <基准计划> <候选计划>\n"
             <<"comfort_plate temporal <计划> <步长1> <步长2> <步长3> ...\n";
}

int dispatch(const std::vector<std::string>& args) {
    if(args.size()==1&&args[0]=="--help"){help();return 0;}
    if(args.empty()) throw std::invalid_argument("命令缺失");
    const auto& cmd=args.front();
    if(cmd=="solve"&&(args.size()==2||args.size()==3)) {
        auto p=load_problem(args[1]);
        auto result=run_problem(p);
        write_report(std::cout,result);
        if(args.size()==3)
            std::cout<<"archive_state="<<save_archive(args[2],p,result.final)<<'\n';
        memory();
        return result.passed?0:3;
    }
    if(cmd=="study"&&args.size()>=5) {
        auto p=load_problem(args[1]);
        std::vector<int> sizes;
        for(std::size_t i=2;i<args.size();++i)sizes.push_back(number(args[i]));
        auto study=run_study(p,sizes);
        write_study(std::cout,study);
        memory();
        return study.convergence_pass&&study.accuracy_pass?0:3;
    }
    if(cmd=="nlcheck"&&args.size()>=3) {
        auto p=load_problem(args[1]);
        auto reference=load_nonlinear_reference(args[2]);
        std::vector<int> sizes;
        for(std::size_t i=3;i<args.size();++i)sizes.push_back(number(args[i]));
        if(sizes.empty()) sizes={8,16,32};
        auto study=run_nonlinear_study(p,reference,sizes);
        write_nonlinear_study(std::cout,study);
        std::cout<<"nl_check_pass="
                 <<(study.convergence_pass&&study.reference_pass?"yes":"no")<<'\n';
        memory();
        return study.convergence_pass&&study.reference_pass?0:3;
    }
    if(cmd=="series"&&args.size()==3) {
        auto result=inspect_series(run_problem(load_problem(args[1])),run_problem(load_problem(args[2])));
        write_series(std::cout,result);
        memory();
        return result.all_qualified?0:3;
    }
    if(cmd=="temporal"&&args.size()>=5) {
        auto p=load_problem(args[1]);
        std::vector<Tick> steps;
        for(std::size_t i=2;i<args.size();++i)steps.push_back(number(args[i]));
        const auto rows=temporal_study(p,steps);
        write_temporal(std::cout,rows);
        memory();
        return 0;
    }
    if(cmd=="compare"&&args.size()==3) {
        auto result=compare_runs(run_problem(load_problem(args[1])),run_problem(load_problem(args[2])));
        write_comparison(std::cout,result);
        memory();
        return result.both_accurate?0:3;
    }
    if(args.size()==2&&(cmd=="inspect"||cmd=="verify"||cmd=="export")) {
        auto archive=load_archive(args[1]);
        if(cmd=="export") {export_field(std::cout,archive);return 0;}
        print_archive(std::cout,archive);
        if(cmd=="verify") {
            bool verified=verify_archive(archive,1e-12);
            std::cout<<"replay_verified="<<(verified?"yes":"no")<<'\n';
            memory();
            return verified?0:4;
        }
        return 0;
    }
    throw std::invalid_argument("未知命令或参数数量错误");
}
} // namespace

int main(int argc,char** argv) {
    try {
        std::vector<std::string> args(argv+1,argv+argc);
        return dispatch(args);
    } catch(const std::exception& failure) {
        std::cerr<<"error="<<failure.what()<<'\n';
        return 2;
    }
}
