#include "test.hpp"
#include "comfort/problem.hpp"
#include <algorithm>
#include <limits>
#include <sstream>

using namespace comfort;
using namespace testing;

TEST(canonical_roundtrip) {
    auto p=example();
    const auto canonical=canonical_problem(p);
    REQUIRE(canonical.find("PLATE 1\n")==0);
    std::istringstream input(canonical);
    auto recovered=read_problem(input);
    REQUIRE(recovered.nx==16);
    REQUIRE(recovered.ny==16);
    REQUIRE(recovered.outputs==p.outputs);
    REQUIRE(recovered.sources.size()==2);
    REQUIRE(recovered.sensors.size()==3);
    REQUIRE(recovered.initial.size()==2);
    REQUIRE(canonical_problem(recovered)==canonical);
    REQUIRE(fingerprint(canonical)==fingerprint(canonical_problem(recovered)));
    REQUIRE(hex_fingerprint(fingerprint(canonical)).size()==16);
}

TEST(comment_and_field_order) {
    auto p=example();
    auto canonical=canonical_problem(p);
    auto position=canonical.find("material");
    canonical.insert(position,"# 这是测试备注\n\n");
    std::istringstream stream(canonical);
    auto result=read_problem(stream);
    REQUIRE(canonical_problem(result)==canonical_problem(p));
    REQUIRE(result.sensors.at(1).name=="uneven");
}

TEST(reject_truncated_and_unknown) {
    auto text=canonical_problem(example());
    {
        auto trial=text;
        trial.erase(trial.find("END"));
        std::istringstream source(trial);
        rejects([&]{read_problem(source);});
    }
    {
        auto trial=text;
        trial.insert(trial.find("END"),"madeup 17\n");
        std::istringstream source(trial);
        rejects([&]{read_problem(source);});
    }
    {
        auto trial=text+"mode 1 1 4\n";
        std::istringstream source(trial);
        rejects([&]{read_problem(source);});
    }
    {
        std::istringstream source("PLATE 2\nEND\n");
        rejects([&]{read_problem(source);});
    }
}

TEST(reject_duplicate_and_surplus) {
    const auto plan=canonical_problem(example());
    for(const auto& extra: {"grid 16 16\n","material 0.1 20\n","accuracy 0.2 trailing\n"}) {
        auto changed=plan;
        changed.insert(changed.find("END"),extra);
        std::istringstream source(changed);
        rejects([&]{read_problem(source);});
    }
    auto changed=plan;
    const auto start=changed.find("domain ");
    const auto end=changed.find('\n',start);
    changed.replace(start,end-start,"domain 1 1.2 11");
    std::istringstream source(changed);
    rejects([&]{read_problem(source);});
}

TEST(problem_limits) {
    auto p=example();
    p.nx=5;
    rejects([&]{p.validate();});
    p.nx=2;
    rejects([&]{p.validate();});
    p.nx=16;
    p.ny=258;
    rejects([&]{p.validate();});
    p.ny=16;
    p.diffusivity=0.;
    rejects([&]{p.validate();});
    p.diffusivity=.1;
    p.width=std::numeric_limits<double>::infinity();
    rejects([&]{p.validate();});
    p.width=1.;
    p.accuracy=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{p.validate();});
    p.accuracy=.02;
    p.max_step=p.duration+1;
    rejects([&]{p.validate();});
}

TEST(time_contracts) {
    auto p=example();
    p.outputs={1,p.duration};
    rejects([&]{p.validate();});
    p.outputs={0,3500,3500,p.duration};
    rejects([&]{p.validate();});
    p.outputs={0,p.duration};
    p.sources.push_back({p.duration-1,p.duration+1,{1,1,1.}});
    rejects([&]{p.validate();});
    p.sources.pop_back();
    p.sources[0].begin=-1;
    rejects([&]{p.validate();});
    p.sources[0].begin=4500;
    rejects([&]{p.validate();});
}

TEST(mode_and_sensor_contracts) {
    auto p=example();
    p.initial.push_back({0,1,10.});
    rejects([&]{p.validate();});
    p.initial.back()={p.nx,1,1.};
    rejects([&]{p.validate();});
    p.initial.pop_back();
    p.sensors[1].name="center";
    rejects([&]{p.validate();});
    p.sensors[1].name="not/valid";
    rejects([&]{p.validate();});
    p.sensors[1].name="safe";
    p.sensors[1].y=p.height+.01;
    rejects([&]{p.validate();});
    p.sensors[1].y=0;
    p.validate();
}

TEST(half_open_schedule_and_overlap) {
    auto p=example();
    p.sources.push_back({1600,3900,{1,1,2.}});
    p.sources.push_back({2000,2100,{1,1,-5.}});
    auto before=active_sources(p,1499);
    REQUIRE(before.empty());
    auto starting=active_sources(p,1500);
    REQUIRE(starting.size()==1);
    near(starting[0].amplitude,3.,0.);
    auto duplicate=active_sources(p,1600);
    REQUIRE(duplicate.size()==1);
    near(duplicate[0].amplitude,5.,0.);
    REQUIRE(active_sources(p,2000).empty());
    auto ending=active_sources(p,2100);
    REQUIRE(ending.size()==1);
    near(ending[0].amplitude,5.,0.);
    auto mixed=active_sources(p,3500);
    REQUIRE(mixed.size()==2);
    REQUIRE(mixed[1].y==2);
    near(mixed[1].amplitude,-2.,0.);
    REQUIRE(active_sources(p,6200).empty());
    auto events=p.events();
    REQUIRE(std::is_sorted(events.begin(),events.end()));
    REQUIRE(std::count(events.begin(),events.end(),3500)==1);
    REQUIRE(events.front()==0);
    REQUIRE(events.back()==p.duration);
    REQUIRE(std::find(events.begin(),events.end(),2100)!=events.end());
}

TEST(no_source_model_supported) {
    auto p=example();
    p.initial.clear();
    p.sources.clear();
    auto canonical=canonical_problem(p);
    std::istringstream input(canonical);
    auto roundtrip=read_problem(input);
    REQUIRE(roundtrip.initial.empty());
    REQUIRE(roundtrip.sources.empty());
    REQUIRE(roundtrip.events()==p.outputs);
    auto solved=run_problem(roundtrip);
    REQUIRE(solved.passed);
    near(solved.maximum_error,0.,0.);
    near(solved.samples.back().maximum,p.ambient,0.);
}
