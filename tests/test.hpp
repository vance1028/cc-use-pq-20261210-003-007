#pragma once
#include "comfort/audit.hpp"
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace testing {
using Test = std::pair<std::string, std::function<void()>>;
std::vector<Test>& all();
struct Register {
    Register(std::string name,std::function<void()> test) {
        all().emplace_back(std::move(name),std::move(test));
    }
};
inline void require(bool condition,const char* expression,int line) {
    if(!condition) throw std::runtime_error(std::string(expression)+" at line "+std::to_string(line));
}
inline void near(double actual,double expected,double tolerance) {
    if(!std::isfinite(actual)||std::abs(actual-expected)>tolerance)
        throw std::runtime_error("actual "+std::to_string(actual)+" expected "+std::to_string(expected));
}
template<class F>
void rejects(F fn) {
    try{fn();}catch(const std::exception&){return;}
    throw std::runtime_error("expected failure");
}
inline comfort::Problem example() {
    comfort::Problem p;
    p.width=1.;
    p.height=1.2;
    p.nx=p.ny=16;
    p.duration=9000;
    p.max_step=128;
    p.accuracy=.02;
    p.initial={{1,1,2.},{2,1,.2}};
    p.sources={{1500,4500,{1,1,3.}},{3100,6200,{1,2,-2.}}};
    p.outputs={0,3500,6000,9000};
    p.sensors={{"center",.5,.6},{"uneven",.37,.27},{"edge",0.,.8}};
    return p;
}
}
#define REQUIRE(expression) testing::require((expression),#expression,__LINE__)
#define TEST(name) static void name(); static testing::Register name##_ref(#name,name); static void name()
