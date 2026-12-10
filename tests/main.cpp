#include "test.hpp"
#include <iostream>
namespace testing {
std::vector<Test>& all() {static std::vector<Test> tests;return tests;}
}
int main() {
    int failures=0;
    for(auto& row:testing::all()) {
        try{
            row.second();
            std::cout<<"PASS "<<row.first<<"\n";
        }catch(const std::exception& error){
            ++failures;
            std::cerr<<"FAIL "<<row.first<<" "<<error.what()<<"\n";
        }
    }
    std::cout<<"tests="<<testing::all().size()<<" failures="<<failures<<"\n";
    return failures?1:0;
}
