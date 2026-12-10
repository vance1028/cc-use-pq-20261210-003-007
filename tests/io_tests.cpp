#include "test.hpp"
#include "comfort/archive.hpp"
#include <filesystem>
#include <fstream>
#include <sstream>
#include <unistd.h>
#include <sys/wait.h>

using namespace comfort;
using namespace testing;
namespace fs=std::filesystem;

namespace {
struct Temp {
    fs::path path;
    Temp() {
        auto pattern=(fs::temp_directory_path()/"plate-test-XXXXXX").string();
        if(!::mkdtemp(pattern.data()))throw std::runtime_error("临时目录失败");
        path=pattern;
    }
    ~Temp() {
        std::error_code e;
        fs::remove_all(path,e);
    }
};
Archive from(const std::string& text) {
    std::istringstream stream(text);
    return decode_archive(stream);
}
std::size_t count_files(const fs::path& directory) {
    return std::distance(fs::directory_iterator(directory),fs::directory_iterator());
}
}

TEST(archive_roundtrip_replays_complete_field) {
    auto p=example();
    const auto run=run_problem(p);
    const auto serialized=encode_archive(p,run.final);
    REQUIRE(serialized.find("PLATE-RESULT 1\n")==0);
    auto a=from(serialized);
    REQUIRE(a.digest.size()==16);
    REQUIRE(a.snapshot.time==p.duration);
    REQUIRE(a.snapshot.steps==run.progress.steps);
    REQUIRE(a.snapshot.field==run.final.field);
    REQUIRE(a.snapshot.balance.input==run.final.balance.input);
    REQUIRE(a.snapshot.balance.outward==run.final.balance.outward);
    REQUIRE(a.assessment.max_error==run.samples.back().max_error);
    REQUIRE(a.assessment.accuracy_pass);
    REQUIRE(verify_archive(a,0.));
    REQUIRE(encode_archive(a.plan,a.snapshot)==serialized);
}

TEST(archive_detects_corrupted_or_truncated_bytes) {
    auto p=example();
    auto result=run_problem(p);
    const auto original=encode_archive(p,result.final);
    auto corrupted=original;
    corrupted[corrupted.size()-6]='9';
    rejects([&]{from(corrupted);});
    auto truncated=original.substr(0,original.size()-4);
    rejects([&]{from(truncated);});
    rejects([&]{from(original+"\n");});
    auto unknown=original;
    unknown[13]='2';
    rejects([&]{from(unknown);});
    auto bogus=original;
    const auto start=bogus.find("size ");
    const auto end=bogus.find('\n',start);
    bogus.replace(start,end-start,"size 9999999999");
    rejects([&]{from(bogus);});
}

TEST(archive_separates_integrity_from_numeric_replay) {
    auto p=example();
    auto run=run_problem(p);
    auto own=run.final;
    own.field[5]+=.5;
    auto a=from(encode_archive(p,own));
    REQUIRE(!a.assessment.accuracy_pass);
    REQUIRE(!verify_archive(a,1e-12));
    REQUIRE(a.snapshot.field[5]!=run.final.field[5]);
    own=run.final;
    own.balance.outward+=.4;
    a=from(encode_archive(p,own));
    REQUIRE(!a.assessment.accuracy_pass);
    REQUIRE(!verify_archive(a,1e-12));
    rejects([&]{verify_archive(a,1.);});
}

TEST(snapshot_extent_and_budget) {
    auto p=example();
    const auto result=run_problem(p);
    auto changed=result.final;
    changed.time=3500;
    rejects([&]{encode_archive(p,changed);});
    changed=result.final;
    changed.field.pop_back();
    rejects([&]{encode_archive(p,changed);});
    changed=result.final;
    changed.field[0]=std::numeric_limits<double>::infinity();
    rejects([&]{encode_archive(p,changed);});
}

TEST(file_retries_and_conflict_are_atomic) {
    Temp temp;
    const auto path=(temp.path/"result.plate-result").string();
    auto p=example();
    auto result=run_problem(p);
    REQUIRE(save_archive(path,p,result.final)=="created");
    REQUIRE(save_archive(path,p,result.final)=="duplicate");
    auto other=p;
    other.diffusivity*=2.;
    auto alternative=run_problem(other);
    rejects([&]{save_archive(path,other,alternative.final);});
    const auto stored=load_archive(path);
    REQUIRE(stored.snapshot.field==result.final.field);
    REQUIRE(stored.plan.diffusivity==p.diffusivity);
    REQUIRE(count_files(temp.path)==1);
    rejects([&]{save_archive((temp.path/"missing"/"result").string(),p,result.final);});
}

TEST(concurrent_publishers_leave_a_single_complete_result) {
    Temp temp;
    auto p=example();
    auto q=p;
    q.diffusivity=.2;
    const auto path=(temp.path/"race.plate-result").string();
    const auto left=run_problem(p);
    const auto right=run_problem(q);
    auto launch=[&](const Problem& plan,const Snapshot& snapshot) {
        const auto pid=::fork();
        REQUIRE(pid>=0);
        if(pid==0){
            try{save_archive(path,plan,snapshot);_exit(0);}
            catch(const std::exception&){_exit(1);}
        }
        return pid;
    };
    const auto a=launch(p,left.final);
    const auto b=launch(q,right.final);
    int first=0,second=0;
    REQUIRE(::waitpid(a,&first,0)==a);
    REQUIRE(::waitpid(b,&second,0)==b);
    REQUIRE(WIFEXITED(first)&&WIFEXITED(second));
    REQUIRE(WEXITSTATUS(first)+WEXITSTATUS(second)==1);
    const auto stored=load_archive(path);
    REQUIRE(verify_archive(stored,0.));
    REQUIRE(count_files(temp.path)==1);
    if(WEXITSTATUS(first)==0)REQUIRE(stored.plan.diffusivity==p.diffusivity);
    else REQUIRE(stored.plan.diffusivity==q.diffusivity);
}

TEST(export_has_physical_boundary_and_correct_row_order) {
    auto p=example();
    p.nx=p.ny=8;
    auto result=run_problem(p);
    auto a=from(encode_archive(p,result.final));
    std::ostringstream out;
    export_field(out,a);
    std::istringstream csv(out.str());
    std::string row;
    std::getline(csv,row);
    REQUIRE(row=="i,j,x,y,temperature,reference");
    int expected=0;
    int boundary=0;
    while(std::getline(csv,row)){
        for(char& ch:row) if(ch==',') ch=' ';
        std::istringstream tokens(row);
        int i,j;
        double x,y,t,ref;
        REQUIRE(static_cast<bool>(tokens>>i>>j>>x>>y>>t>>ref));
        REQUIRE(i==expected%(p.nx+1));
        REQUIRE(j==expected/(p.nx+1));
        if(i==0||i==p.nx||j==0||j==p.ny){
            near(t,p.ambient,0.);
            near(ref,p.ambient,0.);
            ++boundary;
        }
        ++expected;
    }
    REQUIRE(expected==81);
    REQUIRE(boundary==32);
}
