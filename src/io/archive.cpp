#include "comfort/archive.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <unistd.h>

namespace comfort {
namespace {
constexpr std::size_t max_payload = 8*1024*1024;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

std::string field_payload(const Problem& plan, const Snapshot& snapshot) {
    Grid grid(plan);
    grid.require_field(snapshot.field);
    Auditor auditor(plan);
    // 验收状态允许不通过，但必须能读出有限且完整的数值。
    auditor.inspect(snapshot);
    for (double value : {snapshot.balance.input,snapshot.balance.outward,snapshot.balance.integrated})
        require(std::isfinite(value), "归档热量记录无效");
    require(snapshot.steps <= 2000000, "归档步数超出限制");
    if (snapshot.time != plan.duration)
        throw std::invalid_argument("仅可归档完整运行的终点");
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto config = canonical_problem(plan);
    stream << "plan " << config.size() << '\n' << config;
    stream << "snapshot " << snapshot.time << ' ' << snapshot.steps << '\n';
    stream << "balance " << snapshot.balance.input << ' ' << snapshot.balance.outward
           << ' ' << snapshot.balance.integrated << '\n';
    stream << "values " << snapshot.field.size() << '\n';
    for (double value : snapshot.field) {
        require(std::isfinite(value), "不能保存非有限场值");
        stream << value << '\n';
    }
    stream << "END\n";
    require(stream.good(), "无法构造归档");
    return stream.str();
}

template<class... T>
void line(std::istream& stream, const std::string& tag, T&... args) {
    std::string content, name, trailing;
    if (!std::getline(stream,content) || content.size() > 256)
        throw std::runtime_error("归档行截断或过长");
    std::istringstream tokens(content);
    tokens.imbue(std::locale::classic());
    require(static_cast<bool>(tokens>>name) && name == tag, "归档字段错误");
    require((static_cast<bool>(tokens >> args) && ...), "归档字段值错误");
    require(!(tokens>>trailing), "归档字段存在多余值");
}

std::string read_exact(std::istream& stream, std::size_t length) {
    require(length > 0 && length <= max_payload, "归档声明的大小超限");
    std::string data(length,'\0');
    stream.read(data.data(),static_cast<std::streamsize>(length));
    require(static_cast<std::size_t>(stream.gcount()) == length, "归档正文截断");
    return data;
}

double read_value(std::istream& stream) {
    std::string content, trailing;
    require(static_cast<bool>(std::getline(stream,content)) && content.size() < 120, "归档数值截断");
    std::istringstream row(content);
    row.imbue(std::locale::classic());
    double value = 0.;
    require(static_cast<bool>(row >> value) && !(row >> trailing) && std::isfinite(value), "归档场值无效");
    return value;
}

Archive parse_payload(const std::string& data) {
    std::istringstream stream(data);
    stream.imbue(std::locale::classic());
    std::size_t plan_size = 0;
    line(stream,"plan",plan_size);
    auto plan_text = read_exact(stream,plan_size);
    std::istringstream plan_stream(plan_text);
    Archive result{};
    result.plan = read_problem(plan_stream);
    require(canonical_problem(result.plan) == plan_text, "归档计划的表示不规范");
    line(stream,"snapshot",result.snapshot.time,result.snapshot.steps);
    require(result.snapshot.time == result.plan.duration && result.snapshot.steps <= 2000000,
            "归档快照未完结或步数超限");
    line(stream,"balance",result.snapshot.balance.input,result.snapshot.balance.outward,
         result.snapshot.balance.integrated);
    for (double value : {result.snapshot.balance.input,result.snapshot.balance.outward,
                         result.snapshot.balance.integrated})
        require(std::isfinite(value),"归档热量记录无效");
    std::size_t value_count = 0;
    line(stream,"values",value_count);
    Grid grid(result.plan);
    require(value_count == grid.size(),"归档温度场尺寸无效");
    result.snapshot.field.reserve(value_count);
    for (std::size_t i = 0; i < value_count; ++i) result.snapshot.field.push_back(read_value(stream));
    line(stream,"END");
    require(stream.peek() == std::char_traits<char>::eof(),"归档中有附加正文");
    Auditor auditor(result.plan);
    result.assessment = auditor.inspect(result.snapshot);
    return result;
}

bool close(double a, double b, double tolerance) {
    return std::isfinite(a) && std::isfinite(b) &&
        std::abs(a-b) <= tolerance * (1.+std::max(std::abs(a),std::abs(b)));
}

std::string read_file(const std::string& path, std::size_t expected) {
    std::ifstream stream(path,std::ios::binary);
    require(static_cast<bool>(stream),"无法读已有档案");
    auto data = read_exact(stream,expected);
    require(stream.peek()==std::char_traits<char>::eof(),"已有档案长度不同");
    return data;
}

class Temporary {
    std::filesystem::path path_;
public:
    explicit Temporary(const std::string& target) {
        path_ = target + ".tmp-XXXXXX";
        auto text = path_.string();
        int fd = ::mkstemp(text.data());
        if (fd < 0) throw std::runtime_error("无法创建临时档案");
        path_ = text;
        ::close(fd);
    }
    ~Temporary() {
        std::error_code error;
        std::filesystem::remove(path_,error);
    }
    const std::filesystem::path& path() const { return path_; }
    Temporary(const Temporary&) = delete;
    Temporary& operator=(const Temporary&) = delete;
};
} // namespace

std::string encode_archive(const Problem& plan, const Snapshot& snapshot) {
    const auto body = field_payload(plan,snapshot);
    require(body.size() <= max_payload,"归档大小超过限制");
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream << "PLATE-RESULT 1\n" << "size " << body.size() << '\n'
           << "code " << hex_fingerprint(fingerprint(body)) << '\n' << body;
    return stream.str();
}

Archive decode_archive(std::istream& stream) {
    int version = 0;
    line(stream,"PLATE-RESULT",version);
    require(version == 1,"归档版本错误");
    std::size_t size = 0;
    std::string digest;
    line(stream,"size",size);
    line(stream,"code",digest);
    auto data = read_exact(stream,size);
    require(stream.peek() == std::char_traits<char>::eof(),"归档尾部有多余数据");
    require(hex_fingerprint(fingerprint(data)) == digest,"归档内容校验不匹配");
    auto archive = parse_payload(data);
    archive.digest = digest;
    return archive;
}

Archive load_archive(const std::string& path) {
    std::ifstream stream(path,std::ios::binary);
    require(static_cast<bool>(stream),"无法打开归档");
    return decode_archive(stream);
}

std::string save_archive(const std::string& path, const Problem& plan, const Snapshot& snapshot) {
    const auto data = encode_archive(plan,snapshot);
    Temporary temp(path);
    {
        std::ofstream stream(temp.path(), std::ios::binary|std::ios::trunc);
        require(static_cast<bool>(stream),"无法写入临时归档");
        stream.write(data.data(),static_cast<std::streamsize>(data.size()));
        stream.close();
        require(static_cast<bool>(stream),"临时归档写入失败");
    }
    std::error_code error;
    std::filesystem::create_hard_link(temp.path(),path,error);
    if (error) {
        require(error == std::errc::file_exists,"归档发布失败: " + error.message());
        require(read_file(path,data.size()) == data,"目标文件已有不同归档");
        return "duplicate";
    }
    return "created";
}

bool verify_archive(const Archive& archive, double tolerance) {
    require(std::isfinite(tolerance) && tolerance >= 0. && tolerance <= 1e-6,"复验容差无效");
    auto replayed = run_problem(archive.plan);
    if (archive.snapshot.time != replayed.final.time ||
        archive.snapshot.steps != replayed.final.steps ||
        archive.snapshot.field.size() != replayed.final.field.size())
        return false;
    for (std::size_t i = 0; i < replayed.final.field.size(); ++i) {
        if (!close(replayed.final.field[i],archive.snapshot.field[i],tolerance)) return false;
    }
    return close(replayed.final.balance.input,archive.snapshot.balance.input,tolerance) &&
        close(replayed.final.balance.outward,archive.snapshot.balance.outward,tolerance) &&
        close(replayed.final.balance.integrated,archive.snapshot.balance.integrated,tolerance);
}

void print_archive(std::ostream& stream, const Archive& archive) {
    stream.imbue(std::locale::classic());
    stream << std::setprecision(12);
    stream << "archive=" << archive.digest << " time_us=" << archive.snapshot.time
           << " grid=" << archive.plan.nx << 'x' << archive.plan.ny
           << " max_error=" << archive.assessment.max_error
           << " residual=" << archive.assessment.physical_residual
           << " passed=" << (archive.assessment.accuracy_pass ? "yes":"no") << '\n';
}

void export_field(std::ostream& stream, const Archive& archive) {
    Grid grid(archive.plan);
    grid.require_field(archive.snapshot.field);
    stream.imbue(std::locale::classic());
    stream << std::setprecision(15) << "i,j,x,y,temperature,reference\n";
    Reference reference(archive.plan);
    for (int j = 0; j <= grid.ny(); ++j) {
        for (int i = 0; i <= grid.nx(); ++i) {
            const auto x = i == grid.nx() ? grid.width():grid.x(i);
            const auto y = j == grid.ny() ? grid.height():grid.y(j);
            stream << i << ',' << j << ',' << x << ',' << y << ','
                   << archive.plan.ambient+grid.node(archive.snapshot.field,i,j) << ','
                   << archive.plan.ambient+reference.evaluate(archive.snapshot.time,x,y) << '\n';
        }
    }
    if (!stream) throw std::runtime_error("温度场导出失败");
}
} // namespace comfort
