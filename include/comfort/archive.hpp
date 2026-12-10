#pragma once
#include "comfort/audit.hpp"
#include <iosfwd>
#include <string>

namespace comfort {
struct Archive {
    Problem plan;
    Snapshot snapshot;
    Assessment assessment;
    std::string digest;
};

std::string encode_archive(const Problem& plan, const Snapshot& snapshot);
Archive decode_archive(std::istream& stream);
Archive load_archive(const std::string& path);
std::string save_archive(const std::string& path, const Problem& plan, const Snapshot& snapshot);
bool verify_archive(const Archive& archive, double tolerance);
void print_archive(std::ostream& stream, const Archive& archive);
void export_field(std::ostream& stream, const Archive& archive);
} // namespace comfort
