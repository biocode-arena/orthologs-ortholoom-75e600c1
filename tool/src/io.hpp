#pragma once

#include "common.hpp"
#include <string>
#include <vector>

namespace ortholoom {

Dataset read_proteomes_tar(const std::string& tar_path);

void write_orthogroups_tsv(
    const std::string& out_path,
    const Dataset& ds,
    const std::vector<uint32_t>& group_of_protein);

} // namespace ortholoom
