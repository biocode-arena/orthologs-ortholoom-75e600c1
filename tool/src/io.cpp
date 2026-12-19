#include "io.hpp"
#include "matrix.hpp"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <unordered_set>

namespace ortholoom {
namespace {

uint64_t parse_octal(const char* buf, size_t n) {
    uint64_t val = 0;
    size_t i = 0;
    while (i < n && (buf[i] == ' ' || buf[i] == '\0')) ++i;
    for (; i < n; ++i) {
        char c = buf[i];
        if (c == ' ' || c == '\0') break;
        if (c < '0' || c > '7') {
            throw std::runtime_error("Invalid octal field in tar header");
        }
        val = (val << 3) + static_cast<uint64_t>(c - '0');
    }
    return val;
}

uint64_t parse_tar_size(const char* buf, size_t n) {
    // Support GNU base-256 size just in case
    if (static_cast<unsigned char>(buf[0]) & 0x80) {
        uint64_t val = static_cast<unsigned char>(buf[0]) & 0x7f;
        for (size_t i = 1; i < n; ++i) {
            val = (val << 8) | static_cast<unsigned char>(buf[i]);
        }
        return val;
    }
    return parse_octal(buf, n);
}

bool is_zero_block(const char* buf) {
    for (size_t i = 0; i < 512; ++i) {
        if (buf[i] != 0) return false;
    }
    return true;
}

bool ends_with_faa(const std::string& name) {
    return name.size() > 4 && name.compare(name.size() - 4, 4, ".faa") == 0;
}

std::string strip_prefix_and_check(const std::string& raw_name) {
    std::string s = raw_name;
    if (s.rfind("./", 0) == 0) s = s.substr(2);
    return s;
}

void parse_fasta_buffer(
    const char* data,
    size_t size,
    uint32_t species_id,
    const std::string& species_name,
    std::vector<Protein>& out_proteins,
    std::unordered_set<std::string>& seen_ids) {

    std::string cur_id;
    std::vector<uint8_t> cur_seq;
    bool in_record = false;
    size_t added = 0;

    auto flush = [&]() {
        if (!in_record) return;
        if (cur_id.empty()) {
            throw std::runtime_error("Empty protein ID in " + species_name);
        }
        if (!seen_ids.insert(cur_id).second) {
            throw std::runtime_error("Duplicate protein ID: " + cur_id);
        }
        Protein p;
        p.species_id = species_id;
        p.name = std::move(cur_id);
        p.seq = std::move(cur_seq);
        cur_id.clear();
        cur_seq.clear();
        out_proteins.push_back(std::move(p));
        ++added;
    };

    size_t pos = 0;
    while (pos < size) {
        const char* nl = static_cast<const char*>(std::memchr(data + pos, '\n', size - pos));
        size_t line_end = nl ? static_cast<size_t>(nl - data) : size;
        size_t len = line_end - pos;
        while (len > 0 && (data[pos + len - 1] == '\r' || data[pos + len - 1] == ' ' || data[pos + len - 1] == '\t')) {
            --len;
        }
        size_t start = pos;
        while (len > 0 && (data[start] == ' ' || data[start] == '\t')) {
            ++start;
            --len;
        }
        if (len > 0) {
            if (data[start] == '>') {
                flush();
                in_record = true;
                size_t id_start = start + 1;
                size_t id_end = id_start;
                while (id_end < start + len && !std::isspace(static_cast<unsigned char>(data[id_end]))) {
                    ++id_end;
                }
                cur_id.assign(data + id_start, id_end - id_start);
            } else if (in_record) {
                cur_seq.reserve(cur_seq.size() + len);
                for (size_t i = start; i < start + len; ++i) {
                    unsigned char c = static_cast<unsigned char>(data[i]);
                    if (c == '*' || c == '-' || c == '.' || std::isspace(c)) continue;
                    cur_seq.push_back(aa_to_code(static_cast<char>(c)));
                }
            }
        }
        pos = nl ? (line_end + 1) : size;
    }
    flush();

    if (added == 0) {
        throw std::runtime_error("No FASTA records found in " + species_name);
    }
}

} // namespace

Dataset read_proteomes_tar(const std::string& tar_path) {
    std::ifstream in(tar_path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Cannot open tar archive: " + tar_path);
    }

    struct RawFile {
        std::string name;
        std::vector<char> bytes;
    };
    std::vector<RawFile> files;
    std::string pending_long_name;
    char hdr[512];

    while (in.read(hdr, 512)) {
        if (is_zero_block(hdr)) break;

        char name_buf[101];
        std::memcpy(name_buf, hdr, 100);
        name_buf[100] = '\0';

        char prefix_buf[156];
        std::memcpy(prefix_buf, hdr + 345, 155);
        prefix_buf[155] = '\0';

        std::string name;
        if (!pending_long_name.empty()) {
            name = std::move(pending_long_name);
            pending_long_name.clear();
        } else if (prefix_buf[0] != '\0' && std::memcmp(hdr + 257, "ustar", 5) == 0) {
            name = std::string(prefix_buf) + "/" + std::string(name_buf);
        } else {
            name = name_buf;
        }

        uint64_t fsize = parse_tar_size(hdr + 124, 12);
        char typeflag = hdr[156];
        uint64_t padded = (fsize + 511ULL) & ~511ULL;

        if (typeflag == 'L') {
            std::string longn(fsize, '\0');
            if (fsize > 0 && !in.read(&longn[0], static_cast<std::streamsize>(fsize))) {
                throw std::runtime_error("Truncated GNU longname in tar");
            }
            if (padded > fsize) in.seekg(static_cast<std::streamoff>(padded - fsize), std::ios::cur);
            while (!longn.empty() && longn.back() == '\0') longn.pop_back();
            pending_long_name = std::move(longn);
            continue;
        }

        if (typeflag == 'x' || typeflag == 'g') {
            // Skip PAX extended header (basic support: parse path if present)
            std::string pax(fsize, '\0');
            if (fsize > 0 && !in.read(&pax[0], static_cast<std::streamsize>(fsize))) {
                throw std::runtime_error("Truncated PAX header in tar");
            }
            if (padded > fsize) in.seekg(static_cast<std::streamoff>(padded - fsize), std::ios::cur);
            if (typeflag == 'x') {
                size_t p = 0;
                while (p < pax.size()) {
                    size_t sp = pax.find(' ', p);
                    if (sp == std::string::npos) break;
                    size_t rec_len = 0;
                    try {
                        rec_len = static_cast<size_t>(std::stoul(pax.substr(p, sp - p)));
                    } catch (...) {
                        break;
                    }
                    if (rec_len == 0 || p + rec_len > pax.size()) break;
                    std::string rec = pax.substr(sp + 1, rec_len - (sp + 1 - p));
                    if (!rec.empty() && rec.back() == '\n') rec.pop_back();
                    if (rec.rfind("path=", 0) == 0) {
                        pending_long_name = rec.substr(5);
                    }
                    p += rec_len;
                }
            }
            continue;
        }

        if (typeflag == '0' || typeflag == '\0') {
            std::string clean_name = strip_prefix_and_check(name);
            if (!ends_with_faa(clean_name)) {
                throw std::runtime_error("Unexpected non-.faa archive member: " + name);
            }
            RawFile rf;
            rf.name = std::move(clean_name);
            rf.bytes.resize(fsize);
            if (fsize > 0 && !in.read(rf.bytes.data(), static_cast<std::streamsize>(fsize))) {
                throw std::runtime_error("Truncated file in tar: " + rf.name);
            }
            if (padded > fsize) in.seekg(static_cast<std::streamoff>(padded - fsize), std::ios::cur);
            files.push_back(std::move(rf));
        } else {
            throw std::runtime_error("Unsupported tar member type for: " + name);
        }
    }

    if (files.empty()) {
        throw std::runtime_error("No .faa files found in tar archive");
    }

    // Sort species deterministically by filename
    std::sort(files.begin(), files.end(), [](const RawFile& a, const RawFile& b) {
        return a.name < b.name;
    });

    Dataset ds;
    ds.species_names.reserve(files.size());
    ds.species_aa.assign(files.size(), 0);
    ds.species_count.assign(files.size(), 0);

    std::unordered_set<std::string> seen_ids;
    for (uint32_t s = 0; s < files.size(); ++s) {
        ds.species_names.push_back(files[s].name);
        size_t before = ds.proteins.size();
        parse_fasta_buffer(
            files[s].bytes.data(), files[s].bytes.size(),
            s, files[s].name, ds.proteins, seen_ids);
        // Sort proteins within each species by opaque ID for full determinism
        std::sort(ds.proteins.begin() + static_cast<std::ptrdiff_t>(before), ds.proteins.end(),
            [](const Protein& a, const Protein& b) { return a.name < b.name; });
        ds.species_count[s] = static_cast<uint32_t>(ds.proteins.size() - before);
    }

    // Assign canonical sequential IDs and compute residue totals
    ds.total_aa = 0;
    for (uint32_t i = 0; i < ds.proteins.size(); ++i) {
        ds.proteins[i].id = i;
        uint32_t len = ds.proteins[i].length();
        ds.species_aa[ds.proteins[i].species_id] += len;
        ds.total_aa += len;
    }

    return ds;
}

void write_orthogroups_tsv(
    const std::string& out_path,
    const Dataset& ds,
    const std::vector<uint32_t>& group_of_protein) {

    const uint32_t n = ds.num_proteins();
    if (group_of_protein.size() != n) {
        throw std::runtime_error("Partition size mismatch");
    }

    // Group proteins deterministically and relabel groups by smallest protein name
    std::vector<uint32_t> order(n);
    for (uint32_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        if (group_of_protein[a] != group_of_protein[b]) return group_of_protein[a] < group_of_protein[b];
        return ds.proteins[a].name < ds.proteins[b].name;
    });

    struct GroupBlock {
        uint32_t start;
        uint32_t count;
        std::string key;
    };
    std::vector<GroupBlock> blocks;
    for (uint32_t i = 0; i < n; ) {
        uint32_t g = group_of_protein[order[i]];
        uint32_t j = i + 1;
        while (j < n && group_of_protein[order[j]] == g) ++j;
        blocks.push_back({i, j - i, ds.proteins[order[i]].name});
        i = j;
    }
    std::sort(blocks.begin(), blocks.end(), [](const GroupBlock& a, const GroupBlock& b) {
        return a.key < b.key;
    });

    FILE* fp = std::fopen(out_path.c_str(), "wb");
    if (!fp) {
        throw std::runtime_error("Cannot open output file: " + out_path);
    }
    // Use large write buffer
    std::vector<char> buf(1 << 16);
    std::setvbuf(fp, buf.data(), _IOFBF, buf.size());

    for (size_t gi = 0; gi < blocks.size(); ++gi) {
        const auto& b = blocks[gi];
        for (uint32_t k = 0; k < b.count; ++k) {
            const std::string& pname = ds.proteins[order[b.start + k]].name;
            std::fprintf(fp, "OG%07zu\t%s\n", gi + 1, pname.c_str());
        }
    }
    if (std::fflush(fp) != 0 || std::fclose(fp) != 0) {
        throw std::runtime_error("Error writing output file: " + out_path);
    }
}

} // namespace ortholoom
