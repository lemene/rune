#pragma once

// format.hpp - rune output format v2 (block) with v1 (flat TSV) compatibility.
//
// v2 grammar (see docs/format-v2.md):
//   file       := '## <type> v2' '## columns: ...' ['## params: ...'] block*
//   block      := '>read_name' ['\t' key=value ...] '\n' region-row*
//   region-row := tab-separated fields, schema fixed by the columns line
// An empty block (header with no rows) means "this read has no regions".
// v1 flat TSV is auto-detected by the first line (a header row containing
// Read_Name, no leading '##') and remains readable by train / predict -x / gen-y.

#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cctype>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>

#include "sequence.hpp"

struct XRow {
    std::string read;
    uint32_t start = 0, m = 0, read_len = 0;
    float zero_ratio = 0, boundary_ratio = 0, region_rel = 0, thr_rel = 0;
};

struct YRow {
    std::string read;
    uint32_t s = 0, e = 0;                 // e is exclusive, original X coordinates
    long long mm = 0, ins = 0, del = 0;
    int covered = 1;
};

static const char* X_V2_TYPE    = "rune-x";
static const char* Y_V2_TYPE    = "rune-y";
static const char* REG_V2_TYPE  = "rune-regions";

// v2 X rows carry 5 columns; Read_Zero_Ratio is a read-level attribute and
// lives in the block header (zero_ratio=...), not in every region row.
static const char* X_COLUMNS =
    "Start\tLength\tBoundary_Cov_Ratio\tRegion_Rel_Cov\tThreshold_Rel_Pos";
static const char* Y_COLUMNS =
    "Region_Start\tRegion_End\tMismatch\tInsertion\tDeletion\tCovered";
static const char* REG_COLUMNS =
    "Start\tLength\tPredicted_Errors";

// v1 flat headers (still accepted on input, produced by export-tsv).
static const char* X_HEADER =
    "Read_Name\tStart\tLength\tRead_Zero_Ratio\tBoundary_Cov_Ratio\tRegion_Rel_Cov\tThreshold_Rel_Pos";
static const char* Y_HEADER =
    "Read_Name\tRegion_Start\tRegion_End\tMismatch\tInsertion\tDeletion\tCovered";

static inline void write_prologue(FILE* fo, const char* type, const char* columns,
                                  const char* params)
{
    fprintf(fo, "## %s v2\n", type);
    fprintf(fo, "## columns: %s\n", columns);
    if (params && params[0]) fprintf(fo, "## params: %s\n", params);
}

// Start offsets of the first n tab-separated fields of `line` (fields are
// parsed with atoll/strtof on line.c_str() + pos[i]; no per-field allocation).
static inline int tab_fields(const std::string& line, size_t* pos, int n) {
    int nf = 0; size_t p = 0;
    while (nf < n) {
        pos[nf++] = p;
        size_t nt = line.find('\t', p);
        if (nt == std::string::npos) break;
        p = nt + 1;
    }
    return nf;
}

// Extract the read name from a v2 block header ('>' prefix, attributes cut off).
static inline std::string block_header_name(const std::string& line) {
    size_t t1 = line.find('\t');
    return (t1 == std::string::npos) ? line.substr(1) : line.substr(1, t1 - 1);
}

// Read one key=value attribute list (everything after the first tab).
static inline void parse_block_attrs(const std::string& line,
                                     std::unordered_map<std::string, std::string>& attrs)
{
    size_t t1 = line.find('\t');
    if (t1 == std::string::npos) return;
    size_t p = t1 + 1;
    while (p < line.size()) {
        size_t nt = line.find('\t', p);
        std::string kv = line.substr(p, nt == std::string::npos ? std::string::npos : nt - p);
        size_t eq = kv.find('=');
        if (eq != std::string::npos) attrs[kv.substr(0, eq)] = kv.substr(eq + 1);
        if (nt == std::string::npos) break;
        p = nt + 1;
    }
}

struct XInput {
    std::vector<XRow> rows;                          // file order
    std::unordered_map<std::string, long long> read_len;  // v2 headers only
};

// Reads an X file in either format. v2 rows are grouped by read and sorted by
// (read, start) as written by gen-x; v1 rows keep file order.
static inline XInput read_x_file(const std::string& path) {
    XInput X;
    FILE* f = open_text(path);
    std::string line;
    if (!read_line(f, line)) { fprintf(stderr, "[rune] X file is empty: %s\n", path.c_str()); exit(2); }
    bool v2 = (line.rfind("##", 0) == 0);
    if (v2) {
        std::string cols;
        if (read_line(f, cols) && cols.rfind("## columns: ", 0) == 0) {
            if (cols != std::string("## columns: ") + X_COLUMNS)
                fprintf(stderr, "[rune] warning: unexpected X columns line in %s\n", path.c_str());
        }
        std::string cur;
        uint32_t cur_len = 0;
        float cur_zr = 0;          // Read_Zero_Ratio from the block header
        bool have = false;
        while (read_line(f, line)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                cur = block_header_name(line);
                have = true;
                cur_len = 0;
                cur_zr = 0;
                std::unordered_map<std::string, std::string> attrs;
                parse_block_attrs(line, attrs);
                auto it = attrs.find("length");
                if (it != attrs.end()) {
                    cur_len = (uint32_t)atoll(it->second.c_str());
                    X.read_len[cur] = (long long)cur_len;
                }
                auto iz = attrs.find("zero_ratio");
                if (iz != attrs.end()) cur_zr = strtof(iz->second.c_str(), nullptr);
                continue;
            }
            if (line[0] == '#') continue;
            if (!have) continue;
            size_t pos[8];
            int nf = tab_fields(line, pos, 5);
            if (nf < 5) continue;
            const char* cs = line.c_str();
            XRow r;
            r.read = cur;
            r.read_len = cur_len;
            r.start = (uint32_t)atoll(cs + pos[0]);
            r.m = (uint32_t)atoll(cs + pos[1]);
            r.boundary_ratio = strtof(cs + pos[2], nullptr);
            r.region_rel = strtof(cs + pos[3], nullptr);
            r.thr_rel = strtof(cs + pos[4], nullptr);
            r.zero_ratio = cur_zr;   // read-level value from the header
            X.rows.push_back(std::move(r));
        }
    } else {
        // v1 flat TSV: locate columns by name.
        size_t hpos[16];
        int hnf = tab_fields(line, hpos, 16);
        int col_read = -1, col_start = -1, col_len = -1;
        int col_zr = -1, col_bcr = -1, col_rrc = -1, col_trp = -1;
        for (int i = 0; i < hnf; i++) {
            std::string c = (i + 1 < hnf) ? line.substr(hpos[i], hpos[i + 1] - hpos[i] - 1)
                                          : line.substr(hpos[i]);
            if (c == "Read_Name") col_read = i;
            else if (c == "Start") col_start = i;
            else if (c == "Length") col_len = i;
            else if (c == "Read_Zero_Ratio") col_zr = i;
            else if (c == "Boundary_Cov_Ratio") col_bcr = i;
            else if (c == "Region_Rel_Cov") col_rrc = i;
            else if (c == "Threshold_Rel_Pos") col_trp = i;
        }
        if (col_read < 0 || col_start < 0) {
            fprintf(stderr, "[rune] X is missing Read_Name/Start columns: %s\n", path.c_str());
            exit(2);
        }
        while (read_line(f, line)) {
            if (line.empty()) continue;
            size_t pos[16];
            int nf = tab_fields(line, pos, 16);
            if (col_read >= nf || col_start >= nf) continue;
            const char* cs = line.c_str();
            XRow r;
            r.read = (col_read + 1 < nf) ? line.substr(pos[col_read], pos[col_read + 1] - pos[col_read] - 1)
                                         : line.substr(pos[col_read]);
            r.start = (uint32_t)atoll(cs + pos[col_start]);
            if (col_len >= 0 && col_len < nf) r.m = (uint32_t)atoll(cs + pos[col_len]);
            if (col_zr >= 0 && col_zr < nf) r.zero_ratio = strtof(cs + pos[col_zr], nullptr);
            if (col_bcr >= 0 && col_bcr < nf) r.boundary_ratio = strtof(cs + pos[col_bcr], nullptr);
            if (col_rrc >= 0 && col_rrc < nf) r.region_rel = strtof(cs + pos[col_rrc], nullptr);
            if (col_trp >= 0 && col_trp < nf) r.thr_rel = strtof(cs + pos[col_trp], nullptr);
            X.rows.push_back(std::move(r));
        }
        // v1 rows carry no read length (read_len stays empty).
    }
    close_text(f, path);
    return X;
}

// Reads a Y file in either format. v1's optional 7th Covered column defaults
// to 1 when absent (matching the historical train-side behavior).
static inline std::vector<YRow> read_y_file(const std::string& path) {
    std::vector<YRow> rows;
    FILE* f = open_text(path);
    std::string line;
    if (!read_line(f, line)) { fprintf(stderr, "[rune] Y file is empty: %s\n", path.c_str()); exit(2); }
    bool v2 = (line.rfind("##", 0) == 0);
    if (v2) {
        std::string cur;
        bool have = false;
        while (read_line(f, line)) {
            if (line.empty()) continue;
            if (line[0] == '>') { cur = block_header_name(line); have = true; continue; }
            if (line[0] == '#') continue;
            if (!have) continue;
            size_t pos[8];
            int nf = tab_fields(line, pos, 6);
            if (nf < 6) continue;
            const char* cs = line.c_str();
            YRow r;
            r.read = cur;
            r.s = (uint32_t)atoll(cs + pos[0]);
            r.e = (uint32_t)atoll(cs + pos[1]);
            r.mm = atoll(cs + pos[2]);
            r.ins = atoll(cs + pos[3]);
            r.del = atoll(cs + pos[4]);
            r.covered = (int)atoll(cs + pos[5]);
            rows.push_back(std::move(r));
        }
    } else {
        while (read_line(f, line)) {
            if (line.empty()) continue;
            size_t pos[8];
            int nf = tab_fields(line, pos, 7);
            if (nf < 6) continue;
            const char* cs = line.c_str();
            YRow r;
            r.read = (nf >= 2) ? line.substr(pos[0], pos[1] - pos[0] - 1) : line;
            r.s = (uint32_t)atoll(cs + pos[1]);
            r.e = (uint32_t)atoll(cs + pos[2]);
            r.mm = atoll(cs + pos[3]);
            r.ins = atoll(cs + pos[4]);
            r.del = atoll(cs + pos[5]);
            r.covered = (nf >= 7) ? (int)atoll(cs + pos[6]) : 1;
            rows.push_back(std::move(r));
        }
    }
    close_text(f, path);
    return rows;
}
