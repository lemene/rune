#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <vector>

#include "sequence.hpp"

// 2-bit canonical k-mer encoder. Supports k <= 32.
struct KmerCodec {
    int k;
    uint64_t mask;
    explicit KmerCodec(int kk) : k(kk), mask(kk >= 32 ? ~0ULL : ((1ULL << (2 * kk)) - 1)) {}

    bool encode(const char* s, size_t i, uint64_t& out) const {
        uint64_t fwd = 0, rc = 0;
        for (int j = 0; j < k; j++) {
            char c = s[i + j];
            int v;
            switch (c) {
                case 'A': case 'a': v = 0; break;
                case 'C': case 'c': v = 1; break;
                case 'G': case 'g': v = 2; break;
                case 'T': case 't': v = 3; break;
                default: return false;
            }
            fwd = ((fwd << 2) | (uint64_t)v) & mask;
            rc = (rc >> 2) | ((uint64_t)(3 - v) << (2 * (k - 1)));
        }
        out = fwd < rc ? fwd : rc;
        return true;
    }
};

// Canonical k-mer count table (jellyfish -C compatible).
struct KmerTable {
    std::unordered_map<uint64_t, uint32_t> m;

    void load(const std::string& path, const KmerCodec& codec) {
        FILE* f = open_text(path);
        std::string line;
        size_t n = 0;
        while (read_line(f, line)) {
            if (line.empty()) continue;
            size_t tab = line.find('\t'), sp = line.find(' ');
            size_t sep = (tab == std::string::npos) ? sp : (sp == std::string::npos ? tab : std::min(tab, sp));
            if (sep == std::string::npos) continue;
            std::string kmer = line.substr(0, sep);
            uint32_t c = (uint32_t)strtoul(line.c_str() + sep + 1, nullptr, 10);
            if ((int)kmer.size() != codec.k) continue;
            uint64_t code;
            if (codec.encode(kmer.c_str(), 0, code)) { m[code] += c; n++; }
        }
        close_text(f, path);
        fprintf(stderr, "[rune] kmer table: %zu distinct canonical k-mers\n", n);
    }

    inline uint32_t get(uint64_t code) const {
        auto it = m.find(code);
        return it == m.end() ? 0u : it->second;
    }
};

// Median of window counts, sampled from the first sample_reads reads.
inline long long estimate_median_cov(const std::string& reads_path, const KmerTable& table,
                                     const KmerCodec& codec, int k, size_t sample_reads = 4000)
{
    SeqReader rd(reads_path);
    std::string name, seq;
    std::vector<uint64_t> hist(1 << 20, 0);
    uint64_t total = 0; size_t taken = 0;
    while (taken < sample_reads && rd.next(name, seq)) {
        if ((int)seq.size() < k) continue;
        for (size_t i = 0; i + k <= seq.size(); i++) {
            uint64_t code;
            if (codec.encode(seq.c_str(), i, code)) {
                uint32_t c = table.get(code);
                if (c < hist.size()) { hist[c]++; total++; }
            }
        }
        taken++;
    }
    if (total == 0) return 0;
    uint64_t half = total / 2, acc = 0;
    for (size_t c = 0; c < hist.size(); c++) { acc += hist[c]; if (acc >= half) return (long long)c; }
    return 0;
}

// Automatic threshold from the k-mer count histogram (see README): build a
// histogram of table counts, smooth it (moving sum, window 3), and take the
// first qualifying local maximum as the coverage peak c*. The caller then
// uses T = floor(c* * t_ratio).
//
// Why the guards: real data always has a sharp error-k-mer spike at low
// counts (often taller than the coverage peak), and its smoothing creates
// shoulder bumps right next to the cliff — a naive left-to-right local-max
// search lands on those. Guards, all integer-exact (mirrored 1:1 in the
// Python reference):
//   1. position >= 3 (kills the count-1/2 boundary spike);
//   2. SIGNIFICANCE BASELINE = max smoothed height among bins >= 3, NOT the
//      global max. On noisy reads (Badread R10) ~90% of distinct k-mers sit
//      at count 1; a global baseline would suppress every real peak.
//   3. SKIP the initial monotone decay: the error spike's smoothing shoulder
//      decays across the next few bins (85M species at count 1, 5M at 2, ...).
//      The coverage peak is where the histogram RISES again; any local max
//      before that rise is just the spike's shoulder (observed: a 6M-tall
//      bump at count 3 next to the 90M spike, while the true peak at 18 has
//      1.1M). Scanning starts at the first re-rise.
//   4. height >= 10% of the eligible-region baseline (skips tail wiggles);
//   5. LEFT support: min(sm[i-3..i-1]) >= 2% of sm[i] — the peak must rise
//      from a populated slope, not straight out of a spike's cliff wall;
//   6. RIGHT support: min over the next 3 bins >= 5% of sm[i] — coverage
//      peaks decay smoothly (Poisson), error-tail bumps collapse to ~0.
// Returns the peak position (count value), or -1 when no peak qualifies
// (caller falls back to the median estimator).
inline long long estimate_peak_cov(const KmerTable& table)
{
    const size_t CAP = 1 << 20;   // contaminant k-mers can reach huge counts
    uint32_t maxc = 0;
    for (const auto& kv : table.m) if (kv.second > maxc) maxc = kv.second;
    if (maxc < 3) return -1;      // no meaningful histogram
    size_t nbins = (size_t)std::min<uint32_t>(maxc, (uint32_t)CAP) + 1;
    std::vector<uint64_t> hist(nbins, 0);
    for (const auto& kv : table.m) hist[std::min<size_t>(kv.second, CAP)]++;

    // moving sum, window 3 (integer arithmetic: deterministic and easy to
    // mirror exactly in the Python reference implementation)
    std::vector<uint64_t> sm(nbins, 0);
    for (size_t i = 0; i < nbins; i++) {
        uint64_t s = hist[i];
        if (i > 0) s += hist[i - 1];
        if (i + 1 < nbins) s += hist[i + 1];
        sm[i] = s;
    }
    uint64_t H = 0;
    for (size_t i = 3; i < nbins; i++) if (sm[i] > H) H = sm[i];
    if (H == 0) return -1;

    // skip the initial monotone decay (error-spike shoulder)
    size_t i = 3;
    while (i + 1 < nbins && sm[i] <= sm[i - 1]) i++;
    if (i + 1 >= nbins) return -1;   // decayed to the end: no coverage peak

    for (; i + 1 < nbins; i++) {
        if (!(sm[i] > sm[i - 1] && sm[i] >= sm[i + 1])) continue;    // local max
        if (sm[i] * 10 < H) continue;                               // significance
        uint64_t minL = std::min(std::min(sm[i - 3], sm[i - 2]), sm[i - 1]);
        if (minL * 50 < sm[i]) continue;                            // left support
        uint64_t minR = sm[i + 1];
        if (i + 2 < nbins && sm[i + 2] < minR) minR = sm[i + 2];
        if (i + 3 < nbins && sm[i + 3] < minR) minR = sm[i + 3];
        if (minR * 20 < sm[i]) continue;                            // right support
        return (long long)i;
    }
    return -1;
}
