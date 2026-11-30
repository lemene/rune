#pragma once

// Native BAM input: BGZF block decompression + BAM record parsing -> SAM text
// lines. Only needs zlib (libz); no htslib dependency. Built when
// RUNE_HAVE_ZLIB is defined (Makefile auto-detects zlib); otherwise gen-y
// falls back to the `samtools view` pipe in sequence.hpp.
//
// gen-y consumes exactly the first 10 SAM fields (flag/qname/rname/pos/cigar/
// seq), all of which are native BAM record fields — no MD/NM tags required.

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#ifdef RUNE_HAVE_ZLIB
#include <zlib.h>

// Sequential BGZF reader: transparently inflates concatenated gzip members.
// BGZF is streamable, so '-' (stdin) works too.
struct BgzfReader {
    FILE* f = nullptr;
    std::vector<unsigned char> buf;
    size_t pos = 0;
    bool eof = false;

    explicit BgzfReader(FILE* fp) : f(fp) { buf.reserve(65280); }

    [[noreturn]] static void die(const char* msg) {
        fprintf(stderr, "[rune] %s\n", msg);
        exit(2);
    }

    bool refill() {
        unsigned char hdr[18];
        size_t got = fread(hdr, 1, 18, f);
        if (got == 0) { eof = true; return false; }          // clean EOF
        if (got != 18 || hdr[0] != 0x1f || hdr[1] != 0x8b ||
            hdr[2] != 0x08 || hdr[3] != 0x04 || hdr[12] != 'B' || hdr[13] != 'C')
            die("invalid BGZF block header (not a BAM?)");
        unsigned bsize = (unsigned)hdr[16] | ((unsigned)hdr[17] << 8); // total block size - 1
        size_t cdata = bsize + 1 - 18 - 8;
        std::vector<unsigned char> comp(cdata);
        unsigned char trailer[8];
        if (fread(comp.data(), 1, cdata, f) != cdata ||
            fread(trailer, 1, 8, f) != 8)
            die("truncated BGZF block");
        unsigned isize = (unsigned)trailer[4] | ((unsigned)trailer[5] << 8) |
                         ((unsigned)trailer[6] << 16) | ((unsigned)trailer[7] << 24);
        if (isize == 0) { eof = true; return false; }        // EOF marker block
        z_stream zs;
        memset(&zs, 0, sizeof(zs));
        if (inflateInit2(&zs, -15) != Z_OK)                  // raw deflate
            die("inflateInit failed");
        buf.resize(isize);
        zs.next_in = comp.data();
        zs.avail_in = (uInt)cdata;
        zs.next_out = buf.data();
        zs.avail_out = isize;
        int rc = inflate(&zs, Z_FINISH);
        uLong produced = isize - zs.avail_out;
        inflateEnd(&zs);
        if (rc != Z_STREAM_END || produced != (uLong)isize)
            die("BGZF inflate failed");
        pos = 0;
        return true;
    }

    int get() {
        if (pos >= buf.size() && !refill()) return -1;
        return buf[pos++];
    }

    bool read(void* dst, size_t n) {
        unsigned char* p = (unsigned char*)dst;
        while (n) {
            if (pos >= buf.size() && !refill()) return false;
            size_t take = std::min(n, buf.size() - pos);
            memcpy(p, buf.data() + pos, take);
            pos += take; p += take; n -= take;
        }
        return true;
    }
};

inline int32_t le_i32(const unsigned char* p) {
    return (int32_t)((uint32_t)p[0] | ((uint32_t)p[1] << 8) |
                     ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24));
}
inline uint16_t le_u16(const unsigned char* p) {
    return (uint16_t)((uint16_t)p[0] | ((uint16_t)p[1] << 8));
}

// Parses BAM and emits one SAM-format line (first 10 fields) per record.
struct BamLineSource {
    BgzfReader br;
    std::vector<std::string> refnames;
    std::vector<unsigned char> rec;
    std::string qname, cigar, seqstr, qualstr;

    static const char* CIGAR_OPS;
    static char SEQ_NT16[16];

    explicit BamLineSource(FILE* fp) : br(fp) { parse_header(); }

    [[noreturn]] static void die(const char* msg) {
        fprintf(stderr, "[rune] %s\n", msg);
        exit(2);
    }

    void parse_header() {
        char magic[4];
        if (!br.read(magic, 4) || memcmp(magic, "BAM\1", 4) != 0)
            die("not a BAM file (bad magic)");
        unsigned char b4[4];
        if (!br.read(b4, 4)) die("truncated BAM header");
        int32_t l_text = le_i32(b4);
        for (int32_t i = 0; i < l_text; i++) if (br.get() < 0) die("truncated BAM header");
        if (!br.read(b4, 4)) die("truncated BAM header");
        int32_t n_ref = le_i32(b4);
        refnames.reserve(n_ref > 0 ? (size_t)n_ref : 0);
        for (int32_t r = 0; r < n_ref; r++) {
            if (!br.read(b4, 4)) die("truncated BAM reference block");
            int32_t l_name = le_i32(b4);
            if (l_name <= 0) die("bad reference name length");
            std::vector<char> nm((size_t)l_name);
            if (!br.read(nm.data(), (size_t)l_name)) die("truncated BAM reference block");
            if (!br.read(b4, 4)) die("truncated BAM reference block");   // l_ref
            refnames.emplace_back(nm.data(), strlen(nm.data()));
        }
    }

    void decode_cigar(const unsigned char* p, uint32_t n, std::string& out) {
        char tmp[24];
        out.clear();
        for (uint32_t i = 0; i < n; i++, p += 4) {
            uint32_t v = (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
                         ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
            snprintf(tmp, sizeof(tmp), "%d%c", (int)(v >> 4), CIGAR_OPS[v & 0xF]);
            out += tmp;
        }
    }

    void decode_seq(const unsigned char* p, int32_t l_seq, std::string& out) {
        out.clear();
        out.reserve((size_t)l_seq);
        for (int32_t i = 0; i < l_seq; i++) {
            unsigned char c = p[i >> 1];
            out.push_back(SEQ_NT16[(i & 1) ? (c & 0xF) : (c >> 4)]);
        }
    }

    // Returns false at clean EOF.
    bool next(std::string& out) {
        unsigned char b4[4];
        if (!br.read(b4, 4)) return false;
        int32_t bsize = le_i32(b4);
        if (bsize < 32) die("bad BAM record size");
        rec.resize((size_t)bsize);
        if (!br.read(rec.data(), (size_t)bsize)) die("truncated BAM record");
        const unsigned char* p = rec.data();
        int32_t refID   = le_i32(p);
        int32_t pos0    = le_i32(p + 4);
        uint32_t l_read_name = p[8];
        uint32_t mapq   = p[9];
        // p+10..11: bin
        uint32_t n_cigar_op = le_u16(p + 12);
        uint32_t flag   = le_u16(p + 14);
        int32_t l_seq   = le_i32(p + 16);
        // p+20..31: next_refID, next_pos, tlen
        const unsigned char* rname = p + 32;
        if (l_read_name == 0 || 32 + l_read_name + (size_t)n_cigar_op * 4 +
            (size_t)(l_seq + 1) / 2 + (size_t)l_seq > (size_t)bsize)
            die("corrupt BAM record");
        const unsigned char* cigp  = rname + l_read_name;
        const unsigned char* seqp  = cigp + (size_t)n_cigar_op * 4;
        const unsigned char* qualp = seqp + (size_t)(l_seq + 1) / 2;

        qname.assign((const char*)rname, l_read_name - 1);   // strip trailing NUL
        decode_cigar(cigp, n_cigar_op, cigar);
        decode_seq(seqp, l_seq, seqstr);
        bool has_qual = false;
        for (int32_t i = 0; i < l_seq; i++) if (qualp[i] != 0xFF) { has_qual = true; break; }
        qualstr.clear();
        if (has_qual) {
            qualstr.reserve((size_t)l_seq);
            for (int32_t i = 0; i < l_seq; i++)
                qualstr.push_back(qualp[i] == 0xFF ? '*' : (char)(qualp[i] + 33));
        }
        const char* rn = (refID < 0 || (size_t)refID >= refnames.size())
                         ? "*" : refnames[(size_t)refID].c_str();

        out.clear();
        out.reserve(qname.size() + cigar.size() + seqstr.size() * 2 + 64);
        char hdr[64];
        snprintf(hdr, sizeof(hdr), "%s\t%u\t%s\t%d\t%u\t",
                 qname.c_str(), flag, rn, pos0 + 1, mapq);
        out += hdr;
        out += cigar; out += "\t*\t0\t0\t";
        out += seqstr; out += '\t';
        if (has_qual) out += qualstr; else out += '*';
        return true;
    }
};

const char* BamLineSource::CIGAR_OPS = "MIDNSHP=X";
char BamLineSource::SEQ_NT16[16] = {'=', 'A', 'C', 'M', 'G', 'S', 'V', 'T',
                                    'W', 'Y', 'H', 'K', 'N', 'O', 'B', 'U'};

// Unified line source: SAM text / gz via FILE*, BAM natively via zlib.
struct LineSource {
    FILE* f = nullptr;
    std::string path;
    std::unique_ptr<BamLineSource> bam;   // set iff native BAM mode

    explicit LineSource(const std::string& p) : path(p) {
        if (is_bam(p)) {
            FILE* fp = (p == "-") ? stdin : fopen(p.c_str(), "rb");
            if (!fp) { fprintf(stderr, "[rune] cannot open BAM: %s\n", p.c_str()); exit(2); }
            bam.reset(new BamLineSource(fp));
        } else {
            f = open_text(p);
        }
    }

    bool next(std::string& line) {
        if (bam) return bam->next(line);
        return read_line(f, line);
    }

    void close() {
        if (bam) {
            if (bam->br.f && bam->br.f != stdin) fclose(bam->br.f);
        } else {
            close_text(f, path);
        }
    }
};

#else
// No zlib at build time: BAM goes through the samtools pipe as before.
struct LineSource {
    FILE* f = nullptr;
    std::string path;

    explicit LineSource(const std::string& p) : f(open_text(p)), path(p) {}
    bool next(std::string& line) { return read_line(f, line); }
    void close() { close_text(f, path); }
};
#endif
