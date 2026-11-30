# -*- coding: utf-8 -*-
"""Generate a minimal test BAM (pure zlib, no pysam) + matching SAM + ref.fa
+ X block, to verify rune's native BAM reader against the SAM path."""
import struct, zlib, os

REF = "ACGT" * 50  # 200 bp reference
refname = "chr1"

reads = [
    # (qname, flag, pos0, cigar, seq, qual)
    ("r1", 0, 10, "10M5I15M10S", "ACGT" * 10, None),
    ("r2", 16, 50, "5S20M3D15M", "TTGA" * 10, [30] * 40),  # reverse strand
    ("r3", 4, -1, None, "AAAAACCCCC", None),               # unmapped
    ("r4", 2048, 30, "12M", "GGGGCCCCAAAA", None),         # supplementary (skipped by gen-y)
    ("r5", 0, 100, "8M2N40M", "AC" * 24, None),            # skip (N) in cigar
]

def base_code(c):
    codes = {'=':0,'A':1,'C':2,'M':3,'G':4,'S':5,'V':6,'T':7,'W':8,'Y':9,
             'H':10,'K':11,'N':12,'O':13,'B':14,'U':15}
    return codes[c]

def encode_seq(seq):
    out = bytearray()
    for i in range(0, len(seq), 2):
        hi = base_code(seq[i])
        lo = base_code(seq[i+1]) if i+1 < len(seq) else 0
        out.append((hi << 4) | lo)
    return bytes(out)

def encode_cigar(cig):
    ops = "MIDNSHP=X"
    out = bytearray()
    num = ""
    for ch in cig:
        if ch.isdigit(): num += ch
        else:
            out += struct.pack('<I', (int(num) << 4) | ops.index(ch))
            num = ""
    return bytes(out)

def record(qname, flag, pos0, cigar, seq, qual):
    cigar_bin = encode_cigar(cigar) if cigar else b""
    seq_bin = encode_seq(seq)
    if qual is None:
        qual_bin = b'\xff' * len(seq)
    else:
        qual_bin = bytes(qual)
    l_read_name = len(qname) + 1
    bsize = 32 + l_read_name + len(cigar_bin) + len(seq_bin) + len(qual_bin)
    body = struct.pack('<iiBBHHHiiii', 0, pos0, l_read_name, 20,
                       0, len(cigar_bin)//4, flag, len(seq), -1, -1, 0)
    body += qname.encode() + b'\0' + cigar_bin + seq_bin + qual_bin
    return struct.pack('<i', bsize) + body

def bgzf_block(data):
    co = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = co.compress(data) + co.flush()
    bsize = 18 + len(cdata) + 8 - 1
    hdr = b'\x1f\x8b\x08\x04' + struct.pack('<IBBH', 0, 0, 255, 6) \
          + b'BC\x02\x00' + struct.pack('<H', bsize)
    trailer = struct.pack('<II', zlib.crc32(data) & 0xffffffff, len(data))
    return hdr + cdata + trailer

# --- BAM ---
text_header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200\n"
bam = bgzf_block(b'BAM\x01' + struct.pack('<i', len(text_header))
                 + text_header.encode() + struct.pack('<i', 1)
                 + struct.pack('<i', len(refname)+1) + refname.encode() + b'\0'
                 + struct.pack('<i', len(REF)))
for qname, flag, pos0, cigar, seq, qual in reads:
    bam += bgzf_block(record(qname, flag, pos0, cigar, seq, qual))
bam += bgzf_block(b'')  # EOF marker
open(os.path.join(os.path.dirname(__file__), "test_aln.bam"), "wb").write(bam)

# --- matching SAM ---
with open(os.path.join(os.path.dirname(__file__), "test_aln.sam"), "w") as f:
    f.write(text_header)
    for qname, flag, pos0, cigar, seq, qual in reads:
        q = "*" if qual is None else "".join(chr(v+33) for v in qual)
        rname = "*" if flag & 4 else refname
        pos = 0 if flag & 4 else pos0 + 1
        cig = "*" if flag & 4 else cigar
        f.write(f"{qname}\t{flag}\t{rname}\t{pos}\t20\t{cig}\t*\t0\t0\t{seq}\t{q}\n")

# --- reference + faidx ---
d = os.path.dirname(__file__)
with open(d + "/test_ref.fna", "w") as f:
    f.write(">chr1\n")
    for i in range(0, len(REF), 60):
        f.write(REF[i:i+60] + "\n")
with open(d + "/test_ref.fna.fai", "w") as f:
    f.write(f"chr1\t{len(REF)}\t6\t60\t61\n")

print("test files written to", d)
