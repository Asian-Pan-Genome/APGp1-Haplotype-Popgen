#!/usr/bin/env python3

import gzip
import sys

vcf = sys.argv[1]
out = sys.argv[2]

opener = gzip.open if vcf.endswith(".gz") else open

with opener(vcf, "rt") as f, open(out, "w") as o:

    o.write(
        "CHROM\tPOS\tBUBBLE_ID\tREF_LEN\t"
        "N_ALT\tALT_LEN_MIN\tALT_LEN_MAX\t"
        "MAX_ALLELE_LEN\tMAX_LEN_DIFF\n"
    )

    for line in f:
        if line.startswith("#"):
            continue

        x = line.rstrip().split("\t")

        chrom = x[0]
        pos   = x[1]
        vid   = x[2]
        ref   = x[3]
        alts  = x[4].split(",")

        # sequence-resolved alleles only
        if any(a.startswith("<") for a in alts):
            continue

        ref_len = len(ref)
        alt_lens = [len(a) for a in alts]

        max_allele_len = max([ref_len] + alt_lens)
        max_len_diff = max(abs(alt_len - ref_len) for alt_len in alt_lens)

        o.write(
            f"{chrom}\t{pos}\t{vid}\t{ref_len}\t"
            f"{len(alts)}\t{min(alt_lens)}\t"
            f"{max(alt_lens)}\t{max_allele_len}\t"
            f"{max_len_diff}\n"
        )
