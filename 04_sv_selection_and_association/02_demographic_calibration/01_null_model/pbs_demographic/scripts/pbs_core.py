import math
import numpy as np


def hudson_t(p1, p2, n1, n2):
    """
    PBScan-compatible single-site Hudson FST.

    n1/n2 are numbers of CALLED CHROMOSOMES, not diploid individuals.
    """

    if n1 <= 1 or n2 <= 1:
        return None

    hb = p1 * (1.0 - p2) + p2 * (1.0 - p1)

    if hb <= 0 or not math.isfinite(hb):
        return None

    hw = (
        (p1 - p2) ** 2
        - p1 * (1.0 - p1) / (n1 - 1.0)
        - p2 * (1.0 - p2) / (n2 - 1.0)
    )

    fst = hw / hb

    if not math.isfinite(fst):
        return None

    if 1.0 - fst <= 0:
        return None

    t = -math.log(1.0 - fst)

    if not math.isfinite(t):
        return None

    return fst, t


def pbscan_site(ac, nind, maf):
    """
    Reproduce PBScan single-site PBS from diploid genotype calls.

    Parameters
    ----------
    ac:
        ALT chromosome counts for pop1/pop2/pop3.
    nind:
        numbers of called DIPLOID individuals for pop1/pop2/pop3.
    maf:
        PBScan -maf threshold.
    """

    # Convert called diploid individuals -> called chromosomes.
    an = [2 * int(n) for n in nind]

    if min(nind) <= 1:
        return None

    if min(an) <= 2:
        return None

    alt_total = sum(ac)
    total_an = sum(an)
    ref_total = total_an - alt_total

    if alt_total <= 0 or ref_total <= 0:
        return None

    # PBScan defines the minor allele using ALL THREE populations.
    #
    # PBScan source:
    # if(ref >= alt)
    #     minor = 1;
    # else
    #     minor = 0;
    #
    # genotype 1 = ALT
    minor_is_alt = ref_total >= alt_total

    # PBScan then checks the frequency of THAT globally defined
    # minor allele independently in all three pairwise comparisons.
    pair_mafs = []

    for i, j in ((0, 1), (0, 2), (1, 2)):
        pair_an = an[i] + an[j]

        if pair_an <= 0:
            return None

        if minor_is_alt:
            minor_count = ac[i] + ac[j]
        else:
            minor_count = pair_an - (ac[i] + ac[j])

        pair_maf = minor_count / pair_an
        pair_mafs.append(pair_maf)

    if any(x < maf for x in pair_mafs):
        return None

    # Allele frequencies.
    # Hudson FST is invariant to ALT vs REF orientation.
    p = [
        ac[0] / an[0],
        ac[1] / an[1],
        ac[2] / an[2],
    ]

    # IMPORTANT:
    # PBScan passes chromosome counts (2N) into Hudson correction.
    x12 = hudson_t(p[0], p[1], an[0], an[1])
    x13 = hudson_t(p[0], p[2], an[0], an[2])
    x23 = hudson_t(p[1], p[2], an[1], an[2])

    if x12 is None or x13 is None or x23 is None:
        return None

    fst12, t12 = x12
    fst13, t13 = x13
    fst23, t23 = x23

    pbs1 = (t12 + t13 - t23) / 2.0
    pbs2 = (t12 + t23 - t13) / 2.0
    pbs3 = (t13 + t23 - t12) / 2.0

    if not all(math.isfinite(x) for x in (pbs1, pbs2, pbs3)):
        return None

    pooled_alt_af = alt_total / total_an
    global_maf = min(pooled_alt_af, 1.0 - pooled_alt_af)

    return {
        "PBS1": pbs1,
        "PBS2": pbs2,
        "PBS3": pbs3,

        "FST12": fst12,
        "FST13": fst13,
        "FST23": fst23,

        "AF1": p[0],
        "AF2": p[1],
        "AF3": p[2],

        "global_MAF": global_maf,

        "pairMAF12": pair_mafs[0],
        "pairMAF13": pair_mafs[1],
        "pairMAF23": pair_mafs[2],
    }


def maf_bin(x, edges):
    if not math.isfinite(x):
        return -1

    if x < edges[0] or x > edges[-1] + 1e-12:
        return -1

    if abs(x - edges[-1]) < 1e-12:
        return len(edges) - 2

    i = int(np.searchsorted(edges, x, side="right") - 1)

    if 0 <= i < len(edges) - 1:
        return i

    return -1
