"""Decompose mixed-marker switch runs into isolated and ambiguous flip events."""
from collections import Counter

def decompose(flags, groups):
    """WhatsHap diploid counts, unique centers, and exact marginal class bounds.

For a maximal run of k switches, WhatsHap reports floor(k/2) flips and k%2
nonflip switches. Even k has one pairing. Odd k=2m+1 has m+1 pairings: the
unpaired switch can occupy offsets 0,2,...,2m. Update class counts in O(k).
"""
    if len(flags) != len(groups) or any(f not in (0, 1) for f in flags):
        raise ValueError("Invalid agreement vector")
    switches = [int(a != b) for a, b in zip(flags, flags[1:])]
    runs, sites = [], []
    isolated, unique = Counter(), Counter()
    low, high = Counter(), Counter()
    i = 0
    while i < len(switches):
        if not switches[i]:
            i += 1
            continue
        start = i
        while i < len(switches) and switches[i]:
            i += 1
        k = i - start
        m = k // 2
        run_id = len(runs) + 1
        status = ("NONFLIP_SWITCH" if k == 1 else "ISOLATED_FLIP" if k == 2 else
                  "UNIQUE_MULTIPLE_FLIPS" if k % 2 == 0 else "AMBIGUOUS_FLIP_LOCATION")
        options = m + 1 if k % 2 else 1
        runs.append(dict(run_id=run_id, start=start, k=k, flips=m, nonflip=k % 2,
                         status=status, options=options))
        if not m:
            continue
        if k % 2 == 0:
            for center in range(start + 1, start + k, 2):
                for category in groups[center]:
                    unique[category] += 1
                    isolated[category] += int(k == 2)
                    low[category] += 1
                    high[category] += 1
                sites.append((center, status, run_id, k, options))
        else:
            categories = set().union(*(groups[x] for x in range(start + 1, start + k)))
            current = Counter(c for x in range(start + 2, start + k, 2) for c in groups[x])
            mins = {c: current[c] for c in categories}
            maxs = dict(mins)
            for j in range(m):
                current.subtract(groups[start + 2*j + 2])
                current.update(groups[start + 2*j + 1])
                for c in categories:
                    mins[c] = min(mins[c], current[c])
                    maxs[c] = max(maxs[c], current[c])
            for c in categories:
                low[c] += mins[c]
                high[c] += maxs[c]
            for center in range(start + 1, start + k):
                sites.append((center, "AMBIGUOUS_FLIP_CANDIDATE", run_id, k, options))
    summary = dict(S_switches=sum(switches), nonflip_switches=sum(r["nonflip"] for r in runs),
                   F_flips=sum(r["flips"] for r in runs), n_ambiguous_runs=sum(r["k"] >= 3 and r["k"] % 2 for r in runs),
                   F_ambiguous=sum(r["flips"] for r in runs if r["k"] % 2))
    return isolated, unique, low, high, runs, sites, summary
