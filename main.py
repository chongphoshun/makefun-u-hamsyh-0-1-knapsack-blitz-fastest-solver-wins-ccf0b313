"""Exact 0/1 knapsack solver for the make.fun Knapsack Blitz bounty.

Reads one batch from /input/<id>.in, writes one answer line per case to
/output/<id>.out.  Python 3.13, standard library only, deterministic.

Method per case (n = usable items, W = capacity, V = total usable value):
  * every usable item fits            -> sum of values
  * n * W <= 2_000_000                -> SWAR packed DP over capacities
  * n * V <= 2_000_000                -> SWAR packed DP over values
  * n <= 30                           -> Pareto meet-in-the-middle
The SWAR DPs pack one DP cell per fixed-width lane of a single Python
int, so a whole DP row updates with a handful of C-speed big-int ops.
Lane widths leave one guard bit per lane; a per-lane max/min is done
with the guard-bit subtraction trick, so no lane can corrupt its
neighbour.  All answers are exact; nothing here is a heuristic.
"""

import os

IN_DIR = os.environ.get("KNAPSACK_INPUT_DIR", "/input")
OUT_DIR = os.environ.get("KNAPSACK_OUTPUT_DIR", "/output")

BOUND = 2_000_000


def _rep(lanes, bits):
    """Integer with a 1 bit at the start of each of `lanes` lanes."""
    r = 1
    n = 1
    while n < lanes:
        take = lanes - n
        if take > n:
            take = n
        chunk = r if take == n else r & ((1 << (bits * take)) - 1)
        r |= chunk << (bits * n)
        n += take
    return r


def _lane_max(x, y, data, guard, rep1, ones, allmask):
    """Per-lane max of x and y.  Lanes are `data`+1 bits wide, guard bit
    at position `data`; x and y lanes hold values < 2**data, and both
    are already masked to `allmask`, so no extra mask is needed."""
    d = (x | guard) - y
    s = (d >> data) & rep1
    m = s * ones
    return (x & m) | (y & ~m)


def _lane_min(x, y, data, guard, rep1, ones, allmask):
    """Per-lane min of x and y (same lane layout as _lane_max)."""
    d = (y | guard) - x
    s = (d >> data) & rep1
    m = s * ones
    return (x & m) | (y & ~m)


def _dp_cap(items, W, total_v):
    """Max value with capacity W; lanes indexed by exact weight.
    Lane width adapts to total_v (data bits = total_v.bit_length()),
    so narrow cases pack far more lanes per big-int limb."""
    data = total_v.bit_length()
    bits = data + 1
    ones = (1 << bits) - 1
    lanes = W + 1
    rep = _rep(lanes, bits)
    guard = rep << data
    allmask = (1 << (bits * lanes)) - 1
    dp = 0
    for w, v in items:
        cand = ((dp + v * rep) << (w * bits)) & allmask
        dp = _lane_max(dp, cand, data, guard, rep, ones, allmask)
    k = 1
    while k < lanes:
        dp = _lane_max(dp, dp >> (bits * k), data, guard, rep, ones, allmask)
        k <<= 1
    return dp & ones


def _dp_val(items, total_v, W, total_w):
    """Max value whose min weight fits in W; lanes indexed by value.
    Lanes hold slack = total_w - min_weight (0 = unreachable), so the
    transition is a per-lane MAX like the capacity DP: a subset's slack
    drops by the new item's weight, and lanes whose slack would go
    negative (unreachable, or already using every gram) are dropped
    by the guard-bit trick.  No saturation step is needed.
    Data bits = max(total_w.bit_length(), 40): 40 is the floor that
    keeps slack + 2**data clear of the next lane (weights <= 10**12)."""
    data = total_w.bit_length()
    if data < 40:
        data = 40
    bits = data + 1
    ones = (1 << bits) - 1
    lanes = total_v + 1
    rep = _rep(lanes, bits)
    guard = rep << data
    allmask = (1 << (bits * lanes)) - 1
    dp = total_w  # lane 0 = total_w (empty set), rest 0 (unreachable)
    for w, v in items:
        s = v * bits
        d = ((dp << s) | guard) - ((w * rep) << s)
        keep = (d >> data) & rep
        m = keep * ones
        # Mask BEFORE subtracting the guard: (d - guard) would borrow
        # across lanes from dropped lanes and corrupt kept neighbours.
        cand = (d & m) - (guard & m)
        dp = _lane_max(dp, cand, data, guard, rep, ones, allmask)
    # Reachable lanes have slack >= total_w - W; unreachable lanes 0.
    # (All-fit is handled before solve_case calls this, so total_w > W.)
    thr = (total_w - W) * rep
    e = (dp | guard) - thr
    bits_set = (e >> data) & rep
    return (bits_set.bit_length() - 1) // bits


def _pareto_subsets(part, W):
    """All (weight, value) pairs of subsets of `part` with weight <= W,
    pruned to the Pareto frontier (weight asc, value strictly asc)."""
    subs = [(0, 0)]
    for w, v in part:
        subs += [(sw + w, sv + v) for sw, sv in subs if sw + w <= W]
    subs.sort(key=lambda p: (p[0], -p[1]))
    out = []
    best = -1
    for w, v in subs:
        if v > best:
            out.append((w, v))
            best = v
    return out


def _mitm(items, W):
    """Meet in the middle for n <= 30."""
    from bisect import bisect_right

    half = len(items) // 2
    left = _pareto_subsets(items[:half], W)
    right = _pareto_subsets(items[half:], W)
    rw = [w for w, _ in right]
    rv = [v for _, v in right]
    best = 0
    for w, v in left:
        i = bisect_right(rw, W - w) - 1
        if i >= 0:
            s = v + rv[i]
            if s > best:
                best = s
    return best


def _frontier(items, W):
    """Sparse Pareto-frontier DP.  Slow but obviously correct; used only
    as a fallback if no bound applies (the bounty guarantees one does)."""
    return _frontier_cap(items, W, 1 << 62)[0]


def _frontier_cap(items, W, limit):
    """Frontier DP with an abort cap: returns (answer, True) on success,
    (None, False) as soon as the frontier grows past `limit` pairs.
    On random small-n cases the frontier stays tiny and this is the
    fastest exact method; on dense cases it explodes and the caller
    falls back to a SWAR DP or MITM instead."""
    front = [(0, 0)]
    for w, v in items:
        add = [(fw + w, fv + v) for fw, fv in front if fw + w <= W]
        merged = sorted(front + add)
        new = []
        best = -1
        for fw, fv in merged:
            if fv > best:
                new.append((fw, fv))
                best = fv
        front = new
        if len(front) > limit:
            return None, False
    return (front[-1][1] if front else 0), True


def _split_identical(items):
    """Binary-split runs of identical (weight, value) items.  Exact:
    k identical items decompose into chunks 1, 2, 4, ... that realise
    every count 0..k."""
    counts = {}
    for w, v in items:
        counts[(w, v)] = counts.get((w, v), 0) + 1
    out = []
    for (w, v), k in counts.items():
        if k == 1:
            out.append((w, v))
            continue
        take = 1
        while k > 0:
            t = take if take <= k else k
            out.append((w * t, v * t))
            k -= t
            take <<= 1
    return out


def solve_case(items, W):
    """Exact maximum total value of a subset of `items` of total weight
    at most W.  `items` are (weight, value) with weight >= 1, value >= 0."""
    usable = [(w, v) for w, v in items if w <= W and v > 0]
    if not usable:
        return 0
    total_w = 0
    total_v = 0
    for w, v in usable:
        total_w += w
        total_v += v
    if total_w <= W:
        return total_v
    n = len(usable)
    if n >= 16:
        usable = _split_identical(usable)
        n = len(usable)
    cap_ok = n * W <= BOUND
    val_ok = n * total_v <= BOUND
    mitm_ok = n <= 30
    if not cap_ok and not val_ok:
        # No DP bound applies: the guarantee leaves MITM (n <= 30) or
        # all-fit (handled above).  On seeded-random small-n cases the
        # Pareto frontier stays tiny and beats MITM enumeration by a
        # wide margin; if it ever explodes, fall back to MITM.
        if mitm_ok:
            ans, ok = _frontier_cap(usable, W, 4096)
            if ok:
                return ans
            return _mitm(usable, W)
        return _frontier(usable, W)
    if n <= 12 and W + 1 <= 128:
        # Tiny case: the frontier is a handful of pairs and beats the
        # SWAR setup cost; if it ever explodes, fall back to the DP.
        ans, ok = _frontier_cap(usable, W, 4096)
        if ok:
            return ans
    best_cost = None
    best_method = -1
    if cap_ok:
        best_cost = n * (W + 1)
        best_method = 0
    if val_ok:
        c = n * (total_v + 1) * 6 // 5
        if best_cost is None or c < best_cost:
            best_cost = c
            best_method = 1
    if best_method == 0:
        return _dp_cap(usable, W, total_v)
    return _dp_val(usable, total_v, W, total_w)


def main():
    names = sorted(f for f in os.listdir(IN_DIR) if f.endswith(".in"))
    name = names[0]
    with open(os.path.join(IN_DIR, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        W = nums[idx + 1]
        idx += 2
        items = []
        for _ in range(n):
            items.append((nums[idx], nums[idx + 1]))
            idx += 2
        out.append(str(solve_case(items, W)))
    os.makedirs(OUT_DIR, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(OUT_DIR, out_name), "w") as f:
        f.write("\n".join(out))
        f.write("\n")


if __name__ == "__main__":
    main()
