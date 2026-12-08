"""0/1 Knapsack Blitz solver.

Strategy per case (exact in every regime):
  * drop unusable items (v<=0 or w>W); if everything fits, sum values.
  * small n: meet-in-the-middle (tuple subsets n<=20, Pareto frontier
    halves with a two-pointer merge for n<=30 when B&B gives up).
  * otherwise branch-and-bound over density-sorted items with a
    fractional-knapsack (LP) upper bound from prefix sums; the node
    budget scales with the estimated cost of the DP fallback, so
    easy cases finish in B&B and hard ones fall through quickly.
  * fallbacks: SWAR packed-field DP over capacities (with a
    per-weight top-k reduction), grouped divide-and-conquer
    transitions when weights repeat heavily, and the mirrored pair
    (grouped D&C / packed DP) over values when total value is the
    smaller dimension.
Reads the single batch file in /input and writes /output/<id>.out.
"""
import os
import sys
from bisect import bisect_right
from itertools import accumulate
from operator import itemgetter

_w = itemgetter(0)
_v = itemgetter(1)


def _branch_bound(items, W, node_cap):
    ordered = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    n = len(ordered)
    ws = [w for w, _ in ordered]
    vs = [v for _, v in ordered]
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + ws[i]
        pv[i + 1] = pv[i] + vs[i]
    # greedy incumbent
    room = W
    best = 0
    for i in range(n):
        if ws[i] <= room:
            room -= ws[i]
            best += vs[i]
    nodes = 0
    stack = [(0, W, 0)]
    br = bisect_right
    while stack:
        i, room, cur = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        if cur > best:
            best = cur
        if i >= n:
            continue
        target = pw[i] + room
        j = br(pw, target, i, n + 1) - 1
        bound = cur + pv[j] - pv[i]
        if j < n:
            rem = target - pw[j]
            if rem:
                bound += rem * vs[j] / ws[j]
        if bound <= best:
            continue
        stack.append((i + 1, room, cur))
        wi = ws[i]
        if wi <= room:
            stack.append((i + 1, room - wi, cur + vs[i]))
    return best


def _packed_capacity(items, W, total_v):
    bits = total_v.bit_length() + 1
    if bits < 8:
        bits = 8
    fields = W + 1
    ones = ((1 << (bits * fields)) - 1) // ((1 << bits) - 1)
    full_mask = (1 << (bits * fields)) - 1
    high = ones << (bits - 1)
    dp = 0
    for w, v in sorted(items):
        cand = ((dp + v * ones) << (w * bits)) & full_mask
        diff = (dp | high) - cand
        ge = diff & high
        ge_full = ge | (ge - (ge >> (bits - 1)))
        dp = cand ^ ((dp ^ cand) & ge_full)
    return (dp >> (W * bits)) & ((1 << bits) - 1)


def _group(items, by_weight):
    groups = {}
    if by_weight:
        for w, v in items:
            groups.setdefault(w, []).append(v)
    else:
        for w, v in items:
            groups.setdefault(v, []).append(w)
    return groups


def _reduce_by_weight(items, W):
    groups = _group(items, True)
    reduced = []
    for w, vals in groups.items():
        k = W // w
        if len(vals) > k:
            vals.sort(reverse=True)
            vals = vals[:k]
        reduced += [(w, v) for v in vals]
    return reduced, groups


def _dc_step(dp, ndp, step, prefix, count, size, want_max, cap):
    for r in range(step):
        top = (size - r) // step
        if top < 0:
            continue
        dpr = dp[r::step]
        ndpr = ndp[r::step]
        stack = [(0, top, 0, top)]
        while stack:
            jlo, jhi, ilo, ihi = stack.pop()
            if jlo > jhi:
                continue
            jmid = (jlo + jhi) // 2
            istart = jmid - count
            if istart < ilo:
                istart = ilo
            if istart < 0:
                istart = 0
            iend = jmid if jmid < ihi else ihi
            best = None
            besti = istart
            if want_max:
                for i in range(istart, iend + 1):
                    cand = dpr[i] + prefix[jmid - i]
                    if best is None or cand > best:
                        best = cand
                        besti = i
            else:
                for i in range(istart, iend + 1):
                    cand = dpr[i] + prefix[jmid - i]
                    if best is None or cand < best:
                        best = cand
                        besti = i
                if best > cap:
                    best = cap
            ndpr[jmid] = best
            stack.append((jlo, jmid - 1, ilo, besti))
            stack.append((jmid + 1, jhi, besti, ihi))
        ndp[r::step] = ndpr


def _capacity_grouped(groups, W):
    dp = [0] * (W + 1)
    for w, vals in groups.items():
        vals.sort(reverse=True)
        k = W // w
        if len(vals) > k:
            vals = vals[:k]
        prefix = [0]
        s = 0
        for v in vals:
            s += v
            prefix.append(s)
        ndp = dp[:]
        _dc_step(dp, ndp, w, prefix, len(vals), W, True, 0)
        dp = ndp
    return dp[W]


def _value_grouped(items, W, total_v):
    groups = _group(items, False)
    inf = W + 1
    dp = [inf] * (total_v + 1)
    dp[0] = 0
    for v, weights in groups.items():
        weights.sort()
        prefix = [0]
        s = 0
        for w in weights:
            s += w
            if s > W:
                break
            prefix.append(s)
        ndp = dp[:]
        _dc_step(dp, ndp, v, prefix, len(prefix) - 1, total_v, False, inf)
        dp = ndp
    for x in range(total_v, -1, -1):
        if dp[x] <= W:
            return x
    return 0


def _packed_value(items, W, total_v):
    bits = 64
    fields = total_v + 1
    ones = ((1 << (bits * fields)) - 1) // ((1 << bits) - 1)
    full_mask = (1 << (bits * fields)) - 1
    high = ones << (bits - 1)
    inf = W + 1
    dp = inf * ones - inf
    for w, v in items:
        low = inf * (((1 << (v * bits)) - 1) // ((1 << bits) - 1)) if v else 0
        cand = (((dp + w * ones) << (v * bits)) & full_mask) | low
        diff = (dp | high) - cand
        ge = diff & high
        ge_full = ge | (ge - (ge >> (bits - 1)))
        dp = dp ^ ((dp ^ cand) & ge_full)
    for x in range(total_v, -1, -1):
        if ((dp >> (x * bits)) & ((1 << bits) - 1)) <= W:
            return x
    return 0


def _prune(merged, shift, mask):
    merged.sort()
    vs = [x & mask for x in merged]
    keep = [x for x, c in zip(merged, accumulate(vs, max)) if (x & mask) == c]
    return [x for x, y in zip(keep, keep[1:] + [(-1) << shift])
            if (x >> shift) != (y >> shift)]


def _pareto(items, W, total_v, abort_above):
    shift = max(1, total_v.bit_length())
    mask = (1 << shift) - 1
    frontier = [0]
    for w, v in items:
        d = (w << shift) | v
        shifted = [x + d for x in frontier if (x >> shift) + w <= W]
        frontier = _prune(frontier + shifted, shift, mask)
        if len(frontier) > abort_above:
            return None
    return frontier[-1] & mask


def _half_frontier(half, W, shift, mask):
    frontier = [0]
    for w, v in half:
        d = (w << shift) | v
        shifted = [x + d for x in frontier if (x >> shift) + w <= W]
        frontier = _prune(frontier + shifted, shift, mask)
    return frontier


def _mitm_frontier(items, W, total_v):
    shift = max(1, total_v.bit_length())
    mask = (1 << shift) - 1
    mid = len(items) // 2
    left = _half_frontier(items[:mid], W, shift, mask)
    right = _half_frontier(items[mid:], W, shift, mask)
    rw = [x >> shift for x in right]
    rv = [x & mask for x in right]
    ans = 0
    j = len(rw) - 1
    for x in left:
        room = W - (x >> shift)
        while rw[j] > room:
            j -= 1
        cand = (x & mask) + rv[j]
        if cand > ans:
            ans = cand
    return ans


def _mitm_small(items, W):
    def subsets(half):
        out = [(0, 0)]
        for w, v in half:
            out += [(sw + w, sv + v) for sw, sv in out if sw + w <= W]
        return out
    mid = len(items) // 2
    left = subsets(items[:mid])
    right = subsets(items[mid:])
    right.sort()
    weights = []
    values = []
    best = -1
    for w, v in right:
        if v > best:
            if weights and weights[-1] == w:
                values[-1] = v
            else:
                weights.append(w)
                values.append(v)
            best = v
    ans = 0
    for w, v in left:
        i = bisect_right(weights, W - w) - 1
        cand = v + values[i]
        if cand > ans:
            ans = cand
    return ans


def _node_cap(fallback_est, divisor=6400, minimum=600):
    cap = fallback_est // divisor
    if cap < minimum:
        return minimum
    if cap > 40000:
        return 40000
    return cap


def solve_case(items, W):
    usable = [(w, v) for w, v in items if v > 0 and w <= W]
    if not usable:
        return 0
    total_w = sum(map(_w, usable))
    total_v = sum(map(_v, usable))
    if total_w <= W:
        return total_v
    n = len(usable)
    if n <= 20:
        return _mitm_small(usable, W)
    base = 0
    if any(w == 0 for w, _ in usable):
        base = sum(v for w, v in usable if w == 0)
        usable = [(w, v) for w, v in usable if w > 0]
        n = len(usable)
        total_v -= base
        if n <= 20:
            return base + _mitm_small(usable, W)
    if n <= 30:
        ans = _branch_bound(usable, W, 25000)
        if ans is None:
            ans = _pareto(usable, W, total_v, 1500)
        if ans is None:
            ans = _mitm_frontier(usable, W, total_v)
        return base + ans
    if W <= total_v:
        distinct_w = len({w for w, _ in usable})
        groups = None
        if n > 6 * distinct_w:
            usable, groups = _reduce_by_weight(usable, W)
            n = len(usable)
            total_v = sum(v for _, v in usable)
        bits = total_v.bit_length() + 1
        limbs = (W * bits) // 30 + 1
        est_packed = n * limbs * 9
        est_dc = distinct_w * (W + 1) * 1040 if groups is not None else None
        if est_dc is not None and est_dc < est_packed:
            fallback_est = est_dc
            use_dc = True
        else:
            fallback_est = est_packed
            use_dc = False
        ans = _branch_bound(usable, W, _node_cap(fallback_est))
        if ans is None:
            if use_dc:
                ans = _capacity_grouped(groups, W)
            else:
                if groups is None:
                    usable, groups = _reduce_by_weight(usable, W)
                    total_v = sum(v for _, v in usable)
                ans = _packed_capacity(usable, W, total_v)
        return base + ans
    distinct_v = len({v for _, v in usable})
    if distinct_v <= 64:
        fallback_est = distinct_v * (total_v + 1) * 1040
        use_dc = True
    else:
        fallback_est = n * ((total_v * 64) // 30 + 1) * 9
        use_dc = False
    ans = _branch_bound(usable, W, _node_cap(fallback_est, divisor=3200, minimum=1200))
    if ans is None:
        if use_dc:
            ans = _value_grouped(usable, W, total_v)
        else:
            ans = _packed_value(usable, W, total_v)
    return base + ans


def _solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]
        W = nums[pos + 1]
        pos += 2
        items = []
        for _ in range(n):
            items.append((nums[pos], nums[pos + 1]))
            pos += 2
        out.append(str(solve_case(items, W)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = _solve_bytes(data)
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "w") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(_solve_bytes(data))


if __name__ == "__main__":
    main()
