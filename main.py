"""Exact 0/1 knapsack batch solver (up to 64 instances, N <= 36 each).

Reads the batch from $MAKEFUN_INPUT_DIR (default /input/<id>.in) and writes
one answer per instance to $MAKEFUN_OUTPUT_DIR (default /output/<id>.out).
Python 3.13 standard library only.

Adapted from our knapsack-blitz v4 solver (Lagrangian/reduced-cost fixing
+ SWAR DP + Pareto MITM), retuned for this brief's shape: many small
instances (N <= 36) with weights/values up to 1e12, so capacity DP is
almost never available and the workhorses are

- Lagrangian / reduced-cost fixing with a strengthened lower bound
  (greedy variants + 1-1 swap local search): items provably fixed by
  the LP relaxation leave the problem, only the core near the break
  ratio is solved exactly;
- branch-and-bound over ratio-sorted items with the LP (fractional
  fill) bound, with a node budget and an exact fallback;
- meet-in-the-middle over Pareto-pruned halves, frontier points
  packed as single ints (weight << S) | value;
- GCD filtering: weights/values divided by their gcds before
  dispatch (capacity floors, answer rescales), suffix-GCD rounding
  of the branch-and-bound LP bound, and dominance filtering of
  heavy weakly-dominated items;
- Ingargiola-Korsh style iterative core tightening: re-run
  reduced-cost fixing on the core with its own strengthened lower
  bound until the core is small enough for MITM;
- specialisations where branch-and-bound is known to explode because
  value ~= weight: subset-sum (v = w) via bitset / subset-sum MITM,
  and small-bonus instances (0 <= v - w << w, e.g. profit-ceiling)
  via encoded subset MITM;
- SWAR packed-bigint capacity DP for the small-capacity edge cases.

Every path is exact; dispatch only chooses which exact method runs.
"""

import os
from bisect import bisect_right
from fractions import Fraction
from itertools import accumulate, repeat
from operator import add
from math import gcd

# ---------------------------------------------------------------- SWAR DP
_swar_cache = {}


def _swar_capdp(items, W, tv):
    """Max-value capacity DP packed into one bigint (from v4)."""
    B = tv.bit_length() + 2
    if B > 64:
        B = 64
    nlanes = W + 1
    key = (nlanes, B)
    consts = _swar_cache.get(key)
    if consts is None:
        ONES = ((1 << (nlanes * B)) - 1) // ((1 << B) - 1)
        consts = (ONES << (B - 1), (1 << (nlanes * B)) - 1, ONES)
        _swar_cache[key] = consts
    G, ALL, ONES = consts
    sh = B - 1
    P = 0
    for w, v in items:
        T = ((P + v * ONES) << (w * B)) & ALL
        D = (P | G) - T
        H = D & G
        M = (H - (H >> sh)) | H
        P = T ^ ((P ^ T) & M)
    return (P >> (W * B)) & ((1 << B) - 1)


# ------------------------------------------------------- Pareto MITM halves
def _frontier(items, W, S, mask):
    """Pareto frontier of subset (weight, value) pairs, weight <= W,
    packed as single ints (weight << S) | value (winner's packed-int
    MITM): sorting/comparing ints is much cheaper than tuples."""
    F = [0]
    for w, v in items:
        d = (w << S) | v
        lim = ((W - w) << S) | mask
        sh = [x + d for x in F if x <= lim]
        merged = sorted(F + sh)
        out = []
        best = -1
        for x in merged:
            vv = x & mask
            if vv > best:
                best = vv
                if out and out[-1] >> S == x >> S:
                    out[-1] = x
                else:
                    out.append(x)
        F = out
    return F


def _join(A, B, W, S, mask):
    """Max a.v + b.v with a.w + b.w <= W; A, B packed frontiers."""
    aw = [x >> S for x in A]
    av = [x & mask for x in A]
    ans = 0
    p = -1
    la = len(A)
    for x in reversed(B):
        lim = W - (x >> S)
        while p + 1 < la and aw[p + 1] <= lim:
            p += 1
        if p >= 0:
            t = (x & mask) + av[p]
            if t > ans:
                ans = t
    return ans


def _mitm_pareto(items, W):
    # Alternate heavy items between halves to balance frontier growth.
    s = sorted(items, reverse=True)
    S = max(1, sum(v for _, v in items).bit_length())
    mask = (1 << S) - 1
    A = _frontier(s[::2], W, S, mask)
    B = _frontier(s[1::2], W, S, mask)
    return _join(A, B, W, S, mask)


# ------------------------------------------------------------- subset-sum
def _subset_sum(items, W):
    """Exact subset-sum (every v == w): bitset if W small, else MITM
    with only one half sorted (the other half is scanned with bisect)."""
    if W <= 2_000_000:
        bits = 1
        mask = (1 << (W + 1)) - 1
        for w, _ in items:
            bits = (bits | (bits << w)) & mask
        return bits.bit_length() - 1
    s = sorted((w for w, _ in items), reverse=True)

    def sums(part):
        out = [0]
        for w in part:
            out += list(map(add, out, repeat(w)))
        return out

    A = sorted(x for x in sums(s[::2]) if x <= W)
    ans = 0
    br = bisect_right
    for bw in sums(s[1::2]):
        if bw > W:
            continue
        p = br(A, W - bw) - 1
        if p >= 0:
            t = bw + A[p]
            if t > ans:
                ans = t
                if ans == W:
                    break
    return ans


def _bonus_mitm(items, W):
    """Instances with 0 <= v - w = bonus << w (profit-ceiling-like).

    Subsets are encoded as single ints (weight << S) | bonus_sum and
    enumerated per half; the objective of a subset is weight + bonus.
    Only the A half is sorted (to its record objectives); the B half
    is scanned unsorted with bisect."""
    total_bonus = sum(v - w for w, v in items)
    S = max(1, total_bonus.bit_length())
    mask = (1 << S) - 1
    s = sorted(items, reverse=True)

    def subsets(part):
        out = [0]
        for w, v in part:
            d = (w << S) | (v - w)
            out += list(map(add, out, repeat(d)))
        return out

    A = [x for x in subsets(s[::2]) if x >> S <= W]
    A.sort()
    # Record objectives per weight (objective = weight + bonus);
    # aw/ao strictly increasing.
    aw = []
    ao = []
    best = -1
    for x in A:
        w = x >> S
        o = w + (x & mask)
        if o > best:
            best = o
            if aw and aw[-1] == w:
                ao[-1] = o
            else:
                aw.append(w)
                ao.append(o)
    ans = 0
    br = bisect_right
    for x in subsets(s[1::2]):
        bw = x >> S
        if bw > W:
            continue
        p = br(aw, W - bw) - 1
        if p >= 0:
            t = bw + (x & mask) + ao[p]
            if t > ans:
                ans = t
    return ans


# --------------------------------------------------------- branch and bound
def _branch_bound(items, W, best, node_budget):
    """Ratio-ordered B&B with LP bound. Returns optimum, or None if the
    node budget is exhausted (caller falls back to MITM). `best` is a
    known feasible lower bound."""
    s = sorted(items, key=lambda it: it[1] / it[0], reverse=True)
    for i in range(len(s) - 1):
        if s[i][1] * s[i + 1][0] < s[i + 1][1] * s[i][0]:
            s = sorted(items, key=lambda it: Fraction(it[1], it[0]),
                       reverse=True)
            break
    n = len(s)
    ws = [x[0] for x in s]
    vs = [x[1] for x in s]
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + ws[i]
        pv[i + 1] = pv[i] + vs[i]
    # Suffix GCDs (GCD filtering): every achievable remaining weight
    # is a multiple of gw[i], every remaining value a multiple of
    # gv[i], so the usable capacity and the LP bound can be rounded
    # down to those grids for free.
    gw = [0] * (n + 1)
    gv = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        gw[i] = gcd(gw[i + 1], ws[i])
        gv[i] = gcd(gv[i + 1], vs[i])
    br = bisect_right
    nodes = [0]
    state = [best, False]  # best, aborted

    def rec(i, cap, val):
        if state[1]:
            return
        nodes[0] += 1
        if nodes[0] > node_budget:
            state[1] = True
            return
        if val > state[0]:
            state[0] = val
        if i >= n:
            return
        if pw[n] - pw[i] <= cap:
            t = val + (pv[n] - pv[i])
            if t > state[0]:
                state[0] = t
            return
        g = gw[i]
        cap_eff = cap - cap % g if g > 1 else cap
        k = br(pw, pw[i] + cap_eff, i, n + 1) - 1
        bound = val + (pv[k] - pv[i])
        rem = cap_eff - (pw[k] - pw[i])
        if k < n and rem:
            bound += rem * vs[k] // ws[k]
        g = gv[i]
        if g > 1:
            bound = val + (bound - val) // g * g
        if bound <= state[0]:
            return
        w = ws[i]
        if w <= cap:
            rec(i + 1, cap - w, val + vs[i])
        rec(i + 1, cap, val)

    rec(0, W, 0)
    if state[1]:
        return None
    return state[0]


# ------------------------------------------- lower bound + Lagrangian fixing
def _lower_bound(items, W):
    """Greedy variants + 1-1 swap local search. Feasible value."""
    n = len(items)
    best = 0
    best_chosen = None
    orders = (
        sorted(range(n), key=lambda i: items[i][1] / items[i][0],
               reverse=True),
        sorted(range(n), key=lambda i: items[i][1], reverse=True),
        sorted(range(n), key=lambda i: items[i][0]),
    )
    for order in orders:
        cap = W
        val = 0
        chosen = [False] * n
        for i in order:
            w, v = items[i]
            if w <= cap:
                cap -= w
                val += v
                chosen[i] = True
        if val > best:
            best = val
            best_chosen = chosen
    chosen = best_chosen
    tw = sum(items[i][0] for i in range(n) if chosen[i])
    tv = best
    for _ in range(20):
        improved = False
        for i in range(n):
            if not chosen[i] and tw + items[i][0] <= W:
                chosen[i] = True
                tw += items[i][0]
                tv += items[i][1]
                improved = True
        # Best 1-1 swap this round.
        swap = None
        for i in range(n):
            if not chosen[i]:
                continue
            wi, vi = items[i]
            for j in range(n):
                if chosen[j]:
                    continue
                wj, vj = items[j]
                if vj > vi and tw - wi + wj <= W:
                    gain = vj - vi
                    if swap is None or gain > swap[0]:
                        swap = (gain, i, j)
        if swap is not None:
            _, i, j = swap
            chosen[i] = False
            chosen[j] = True
            tw += items[j][0] - items[i][0]
            tv += items[j][1] - items[i][1]
            improved = True
        if not improved:
            break
    return max(best, tv)


def _lagrangian(items, W, L):
    """Reduced-cost fixing given lower bound L (adapted from v4).

    Returns None if nothing fixes, (L, 0, [], 0) if L is optimal, else
    (L, base, core, core_W): answer = max(L, base + optimum(core)).
    """
    s = sorted(items, key=lambda it: it[1] / it[0], reverse=True)
    for i in range(len(s) - 1):
        if s[i][1] * s[i + 1][0] < s[i + 1][1] * s[i][0]:
            s = sorted(items, key=lambda it: Fraction(it[1], it[0]),
                       reverse=True)
            break
    Wpre = 0
    Vpre = 0
    b = -1
    for i, (w, v) in enumerate(s):
        if Wpre + w > W:
            b = i
            break
        Wpre += w
        Vpre += v
    if b < 0:
        return None
    wb, vb = s[b]
    gap = (Vpre - L) * wb + (W - Wpre) * vb  # (LP bound - L) * wb
    if gap <= 0:
        return (L, 0, [], 0)
    base = 0
    fixed_w = 0
    core = []
    fixed_any = False
    for i, (w, v) in enumerate(s):
        if i == b:
            core.append((w, v))
            continue
        d = v * wb - vb * w
        if d >= gap:
            base += v
            fixed_w += w
            fixed_any = True
        elif -d >= gap:
            fixed_any = True
        else:
            core.append((w, v))
    if not fixed_any:
        return None
    core_W = W - fixed_w
    core = [(w, v) for w, v in core if w <= core_W]
    return (L, base, core, core_W)


def _solve_core(items, W, L):
    """Exact optimum of a (possibly Lagrangian-reduced) instance."""
    if not items:
        return 0
    if sum(w for w, _ in items) <= W:
        return sum(v for _, v in items)
    if len(items) <= 30:
        return _mitm_pareto(items, W)
    # Ingargiola-Korsh style iterative core tightening: raise the
    # lower bound on the core itself, then re-run reduced-cost
    # fixing; each round that fixes anything strictly shrinks the
    # core, and the proof obligation is the same fixing argument.
    L2 = max(L, _lower_bound(items, W))
    r = _lagrangian(items, W, L2)
    if r is not None:
        _, base, core, core_W = r
        if not core:
            return max(L2, base)
        if len(core) < len(items):
            return max(L2, base + _solve_core(core, core_W,
                                               max(0, L2 - base)))
    r = _branch_bound(items, W, L2, 80_000)
    if r is None:
        r = _mitm_pareto(items, W)
    return r


def _solve_scaled(items, W, tw, tv):
    n = len(items)
    # Small capacity: SWAR DP is predictable and fast.  (Measured:
    # restricting this further hurts -- on small-W instances the
    # Pareto frontier explodes and packed DP wins easily.)
    if W <= 20_000 and n * W * (tv.bit_length() + 2) <= 40_000_000:
        return _swar_capdp(items, W, tv)
    if n <= 20:
        return _mitm_pareto(items, W)
    L = _lower_bound(items, W)
    r = _lagrangian(items, W, L)
    if r is None:
        return _solve_core(items, W, L)
    L, base, core, core_W = r
    if not core:
        return max(L, base)
    # Core lower bound: what the incumbent leaves for the core.
    core_L = max(0, L - base)
    return max(L, base + _solve_core(core, core_W, core_L))


def solve_instance(items, W):
    """Exact optimum; items are (weight, value) with positive entries."""
    items = [(w, v) for w, v in items if w <= W and v > 0]
    if not items or W <= 0:
        return 0
    tw = sum(w for w, _ in items)
    tv = sum(v for _, v in items)
    if tw <= W:
        return tv
    # Dominance filtering: a heavy item i (w_i > W/2) that is weakly
    # dominated by some j (w_j <= w_i, v_j >= v_i) can be dropped --
    # i and j cannot both fit, and swapping i for j never hurts, so
    # some optimal solution excludes i.  Only heavy items qualify.
    heavy = [i for i, (w, v) in enumerate(items) if 2 * w > W]
    if heavy:
        drop = set()
        for i in heavy:
            wi, vi = items[i]
            for j, (wj, vj) in enumerate(items):
                if j == i or wj > wi or vj < vi or wi + wj <= W:
                    continue
                if wj == wi and vj == vi and j > i:
                    continue  # identical twins: keep the first
                drop.add(i)
                break
        if drop:
            items = [it for i, it in enumerate(items) if i not in drop]
            if not items:
                return 0
            tw = sum(w for w, _ in items)
            tv = sum(v for _, v in items)
            if tw <= W:
                return tv
    # Specialisations are detected BEFORE GCD scaling: scaling values
    # by their gcd (e.g. profit-ceiling values are multiples of 3)
    # would destroy the small-bonus shape they rely on.
    if all(v == w for w, v in items):
        gw = 0
        for w, _ in items:
            gw = gcd(gw, w)
        if gw > 1:
            return gw * _subset_sum([(w // gw, v // gw)
                                      for w, v in items], W // gw)
        return _subset_sum(items, W)
    bonuses = [v - w for w, v in items]
    # ...but not when SWAR DP applies: on small-W instances packed DP
    # beats subset enumeration by a wide margin (measured on the
    # practice batch, where this ordering mattered ~3x).
    swar_ok = (W <= 20_000
               and len(items) * W * (tv.bit_length() + 2) <= 40_000_000)
    if min(bonuses) >= 0 and max(bonuses) <= 2 and not swar_ok:
        return _bonus_mitm(items, W)
    # GCD scaling (GCD filtering): divide all weights by their gcd
    # (capacity floors) and all values by theirs (answer rescales).
    # Shrinks every integer downstream and can unlock the bitset /
    # SWAR paths, e.g. even-weight subset-sum with odd capacity.
    gw = 0
    for w, _ in items:
        gw = gcd(gw, w)
    if gw > 1:
        items = [(w // gw, v) for w, v in items]
        W //= gw
        tw //= gw
    gv = 0
    for _, v in items:
        gv = gcd(gv, v)
    if gv > 1:
        items = [(w, v // gv) for w, v in items]
        tv //= gv
    return gv * _solve_scaled(items, W, tw, tv)


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for f in os.listdir(inp):
        if f.endswith(".in"):
            name = f
            break
    if name is None:
        os._exit(0)
    with open(os.path.join(inp, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    if not nums:
        os._exit(0)
    T = nums[0]
    p = 1
    ans = []
    ap = ans.append
    for _ in range(T):
        n = nums[p]
        W = nums[p + 1]
        p += 2
        items = list(zip(nums[p:p + 2 * n:2], nums[p + 1:p + 2 * n:2]))
        p += 2 * n
        ap(str(solve_instance(items, W)))
    out = "\n".join(ans) + "\n"
    with open(os.path.join(outd, name[:-3] + ".out"), "wb") as fh:
        fh.write(out.encode())
    os._exit(0)


main()
