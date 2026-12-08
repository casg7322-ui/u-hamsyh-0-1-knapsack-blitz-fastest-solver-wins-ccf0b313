# SPDX-License-Identifier: MIT
"""Exact 0/1 knapsack solver.

Reads the single /input/<id>.in file, writes /output/<id>.out.
Per case it picks the cheapest exact method:

* all usable items fit            -> their total value
* packed big-int capacity DP      -> SWAR field-wise max over capacities
* packed big-int value DP         -> SWAR field-wise max over "room left"
* meet in the middle              -> Pareto-pruned halves + bisect
* Pareto frontier                 -> safety net for odd shapes

Packed DP layout: one Python int holds W+1 (or V+1) fields of B bits.
Each field stores a value < 2**(B-1); the top bit of every field is a
guard bit that stays 0 in stored data.  Field-wise max(a, b):

    d  = (a | H) - b          # guard bit of d is 1 iff a >= b, per field
    ge = d & H
    m  = ge - (ge >> (B-1))   # expands the guard bit to the field mask
    max = b ^ ((a ^ b) & m)

No borrow crosses a field boundary because (a | H) >= H > b per field.
Field additions never carry into the guard bit: B is chosen so every
stored field value (a partial total) is < 2**(B-1).
"""

import os
from bisect import bisect_right


def cap_dp(items, W, total_val):
    """Packed capacity DP. items: list of (weight, value), weight <= W."""
    B = total_val.bit_length() + 1
    if B < 2:
        B = 2
    shift = B - 1
    fields = W + 1
    total_bits = fields * B
    field_mask = (1 << total_bits) - 1
    ones = field_mask // ((1 << B) - 1)
    H = ones << shift
    dp = 0
    shifts = [wt * B for wt, _ in items]
    vons = [val * ones for _, val in items]
    for sh, von in zip(shifts, vons):
        # add val in the source fields first, then shift by wt fields:
        # candidate[w] = dp[w - wt] + val, and 0 for w < wt.
        cand = ((dp + von) << sh) & field_mask
        d = (dp | H) - cand
        ge = d & H
        m = ge - (ge >> shift)
        dp = cand ^ ((dp ^ cand) & m)
    return (dp >> (W * B)) & ((1 << shift) - 1)


def val_dp(items, W, total_val):
    """Packed value DP storing s = K - min_weight, K = W + 1 (s=0: none).

    Candidate for value v+val from s[v]: s - wt when s > wt (i.e. the
    weight still fits), else 0.  Computed field-wise as
    d = s + (H - wt) per field; d's guard bit is 1 iff s >= wt, and the
    low bits then hold s - wt.  Masking by the expanded guard zeroes
    the fields where the item does not fit.
    """
    K = W + 1
    B = K.bit_length() + 1
    if B < 2:
        B = 2
    shift = B - 1
    fields = total_val + 1
    total_bits = fields * B
    field_mask = (1 << total_bits) - 1
    ones = field_mask // ((1 << B) - 1)
    H = ones << shift
    dp = K  # field 0: weight 0 -> s = K; all other fields 0
    adds = [H - wt * ones for wt, _ in items]
    shifts = [val * B for _, val in items]
    for add, sh in zip(adds, shifts):
        d = dp + add
        ge = d & H
        m = ge - (ge >> shift)
        cand = ((d & m) << sh) & field_mask
        d2 = (dp | H) - cand
        ge2 = d2 & H
        m2 = ge2 - (ge2 >> shift)
        dp = cand ^ ((dp ^ cand) & m2)
    # Guard bits are 0 in dp, so the highest set bit lies in the value
    # bits of the largest reachable value's field.
    return (dp.bit_length() - 1) // B


def _pareto_half(items, W):
    """Pareto frontier of subset sums of one MITM half, pruned per item."""
    ws = [0]
    vs = [0]
    for wt, val in items:
        nws = []
        nvs = []
        i = 0
        j = 0
        nf = len(ws)
        best = -1
        while i < nf or j < nf:
            if j >= nf or (i < nf and ws[i] <= ws[j] + wt):
                w = ws[i]
                v = vs[i]
                i += 1
            else:
                w = ws[j] + wt
                if w > W:
                    break
                v = vs[j] + val
                j += 1
            if v > best:
                if nws and nws[-1] == w:
                    nvs[-1] = v
                else:
                    nws.append(w)
                    nvs.append(v)
                best = v
        ws = nws
        vs = nvs
    return ws, vs


def mitm(items, W):
    half = len(items) // 2
    rws, rvs = _pareto_half(items[half:], W)
    lws, lvs = _pareto_half(items[:half], W)
    ans = 0
    br = bisect_right
    for w, v in zip(lws, lvs):
        tot = v + rvs[br(rws, W - w) - 1]
        if tot > ans:
            ans = tot
    return ans


def frontier(items, W):
    ws = [0]
    vs = [0]
    for wt, val in items:
        nws = []
        nvs = []
        i = 0
        j = 0
        nf = len(ws)
        best = -1
        # merge ws (skip item) with ws+wt (take item), pruning dominated
        while i < nf or j < nf:
            if j >= nf or (i < nf and ws[i] <= ws[j] + wt):
                w = ws[i]
                v = vs[i]
                i += 1
            else:
                w = ws[j] + wt
                if w > W:
                    break
                v = vs[j] + val
                j += 1
            if v > best:
                nws.append(w)
                nvs.append(v)
                best = v
        ws = nws
        vs = nvs
    return vs[-1]


def _split_identical(items):
    """Binary-split groups of identical (weight, value) items."""
    counts = {}
    for p in items:
        counts[p] = counts.get(p, 0) + 1
    if len(counts) == len(items):
        return items
    out = []
    for (wt, val), c in counts.items():
        k = 1
        while c:
            take = k if k < c else c
            out.append((wt * take, val * take))
            c -= take
            k <<= 1
    return out


def reduce_cap(items, W):
    """For each weight keep only the top floor(W/w) values (more of that
    weight can never fit), then binary-split identical items."""
    groups = {}
    for wt, val in items:
        groups.setdefault(wt, []).append(val)
    out = []
    for wt, vals in groups.items():
        keep = W // wt
        if len(vals) > keep:
            vals.sort(reverse=True)
            vals = vals[:keep]
        out += [(wt, v) for v in vals]
    return _split_identical(out)


def reduce_val(items, W):
    """For each value keep the lightest items whose total weight fits
    (a feasible set uses at most that many of the value), then split."""
    groups = {}
    for wt, val in items:
        groups.setdefault(val, []).append(wt)
    out = []
    for val, wts in groups.items():
        wts.sort()
        s = 0
        for wt in wts:
            s += wt
            if s > W:
                break
            out.append((wt, val))
    return _split_identical(out)


def solve_case(items, W):
    # items: usable only (weight <= W, value > 0)
    total_w = 0
    total_v = 0
    for wt, val in items:
        total_w += wt
        total_v += val
    if total_v == 0:
        return 0
    if total_w <= W:
        return total_v
    n = len(items)
    Wc = W if W < total_w else total_w
    cap_bits = (Wc + 1) * (total_v.bit_length() + 1)
    val_bits = (total_v + 1) * ((W + 1).bit_length() + 1)
    if n <= 34 and cap_bits > 400000 and val_bits > 400000:
        return mitm(items, W)
    if cap_bits <= val_bits:
        if cap_bits > 30000000:
            return frontier(items, W)
        if n > 400:
            items = reduce_cap(items, Wc)
            total_v = sum(v for _, v in items)
        items.sort()
        return cap_dp(items, Wc, total_v)
    if val_bits > 30000000:
        return frontier(items, W)
    if n > 400:
        items = reduce_val(items, W)
        total_v = sum(v for _, v in items)
    items.sort(key=lambda p: p[1])
    return val_dp(items, W, total_v)


def main():
    in_dir = os.environ.get("KNAP_INPUT_DIR", "/input")
    out_dir = os.environ.get("KNAP_OUTPUT_DIR", "/output")
    name = None
    for fn in os.listdir(in_dir):
        if fn.endswith(".in"):
            name = fn
            break
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    out = []
    if nums:
        T = nums[0]
        pos = 1
        for _ in range(T):
            N = nums[pos]
            W = nums[pos + 1]
            pos += 2
            items = []
            append = items.append
            for _ in range(N):
                wt = nums[pos]
                val = nums[pos + 1]
                pos += 2
                if wt <= W and val:
                    append((wt, val))
            out.append(str(solve_case(items, W)))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(out))
        if out:
            f.write("\n")


if __name__ == "__main__":
    main()
