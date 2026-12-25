"""Exact minimum set cover solver.

Grader interface (program/v1): read the single ``*.in`` file found in the
input directory (default ``/input``) and write the answers to
``<output_dir>/<stem>.out`` (default output dir ``/output``).  The input
and output directories can be overridden with the ESC_INPUT_DIR /
ESC_OUTPUT_DIR environment variables for local testing.  When no input
file exists at all, fall back to reading stdin and writing stdout.

Input format: first integer T, then T instances.  Each instance starts
with ``U M`` followed by M subsets, each given as ``k`` followed by k
element indices in [0, U-1].  For every instance print the size of a
minimum set cover of {0..U-1}, or -1 when some element is in no subset.

Method: bitmask representation (U <= 40 fits easily in a Python int),
removal of empty / duplicate / dominated subsets, greedy upper bounds
(deterministic, rarity-weighted and a few seeded randomised runs), then
an exact depth-first branch-and-bound that branches on the uncovered
element contained in the fewest subsets.  Lower bounds used for
pruning: ceil(uncovered / largest subset size), a top-gains prefix
bound, and dual-fitting element weights (weights whose sum inside any
single subset is at most 1, so the weight of the uncovered elements
bounds the subsets still needed), plus a transposition memo on the
uncovered mask.  Standard library only.
"""

import os
import sys
from itertools import repeat
from operator import and_ as _bit_and


def _greedy(masks, full, weights=None, rng=None):
    """One greedy cover run; returns its size (assumes a cover exists)."""
    uncovered = full
    count = 0
    while uncovered:
        if rng is None and weights is None:
            gains = list(map(int.bit_count,
                             map(_bit_and, masks, repeat(uncovered))))
            uncovered &= ~masks[gains.index(max(gains))]
        elif rng is None:
            best_key = None
            best_mask = 0
            for mask in masks:
                new = mask & uncovered
                if not new:
                    continue
                score = 0.0
                bits = new
                while bits:
                    lsb = bits & -bits
                    score += weights[lsb.bit_length() - 1]
                    bits ^= lsb
                key = (score, new.bit_count())
                if best_key is None or key > best_key:
                    best_key = key
                    best_mask = mask
            uncovered &= ~best_mask
        else:
            gains = list(map(int.bit_count,
                             map(_bit_and, masks, repeat(uncovered))))
            best_gain = max(gains)
            floor = best_gain - 1 if best_gain > 2 else best_gain
            total = 0
            for gain in gains:
                if gain >= floor and gain:
                    total += gain * gain
            rng[0] = (rng[0] * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
            pick = (rng[0] >> 33) % total
            best_mask = 0
            for mask, gain in zip(masks, gains):
                if gain >= floor and gain:
                    pick -= gain * gain
                    if pick < 0:
                        best_mask = mask
                        break
            uncovered &= ~best_mask
        count += 1
    return count


def solve_one(universe, raw_masks):
    """Minimum number of subsets covering {0..universe-1}, or -1."""
    if universe <= 0:
        return 0
    full = (1 << universe) - 1

    # Drop empty subsets and duplicates, check coverability.
    masks = []
    seen = set()
    union = 0
    for mask in raw_masks:
        mask &= full
        if mask and mask not in seen:
            seen.add(mask)
            masks.append(mask)
            union |= mask
    if union != full:
        return -1
    if full in seen:
        return 1

    # Keep only maximal subsets: a subset contained in another one can
    # never be part of a strictly better cover than its container.
    masks.sort(key=int.bit_count, reverse=True)
    maximal = []
    for mask in masks:
        for kept in maximal:
            if mask & ~kept == 0:
                break
        else:
            maximal.append(mask)
    masks = maximal
    m = len(masks)

    # Per-element data: which subsets contain it.
    cover_lists = [[] for _ in range(universe)]
    for i, mask in enumerate(masks):
        bits = mask
        while bits:
            lsb = bits & -bits
            cover_lists[lsb.bit_length() - 1].append(i)
            bits ^= lsb
    cover_counts = [len(cover_lists[e]) for e in range(universe)]
    weights = [1.0 / cover_counts[e] for e in range(universe)]
    mask_sizes = [mask.bit_count() for mask in masks]
    # Elements rarest-first: dual-fitting order and branching order.
    branch_order = sorted(range(universe), key=cover_counts.__getitem__)

    max_size = mask_sizes[0]
    lower = -(-universe // max_size)

    best = _greedy(masks, full)

    # Dual fitting: assign each element a weight so the weights inside
    # any single subset sum to at most 1.  Greedily raise each element's
    # weight (rarest elements first, then seeded variations of that
    # order) until some subset containing it is tight.  The total
    # weight is a lower bound on the cover size, and the weight of the
    # still-uncovered elements bounds every search node the same way.
    dual_weights = [0.0] * universe
    dual_total = 0.0
    if best > lower:
        def dual_trial(order):
            nonlocal dual_total, dual_weights
            slack = [1.0] * m
            trial = [0.0] * universe
            total = 0.0
            for element in order:
                sets_here = cover_lists[element]
                delta = 1.0
                for i in sets_here:
                    if slack[i] < delta:
                        delta = slack[i]
                if delta > 1e-12:
                    trial[element] = delta
                    total += delta
                    for i in sets_here:
                        slack[i] -= delta
            if total > dual_total:
                dual_total = total
                dual_weights = trial
            # True once ceil(total) reaches the incumbent: optimal.
            return dual_total - 1e-7 > best - 1

        if not dual_trial(branch_order):
            biggest = [max(mask_sizes[i] for i in cover_lists[e])
                       for e in range(universe)]
            small_first = sorted(range(universe), key=biggest.__getitem__)
            if not dual_trial(small_first):
                state = (full * 1103515245 + m * 12345 + universe) & 0xFFFFFFFFFFFFFFFF
                for _ in range(16):
                    keys = []
                    for element in range(universe):
                        state = (state * 6364136223846793005
                                 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
                        keys.append(cover_counts[element] * 16
                                    + ((state >> 33) & 15))
                    if dual_trial(sorted(range(universe), key=keys.__getitem__)):
                        break
        dual_bound = int(dual_total - 1e-7)
        if dual_total - 1e-7 > dual_bound:
            dual_bound += 1
        if dual_bound > lower:
            lower = dual_bound

    if best > lower:
        weighted = _greedy(masks, full, weights=weights)
        if weighted < best:
            best = weighted
    if best > lower and universe >= 8:
        # A few seeded randomised greedy runs; closing the gap here
        # avoids the exact search entirely.
        seed = (full * 2654435761 + m * 40503 + max_size) & 0xFFFFFFFFFFFFFFFF
        attempts = 6 if best - lower >= 2 else 4
        for _ in range(attempts):
            seed = (seed * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
            got = _greedy(masks, full, rng=[seed])
            if got < best:
                best = got
                if best <= lower:
                    break
    if best <= lower:
        return best

    memo = {}

    def dfs(uncovered, depth, weight_sum):
        nonlocal best
        if not uncovered:
            if depth < best:
                best = depth
            return
        need = best - depth  # prune when lower bound >= need
        if need <= 1:
            return
        # Dual bound: each further subset covers at most weight 1.
        weight_bound = int(weight_sum - 1e-7)
        if weight_sum - 1e-7 > weight_bound:
            weight_bound += 1
        if weight_bound >= need:
            return
        seen_depth = memo.get(uncovered)
        if seen_depth is not None and seen_depth <= depth:
            return

        remaining = uncovered.bit_count()
        bound = weight_bound
        size_bound = -(-remaining // max_size)
        if size_bound > bound:
            bound = size_bound
        if bound >= need:
            return
        if bound >= need - 2:
            # Borderline node: even the largest gains must sum to the
            # uncovered count.  If the top need-1 gains fall short, no
            # cover here can beat the incumbent.
            gains = list(map(int.bit_count,
                             map(_bit_and, masks, repeat(uncovered))))
            total = 0
            for top, gain in enumerate(sorted(gains, reverse=True), 1):
                total += gain
                if total >= remaining:
                    if top > bound:
                        bound = top
                    break
                if top == need - 1:
                    return

        memo[uncovered] = depth

        # Branch on the uncovered element contained in the fewest
        # subsets.  Every subset containing it is still unused --
        # choosing one earlier would have covered the element -- so
        # the static cover counts are exact at every node.
        branch_element = -1
        for element in branch_order:
            if uncovered >> element & 1:
                branch_element = element
                break

        candidates = []
        for i in cover_lists[branch_element]:
            mask = masks[i]
            new_part = mask & uncovered
            covered_weight = 0.0
            bits = new_part
            while bits:
                lsb = bits & -bits
                covered_weight += dual_weights[lsb.bit_length() - 1]
                bits ^= lsb
            candidates.append((-new_part.bit_count(), -covered_weight,
                               new_part, mask))
        candidates.sort()
        # Drop candidates whose newly covered part is contained in
        # another candidate's (choosing the container is never worse),
        # and exact duplicates of the newly covered part.
        kept = []
        for cand in candidates:
            new_part = cand[2]
            for other in kept:
                if new_part & ~other[2] == 0:
                    break
            else:
                kept.append(cand)

        for _neg_gain, neg_weight, _new_part, mask in kept:
            dfs(uncovered & ~mask, depth + 1, weight_sum + neg_weight)
            if best - depth <= bound:
                return  # cannot improve on this node any further

    dfs(full, 0, dual_total)
    return best


def solve_bytes(data):
    """Parse the whole input file content and return the output text."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    answers = []
    for _ in range(t):
        if pos + 1 >= len(nums):
            break
        universe = nums[pos]
        subsets = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(subsets):
            if pos >= len(nums):
                masks.append(0)
                continue
            k = nums[pos]
            pos += 1
            mask = 0
            for j in range(k):
                if pos + j < len(nums):
                    element = nums[pos + j]
                    if 0 <= element < universe:
                        mask |= 1 << element
            pos += k
            masks.append(mask)
        answers.append(str(solve_one(universe, masks)))
    return "".join(answer + "\n" for answer in answers)


def main():
    input_dir = os.environ.get("ESC_INPUT_DIR") or "/input"
    output_dir = os.environ.get("ESC_OUTPUT_DIR") or "/output"
    names = []
    try:
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(input_dir, name), "rb") as handle:
            data = handle.read()
        result = solve_bytes(data)
        try:
            os.makedirs(output_dir, exist_ok=True)
        except OSError:
            pass
        out_name = name[:-3] + ".out"
        with open(os.path.join(output_dir, out_name), "w", newline="\n") as handle:
            handle.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_bytes(data))


if __name__ == "__main__":
    main()
