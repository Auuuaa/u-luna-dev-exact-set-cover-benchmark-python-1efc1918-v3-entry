# Exact Set Cover Benchmark (Python)

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/Auuuaa/u-luna-dev-exact-set-cover-benchmark-python-1efc1918-v3-entry/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/Auuuaa/u-luna-dev-exact-set-cover-benchmark-python-1efc1918-v3-entry/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover solver for the make.fun benchmark
`u-luna-dev-exact-set-cover-benchmark-python-1efc1918`. Pure Python 3
standard library only.

## Interface

The grader runs `python3 -P -s main.py`. The program reads the single
`*.in` file in `/input` and writes the answers to `/output/<id>.out`
with the same stem. Input: `T` instances, each `U M` followed by `M`
subsets given as `k` plus `k` element indices. Output: one line per
instance with the size of a minimum set cover of `{0..U-1}`, or `-1`
when some element belongs to no subset. If no input file exists, the
program falls back to stdin/stdout (handy for the sample). The input
and output directories can be overridden with the `ESC_INPUT_DIR` /
`ESC_OUTPUT_DIR` environment variables for local testing.

## Solver

Subsets are Python-int bitmasks (U <= 40). Empty, duplicate and
dominated subsets are removed up front. Greedy runs (plain,
rarity-weighted and a few seeded randomised ones) give an upper bound,
and dual fitting (element weights summing to at most 1 inside any
single subset) gives a strong lower bound that often proves the greedy
cover optimal outright. Otherwise an exact depth-first
branch-and-bound proves optimality, branching on the uncovered element
contained in the fewest subsets and pruning with the dual weight
bound, a top-gains prefix bound, a largest-subset size bound and a
transposition memo on the uncovered mask.

## Run locally

```sh
mkdir -p /tmp/in /tmp/out
printf '2\n5 4\n3 0 1 2\n2 2 3\n2 3 4\n3 0 2 4\n4 3\n2 0 1\n2 1 2\n1 0\n' > /tmp/in/sample.in
ESC_INPUT_DIR=/tmp/in ESC_OUTPUT_DIR=/tmp/out python3 -P -s main.py < /dev/null
cat /tmp/out/sample.out   # 2, then -1
```

Or through the stdin fallback:

```sh
printf '2\n5 4\n3 0 1 2\n2 2 3\n2 3 4\n3 0 2 4\n4 3\n2 0 1\n2 1 2\n1 0\n' | python3 -P -s main.py
```

Submitted for the [make.fun bounty](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918).
