# 0/1 Knapsack Blitz — Fastest Solver Wins

[![make.fun bounty](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ifulchina-ops/knapsack-blitz-v2/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ifulchina-ops/knapsack-blitz-v2/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in pure Python 3.13 (standard library only),
built for the make.fun bounty
[u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).

## How it works

`main.py` reads the batch in `/input/<id>.in` and writes answers to
`/output/<id>.out`. Per case it picks an exact method:

- Items that can never be taken (value 0 or heavier than capacity) are
  dropped; if everything usable fits, the answer is the value sum.
- Small cases (n ≤ 20) use meet-in-the-middle; n ≤ 30 adds a Pareto
  frontier with a two-pointer merge as a fallback.
- Larger cases start with branch-and-bound over density-sorted items,
  pruned by a fractional-knapsack upper bound from prefix sums. The
  node budget scales with the estimated DP fallback cost, so easy
  cases finish in B&B and hard ones fall through quickly.
- Fallbacks: a SWAR packed-field DP over capacities (with a
  per-weight top-k reduction), grouped divide-and-conquer transitions
  when weights repeat heavily, and the mirrored pair over values when
  total value is the smaller dimension.

Verified against brute force on hundreds of random cases across all
regimes and against the kit's public examples.

## License

0BSD — see [LICENSE](LICENSE).
