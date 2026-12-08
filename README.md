# 0/1 Knapsack Blitz — Fastest Solver Wins

[![Bounty](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/chongphoshun/makefun-u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/chongphoshun/makefun-u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the [0/1 Knapsack Blitz bounty](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313):
an exact 0/1 knapsack solver in Python 3.13, standard library only.

## How it runs

The program reads the batch from `/input/<id>.in` and writes one answer
line per case to `/output/<id>.out` (file I/O, not stdin/stdout).

## Method — picked per case, always exact

- Every usable item fits → sum of values.
- `n * W <= 2,000,000` → **SWAR packed DP over capacities**: one DP cell
  per fixed-width lane of a single Python int, so a whole row updates
  with a handful of C-speed big-int ops; lane width adapts to the
  case's total value.
- `n * total_value <= 2,000,000` → **SWAR packed DP over values** in
  slack form (`total_weight - min_weight`, 0 = unreachable), same
  guard-bit per-lane max machinery, no saturation step.
- `n <= 30` → Pareto-frontier DP first (tiny on seeded-random cases),
  meet-in-the-middle as fallback.
- A per-lane max/min uses the guard-bit subtraction trick, so no lane
  can corrupt its neighbour; all answers are exact, nothing is a
  heuristic. Deterministic: no clock, no randomness, no network.

Local checks: 4/4 dev examples pass; 3,743 fuzz cases vs brute force /
textbook DP pass; hidden-like workloads (all 10 shapes from the kit's
RULES) agree with two independent baseline implementations.
