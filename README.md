[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/casg7322-ui/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/casg7322-ui/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

# 0/1 Knapsack Blitz — exact packed-DP solver

Entry for the [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
bounty. `main.py` (Python 3.13, standard library only) reads the single
`/input/<id>.in` file and writes exact maximum total values to
`/output/<id>.out`, one per case.

## How it works

Each case is solved by the cheapest exact method for its shape:

- **All usable items fit** — the answer is their total value.
- **Packed capacity DP** — the whole DP row lives in one Python `int`:
  `W+1` fields of `B` bits, each field holding a value below `2**(B-1)`
  with a zero guard bit on top. Adding an item is a shift, an add of
  `value * ONES`, and a SWAR field-wise max (guard-bit compare, no
  borrow ever crosses a field), all executed in C by the big-int code.
- **Packed value DP** — the symmetric trick over values: fields store
  `K - min_weight` (`K = W+1`, 0 = unreachable), so a field-wise max
  keeps the lightest weight per value; the answer is the field index
  of the highest set bit.
- **Meet in the middle** — for small `n` with huge weights and values,
  both halves are reduced to Pareto frontiers of subset sums and
  combined with binary search (exact fits included).
- **Reductions** — per weight, only the top `floor(W/w)` values can
  ever be taken; per value, only the lightest items that fit together;
  identical items are binary-split. A plain Pareto frontier remains as
  a safety net for odd shapes.

The method is chosen per case from the packed sizes
(`(W+1) * field_bits` vs `(total_value+1) * field_bits`) and `n`, so
every case meeting one of the bounty's four bounds runs the fast path
for that bound. Parsing is a single `map(int, data.split())` pass.

## Verification

Checked against brute force on 3,000 small random cases, against
independent naive/frontier references on 400 medium cases of each
bound kind, on hand-made edge cases (N=0, W=0, exact fits,
greedy-fails, W=10^18), and on generated replicas of all ten hidden
test kinds — all exact, byte-identical across repeated runs, and
matching all four public examples.
