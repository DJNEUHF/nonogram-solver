# Nonogram solver

A nonogram (picross) solver for the make.fun competition
[Build the best nonogram solver, 2 December 2026](https://make.fun/bounty/nonogram-solver-01-run-20261202).

## How it works

`main.ts` (Node 22, no dependencies) reads every puzzle in
`$MAKEFUN_INPUT_DIR/<id>/puzzle.txt` and writes
`$MAKEFUN_OUTPUT_DIR/<id>/solution.txt`.

Each puzzle is a grid with row and column block clues. The solver:

1. **Line solving** — for every row and column, a forward/backward dynamic
   program enumerates all placements consistent with the clue and the known
   cells, and fixes any cell that agrees across all placements. Rows and
   columns are processed from a queue until a fixed point (or a
   contradiction).
2. **Backtracking search** — when line solving stalls, it branches on the
   most constrained unknown cell (fewest placements in its row/column),
   trying filled then empty, recursing with propagation. The search uses a
   deterministic work budget (nodes / line analyses counted, never the
   clock), so two runs produce byte-identical output.
3. **Deterministic budget** — the node budget is shared across the set and
   divided fairly per puzzle; the analysis budget is global. If a puzzle
   exhausts its budget, the best partial grid is emitted (unknowns as `.`).

## Results (practice set, kit scorer)

| | score |
|---|---|
| House baseline `line-guess 1.0.0` | 200,000 (solves i001, i003) |
| This solver (v1) | **400,000** (solves i001–i004) |

The 6 larger practice puzzles (44×43 up to 65×69) need stronger search
than single-cell branching; that is the known next step.

## Run it

```sh
MAKEFUN_INPUT_DIR=<kit>/practice/input \
MAKEFUN_OUTPUT_DIR=/tmp/out \
node main.ts
```

Then score with the kit scorer:

```sh
MAKEFUN_OUTPUT_DIR=/tmp/out \
MAKEFUN_REFERENCE_DIR=<kit>/practice/reference \
MAKEFUN_SCORES_DIR=/tmp/scores \
node <kit>/program/scorer/score.ts
```
