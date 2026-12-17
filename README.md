# Futoshiki Blitz solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/sw897636-web/futoshiki-blitz-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/sw897636-web/futoshiki-blitz-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Futoshiki solver for the [make.fun Futoshiki Blitz bounty](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989): batches of 4x4 to 8x8 Latin-square grids with inequality clues, solved in the least CPU time.

## How it works

`main.py` (Python 3.13, standard library only) reads the batch from the single file in `/input` and writes the solved grids to `/output` under the same basename. Run by hand with no `/input` directory, it reads stdin and prints, which is how the public sample is checked.

Each cell's remaining values are a bitmask in a flat list. After every guess, propagation runs to a fixed point, re-queueing only cells whose domain shrank:

- a cell reduced to one value removes that value from its row and column;
- an inequality `a < b` trims `a` to values below the largest left in `b` and `b` to values above the smallest left in `a`, so bounds travel through still-empty cells;
- a value that fits in only one cell of a row or column is placed there (hidden single), sweeping only the rows and columns that changed since the last sweep.

Branching picks the open cell with the fewest remaining values, breaking ties toward the cell with the most inequality neighbours, and tries values smallest first. Domains are copied per branch; output is deterministic.

## Local check

```sh
python3 -P -s main.py < sample.txt
```

with the sample from the bounty page prints the solved 4x4 grid. On self-generated minimal-clue batches mimicking the hidden-test generator (mostly 7x7/8x8, 8-30 puzzles per file), each file solves in well under the 1.9 s per-test cap, interpreter startup included.

## License

MIT
