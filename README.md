# Futoshiki Blitz Solver

![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/wantakimax6/futoshiki-blitz-solver/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/wantakimax6/futoshiki-blitz-solver/reward.svg)

Entry for the make.fun bounty
[Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989).

`main.py` (Python 3.13, standard library only) reads a batch of Futoshiki
puzzles from `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and writes the solved
grids to `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`). Run by hand with no
input directory, it reads stdin and writes stdout instead.

## How it works

- Each cell keeps its possible values as a bitmask.
- Queue-driven propagation: a singleton value leaves its row and column, and
  each inequality `a < b` trims `a` below `b`'s largest remaining value and
  `b` above `a`'s smallest remaining value, so bounds travel through chains
  of still-empty cells. A cell is only re-queued when its smallest or largest
  value moved or it became a singleton.
- Hidden singles: after the queue drains, rows and columns containing a
  changed cell are scanned for a value that fits in exactly one cell.
- Search branches on the cell with the fewest remaining values (ties broken
  by inequality degree), trying the largest value first.

## Local check

```sh
python3 main.py < sample.txt
```
