# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/yodalef/sliding-15-puzzle-20261228/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/yodalef/sliding-15-puzzle-20261228/reward.svg)

This program reads one or more 4x4 sliding-tile boards and, for each
board, prints the exact minimum number of single-tile slides needed to
reach the solved arrangement `1 2 3 ... 15 0`. Nothing is approximated:
every answer is the depth at which an exhaustive, admissibly guided
search first reaches the goal, so the number printed is a proven
optimum rather than a good guess. A file may contain up to fourteen
boards back to back, each given as four lines of four space-separated
integers with `0` for the blank, and the answers come out one per line
in the same order.

## Why this is hard, and what actually works

The 15-puzzle has about 10^13 reachable positions, and a random board
typically needs somewhere between 35 and 60 slides. Plain Manhattan
distance underestimates that by a wide margin, because it pretends every
tile can glide home independently, ignoring both the blank having to be
in the right place at the right time and tiles having to get out of each
other's way. Linear conflicts and walking distance close only a little
of that gap. In an IDA* search the number of expanded nodes grows
roughly exponentially in the gap between the heuristic value and the
true answer, so a heuristic that is ten moves short is not ten moves'
worth of extra work — it is orders of magnitude more work. In Python,
where a carefully written search loop manages a few hundred thousand
nodes per second, the whole game is therefore to buy the strongest
possible heuristic that still fits in the repository and evaluates
quickly, and then to make the inner loop of the search as lean as
possible.

## Additive disjoint pattern databases

The heuristic used here is built from pattern databases. Pick a small
group of tiles, say the four tiles whose home cells form the top-left
2x2 block. Forget everything about the other eleven tiles except where
the blank is. In that abstract world, sliding a group tile costs one
and sliding the blank through a cell occupied by a non-group tile costs
nothing, because that slide is some other group's problem. A 0-1
breadth-first search from the abstract goal state then gives, for every
placement of the group tiles and the blank, the minimum possible number
of group-tile slides needed to bring the group home. That number is a
lower bound on how many slides of those particular tiles any real
solution must contain.

The key trick is additivity. If the fifteen tiles are partitioned into
disjoint groups, every real slide moves a tile belonging to exactly one
group, so the abstract distances of the groups can simply be added: the
sum is still a lower bound on the length of any solution, yet it is far
more informed than Manhattan distance because it accounts for the blank
having to travel to each tile and for tiles within a group blocking one
another. Including the blank in every group's abstract state is what
makes this strong — a version that ignores the blank was measured during
development and left a much larger gap to the true answers, which the
search then had to pay for exponentially.

Groups of four tiles (plus the blank) were chosen as the sweet spot.
There are P(16, 5) = 524,160 abstract states for such a group, small
enough that its table compresses to a few tens of kilobytes, while a
five-tile group has eleven times as many states and its table no longer
fits alongside the others. Each partition therefore splits the tiles
4 + 4 + 4 + 3. Several different partitions are stored — the four
quadrant blocks, an offset blocking shifted by one column, the four
plain rows, and a mid-height blocking — because different partitions
"see" different obstructions: a board whose difficulty lives in the
columns is priced more accurately by one partition, a board tangled in
the rows by another. The heuristic is the maximum of the partition sums
(the maximum of admissible heuristics is admissible). The quadrant and
offset partitions are always used, and for the third slot the program
picks, per board, whichever of the row and mid-block partitions gives
the larger value on that board, since evaluating a fourth partition on
every node cost more time than the extra pruning saved.

## The table file

`pdb.txt` holds fourteen tables, one per line, each zlib-compressed and
base64-encoded so the repository stays plain text. Two details keep it
small (about 614 KB in total). First, a table does not store the
abstract distance itself but its excess over the group's Manhattan
distance; the excess is a small number (never more than 8 in these
tables) with a very skewed distribution, and the Manhattan part is
maintained incrementally during the search instead of being looked up.
Second, the abstract index puts the blank in the lowest nibble, followed
by one nibble per group tile; neighbouring entries then differ only in
the blank position, which makes the byte stream much more compressible
than the more obvious layout. Groups shared between two partitions (the
top and bottom rows) are stored once. At start-up the tables are decoded
into plain `bytes` objects, so a heuristic lookup during the search is a
single indexing operation.

The tables were produced by a generator script written for this entry:
for each group it runs the 0-1 BFS described above over all 524,160
abstract states (43,680 for the three-tile groups), subtracts the
Manhattan component, reindexes to the blank-first layout, compresses and
encodes. The generator also verified that the heuristic is zero on the
solved board and never exceeds the known answer on any example board.

## The search

The solver is IDA*: depth-first search with a bound on `g + h`, raising
the bound to the smallest exceeded value after each pass, until the goal
is reached. A few refinements matter a great deal in practice:

- The parity of any solution is fixed by the colour of the blank's
  starting cell, so the bound starts at the heuristic value rounded to
  that parity and increases in steps of two, skipping passes that could
  never succeed.
- A transposition table remembers the shallowest depth at which each
  board was reached during the current pass; reaching the same board
  again at the same or a greater depth is pruned immediately. Different
  move orders often commute to the same position, and this cuts the
  node count substantially.
- Candidate moves are generated with their heuristic values, moves that
  already exceed the bound are pruned before recursing (while still
  contributing their `g + h` to the next bound), the immediate reversal
  of the previous slide is never generated, and the remaining moves are
  tried in order of increasing heuristic value.
- The abstract indices are maintained incrementally: sliding a tile
  changes the blank nibble of every group index by the same small amount
  and one tile nibble in each partition, so updating the heuristic state
  is a handful of integer additions rather than a recomputation from the
  board. Partition sums are evaluated with early exit — as soon as one
  partition already proves the move exceeds the bound, the others are
  not evaluated.
- The recursive search function binds the tables and precomputed move
  data as default arguments, which turns global lookups into fast local
  ones in CPython's inner loop.

Unsolvable boards, should any appear, are detected up front by the
standard inversion-parity test and reported as `-1` rather than
searched forever.

## Running it

The program is plain Python 3 with no dependencies beyond the standard
library:

```
python3 main.py < boards.in
```

When a harness case is present — files matching `/input/*.in` — each
such file is solved and the answers are written to the corresponding
`/output/<id>.out`. When no input case is present, boards are read from
standard input and answers written to standard output, which is how the
brief's sample is exercised. The table file is located relative to
`main.py` itself, so the working directory does not matter. For local
testing, the `INPUT_DIR` and `OUTPUT_DIR` environment variables can
override the default `/input` and `/output` directories.

## Example results

All seven example cases from the competition kit reproduce the reference
outputs exactly. Wall-clock times measured locally for a complete run of
`main.py` (including interpreter start-up and table decoding) were:

| case | boards | answers | time |
| --- | --- | --- | --- |
| ex1-brief | 1 | 9 | 0.09 s |
| ex2-near | 12 | 0 to 26 | 0.09 s |
| p1-practice | 10 | 38 to 53 | 0.86 s |
| p2-practice | 13 | 37 to 51 | 0.79 s |
| p3-practice | 12 | 32 to 52 | 0.91 s |
| p4-practice | 12 | 36 to 53 | 0.95 s |
| p5-longest | 13 | 31 to 60 | 1.62 s |

The longest case is dominated by a single 60-move board; most individual
boards solve in a few hundredths of a second. The heuristic values on
the practice boards typically fall about 6 to 10 moves short of the
true answer, compared with roughly 12 to 20 for Manhattan distance
alone, and it is that difference, exponentiated by the search, that
makes exact solving of a dozen hard boards inside a couple of seconds
feasible in pure Python.
