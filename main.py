"""Optimal solver for the sliding 15-puzzle.

For every board in the input this prints the proven minimum number of
single-tile slides needed to reach the solved board 1..15, 0.

Method
------
The search is IDA* (iterative-deepening depth-first search) guided by
additive disjoint pattern databases.  The fifteen tiles are split, in
several different ways, into four disjoint groups of sizes 4, 4, 4 and 3.
For one group we precompute, for every placement of the group's tiles and
of the blank, the smallest possible number of slides of *group* tiles
that brings the group home, assuming the blank may pass freely through
cells holding tiles outside the group (those slides cost 0 in the
abstract problem, slides of group tiles cost 1).  Because the groups of
one partition are disjoint, every real slide moves a tile of exactly one
group, so the sum of the four abstract distances never overestimates the
true distance: the heuristic is admissible, and IDA* therefore returns a
proven optimum, never a guess.

Four partitions are stored (quadrant blocks, an offset blocking, plain
rows, and mid-height blocks).  The first two are always used; of the
remaining two, whichever gives the larger heuristic value on the board
being solved is used as the third, and the heuristic is the maximum of
the three partition sums.  Tables store only the excess of the abstract
distance over the group's Manhattan distance, which keeps the compressed
table file small; the Manhattan part is maintained incrementally during
the search.

A transposition table records, for the current IDA* iteration, the
smallest depth at which each board was reached, so a board reached again
at the same or a greater depth is not expanded twice.  Candidate moves
are ordered by increasing heuristic value, immediate reversals are
skipped, and the depth bound steps by two because the parity of any
solution is fixed by the colour of the blank's starting cell.
"""

import base64
import os
import sys
import zlib

# Tile groups of the four partitions, in the order their tables appear
# (deduplicated) in pdb.txt.  The first two partitions are always used;
# the third slot is filled per board by whichever of the last two
# partitions looks stronger on that board.
PARTITIONS = [
    [(1, 2, 5, 6), (3, 4, 7, 8), (9, 10, 13, 14), (11, 12, 15)],
    [(2, 3, 6, 7), (10, 11, 14, 15), (1, 5, 9, 13), (4, 8, 12)],
    [(1, 2, 3, 4), (5, 6, 7, 8), (9, 10, 11, 12), (13, 14, 15)],
    [(5, 6, 9, 10), (7, 8, 11, 12), (1, 2, 3, 4), (13, 14, 15)],
]

# Neighbour cells of each cell, as (neighbour, direction index) pairs.
# Direction indices 0..3 stand for blank displacements -4, -1, +1, +4.
_DIRECTIONS = (-4, -1, 1, 4)
NEIGHBOURS = []
for _p in range(16):
    _r, _c = divmod(_p, 4)
    _lst = []
    if _r > 0:
        _lst.append((_p - 4, 0))
    if _r < 3:
        _lst.append((_p + 4, 3))
    if _c > 0:
        _lst.append((_p - 1, 1))
    if _c < 3:
        _lst.append((_p + 1, 2))
    NEIGHBOURS.append(tuple(_lst))
NEIGHBOURS = tuple(NEIGHBOURS)

# MANHATTAN[tile][cell]
MANHATTAN = [[abs(p // 4 - (t - 1) // 4) + abs(p % 4 - (t - 1) % 4)
              for p in range(16)] for t in range(16)]

# MANH_DELTA[(tile << 8) | (blank << 4) | neighbour] is the change in the
# total Manhattan distance when `tile` slides from `neighbour` into the
# blank cell `blank`.
MANH_DELTA = [0] * 4096
for _t in range(16):
    for _bl in range(16):
        for _nb in range(16):
            MANH_DELTA[(_t << 8) | (_bl << 4) | _nb] = (
                MANHATTAN[_t][_bl] - MANHATTAN[_t][_nb])


def load_tables():
    """Read pdb.txt next to this file and return the list of tables."""
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "pdb.txt"), "r") as f:
        lines = [line.strip() for line in f if line.strip()]
    return [zlib.decompress(base64.b64decode(line)) for line in lines]


# Map every group to its table; groups shared by two partitions (the top
# row and the bottom row appear in both the row and mid-block partitions)
# share one stored table.
_TABLES = load_tables()
_GROUP_TABLE = {}
_pos = 0
for _part in PARTITIONS:
    for _tiles in _part:
        if _tiles not in _GROUP_TABLE:
            _GROUP_TABLE[_tiles] = _TABLES[_pos]
            _pos += 1
PARTITION_TABLES = [[_GROUP_TABLE[tiles] for tiles in part]
                    for part in PARTITIONS]


def solve_board(board):
    """Return the optimal number of slides for one board (list of 16).

    Unsolvable boards (which the competition inputs should not contain)
    return -1 instead of searching forever: on a 4-wide board a position
    is solvable exactly when the inversion count plus the blank's row
    from the bottom is odd.
    """
    tiles = [t for t in board if t]
    inversions = sum(1 for i in range(15) for j in range(i + 1, 15)
                     if tiles[i] > tiles[j])
    blank_row_from_bottom = 4 - (board.index(0) // 4)
    if (inversions + blank_row_from_bottom) % 2 == 0:
        return -1
    pos = [0] * 16
    for p, t in enumerate(board):
        pos[t] = p
    blank = pos[0]
    manh = sum(MANHATTAN[t][pos[t]] for t in range(1, 16))

    # Abstract index of every group: blank in the low nibble, then one
    # nibble per group tile, in group order.
    part_idx = []
    part_h = []
    for pi, part in enumerate(PARTITIONS):
        idxs = []
        h = manh
        for gi, tiles in enumerate(part):
            idx = blank
            for i, t in enumerate(tiles):
                idx |= pos[t] << (4 + 4 * i)
            idxs.append(idx)
            h += PARTITION_TABLES[pi][gi][idx]
        part_idx.append(idxs)
        part_h.append(h)

    # Always use partitions 0 and 1, plus the stronger of 2 and 3.
    third = 2 if part_h[2] >= part_h[3] else 3
    chosen = (0, 1, third)
    groups = [tiles for pi in chosen for tiles in PARTITIONS[pi]]
    tables = [PARTITION_TABLES[pi][gi]
              for pi in chosen for gi in range(4)]
    idx = [part_idx[pi][gi] for pi in chosen for gi in range(4)]
    h0 = max(part_h[pi] for pi in chosen)
    if h0 == 0:
        return 0

    # For each tile and each blank direction, the adjustments to the
    # abstract indices of the groups containing that tile.  The blank
    # nibble itself changes by the same amount in every group, which is
    # handled separately in the search loop.
    tile_adj = [[None] * 4 for _ in range(16)]
    membership = [[] for _ in range(16)]
    for gi, tiles in enumerate(groups):
        for i, t in enumerate(tiles):
            membership[t].append((gi, 4 + 4 * i))
    for t in range(1, 16):
        for di, d in enumerate(_DIRECTIONS):
            tile_adj[t][di] = tuple((gi, (-d) << shift)
                                     for gi, shift in membership[t])

    board = list(board)
    board_int = 0
    for p, t in enumerate(board):
        board_int |= t << (4 * p)
    tt = {}
    t0, t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11 = tables

    def dfs(blank, prev, g, h, manh, bound, bint,
            board=board, idx=idx, tt=tt, neighbours=NEIGHBOURS,
            tile_adj=tile_adj, manh_delta=MANH_DELTA,
            t0=t0, t1=t1, t2=t2, t3=t3, t4=t4, t5=t5,
            t6=t6, t7=t7, t8=t8, t9=t9, t10=t10, t11=t11):
        if h == 0:
            return -1
        old = tt.get(bint)
        if old is not None and old <= g:
            return 999
        tt[bint] = g
        cand = []
        best = 999
        ng = g + 1
        lim = bound - ng
        i0, i1, i2, i3, i4, i5, i6, i7, i8, i9, i10, i11 = idx
        for nb, di in neighbours[blank]:
            if nb == prev:
                continue
            tile = board[nb]
            d = nb - blank
            nidx = [i0 + d, i1 + d, i2 + d, i3 + d,
                    i4 + d, i5 + d, i6 + d, i7 + d,
                    i8 + d, i9 + d, i10 + d, i11 + d]
            for gi, adj in tile_adj[tile][di]:
                nidx[gi] += adj
            nmanh = manh + manh_delta[(tile << 8) | (blank << 4) | nb]
            nh = nmanh + t0[nidx[0]] + t1[nidx[1]] + t2[nidx[2]] + t3[nidx[3]]
            if nh <= lim:
                s = nmanh + t4[nidx[4]] + t5[nidx[5]] + t6[nidx[6]] + t7[nidx[7]]
                if s > nh:
                    nh = s
                if nh <= lim:
                    s = (nmanh + t8[nidx[8]] + t9[nidx[9]]
                         + t10[nidx[10]] + t11[nidx[11]])
                    if s > nh:
                        nh = s
            f = ng + nh
            if f > bound:
                if f < best:
                    best = f
                continue
            cand.append((nh, nb, tile, nidx, nmanh))
        cand.sort()
        old_idx = idx[:]
        for nh, nb, tile, nidx, nmanh in cand:
            board[blank] = tile
            board[nb] = 0
            idx[:] = nidx
            r = dfs(nb, blank, ng, nh, nmanh, bound,
                    bint ^ (tile << (4 * nb)) ^ (tile << (4 * blank)))
            idx[:] = old_idx
            board[blank] = 0
            board[nb] = tile
            if r == -1:
                return -1
            if r < best:
                best = r
        return best

    # The parity of any solution is fixed by the blank's starting colour,
    # so the bound can start at the heuristic value rounded to that
    # parity and step by two.
    bound = h0
    if (bound - ((blank // 4 + blank % 4) & 1)) & 1:
        bound += 1
    while True:
        tt.clear()
        r = dfs(blank, -1, 0, h0, manh, bound, board_int)
        if r == -1:
            return bound
        bound = r
        if (bound - ((blank // 4 + blank % 4) & 1)) & 1:
            bound += 1


def solve_text(text):
    """Solve every board in `text`, returning one answer per line."""
    nums = list(map(int, text.split()))
    answers = []
    for start in range(0, len(nums) - 15, 16):
        answers.append(str(solve_board(nums[start:start + 16])))
    return "\n".join(answers) + ("\n" if answers else "")


def main():
    input_dir = os.environ.get("INPUT_DIR", "/input")
    output_dir = os.environ.get("OUTPUT_DIR", "/output")
    cases = []
    if os.path.isdir(input_dir):
        cases = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
    if cases:
        os.makedirs(output_dir, exist_ok=True)
        for name in cases:
            with open(os.path.join(input_dir, name), "r") as f:
                result = solve_text(f.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join(output_dir, out_name), "w") as f:
                f.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    main()
