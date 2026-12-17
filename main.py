"""Futoshiki Blitz solver.

Bitmask domains per cell, queue-driven propagation:
  * a singleton value leaves its row and column,
  * an inequality a < b trims a below b's largest remaining value and
    b above a's smallest remaining value (bounds travel through chains
    of still-empty cells),
  * hidden singles in every row and column,
then branch on the cell with the fewest remaining values (ties broken
by inequality degree).  A cell is only re-queued when its smallest or
largest value moved or it became a singleton, since nothing else about
a shrink can affect its neighbours.
"""

import os
import sys

_STRUCT = {}


def _structure(n):
    got = _STRUCT.get(n)
    if got is not None:
        return got
    peers = []
    units = []
    for r in range(n):
        units.append(tuple(r * n + c for c in range(n)))
    for c in range(n):
        units.append(tuple(r * n + c for r in range(n)))
    for r in range(n):
        for c in range(n):
            i = r * n + c
            peers.append(tuple(
                [r * n + k for k in range(n) if k != c]
                + [k * n + c for k in range(n) if k != r]
            ))
    full = (1 << n) - 1
    # BELOW[m]: values < m ; ABOVE[m]: values > m   (value v is bit v-1)
    below = [0] * (n + 2)
    above = [0] * (n + 2)
    for m in range(n + 2):
        below[m] = (1 << (m - 1)) - 1 if m >= 1 else 0
        above[m] = full & ~((1 << m) - 1) if m >= 1 else full
    got = (tuple(peers), tuple(units), full, below, above)
    _STRUCT[n] = got
    return got


HIDDEN = True


def solve_puzzle(n, givens, ineq):
    """givens: flat list of n*n ints (0 = empty).
    ineq: flat list of cell-index pairs (smaller, larger).
    Returns flat list of n*n solved values."""
    peers, units, full, below, above = _structure(n)
    nn = n * n
    up = [[] for _ in range(nn)]    # cells this cell must be smaller than
    down = [[] for _ in range(nn)]  # cells this cell must be larger than
    for a, b in ineq:
        up[a].append(b)
        down[b].append(a)
    up = [tuple(x) for x in up]
    down = [tuple(x) for x in down]
    degree = [len(up[i]) + len(down[i]) for i in range(nn)]
    ru = [i // n for i in range(nn)]       # row unit index
    cu = [n + i % n for i in range(nn)]    # column unit index

    dom0 = [full] * nn
    stack0 = []
    for i, g in enumerate(givens):
        if g:
            dom0[i] = 1 << (g - 1)
            stack0.append(i)
        elif up[i] or down[i]:
            stack0.append(i)

    def propagate(dom, stack):
        inq = bytearray(nn)
        dirty = bytearray(2 * n)
        for i in stack:
            inq[i] = 1
            dirty[ru[i]] = dirty[cu[i]] = 1
        while True:
            while stack:
                i = stack.pop()
                inq[i] = 0
                d = dom[i]
                if d & (d - 1) == 0:
                    nd_bit = ~d
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            nd = pd & nd_bit
                            if not nd:
                                return False
                            dom[p] = nd
                            dirty[ru[p]] = dirty[cu[p]] = 1
                            if not inq[p] and (
                                nd & (nd - 1) == 0
                                or nd.bit_length() != pd.bit_length()
                                or (nd & -nd) != (pd & -pd)
                            ):
                                inq[p] = 1
                                stack.append(p)
                # inequality bounds
                lo = (d & -d).bit_length()   # smallest value
                hi = d.bit_length()          # largest value
                if up[i]:
                    keep = above[lo]
                    for p in up[i]:
                        pd = dom[p]
                        nd = pd & keep
                        if nd != pd:
                            if not nd:
                                return False
                            dom[p] = nd
                            dirty[ru[p]] = dirty[cu[p]] = 1
                            if not inq[p] and (
                                nd & (nd - 1) == 0
                                or nd.bit_length() != pd.bit_length()
                                or (nd & -nd) != (pd & -pd)
                            ):
                                inq[p] = 1
                                stack.append(p)
                if down[i]:
                    keep = below[hi]
                    for p in down[i]:
                        pd = dom[p]
                        nd = pd & keep
                        if nd != pd:
                            if not nd:
                                return False
                            dom[p] = nd
                            dirty[ru[p]] = dirty[cu[p]] = 1
                            if not inq[p] and (
                                nd & (nd - 1) == 0
                                or nd.bit_length() != pd.bit_length()
                                or (nd & -nd) != (pd & -pd)
                            ):
                                inq[p] = 1
                                stack.append(p)
            if not HIDDEN:
                return True
            # hidden singles: a value that fits in one cell of a unit;
            # only units containing a changed cell can gain one
            todo = [u for u in range(2 * n) if dirty[u]]
            if not todo:
                return True
            for u in todo:
                dirty[u] = 0
            changed = False
            for u in todo:
                unit = units[u]
                once = 0
                twice = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                if once != full:
                    return False
                hidden = once & ~twice
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                dom[i] = bit
                                dirty[ru[i]] = dirty[cu[i]] = 1
                                if not inq[i]:
                                    inq[i] = 1
                                    stack.append(i)
                                changed = True
                            break
            if not changed and not stack:
                # rescan units dirtied by assignments handled next pass;
                # if none were dirtied we are done
                if not any(dirty):
                    return True

    def search(dom, stack):
        if not propagate(dom, stack):
            return None
        best = -1
        best_cnt = n + 1
        best_deg = -1
        for i in range(nn):
            d = dom[i]
            cnt = d.bit_count()
            if 1 < cnt < best_cnt or (cnt == best_cnt and degree[i] > best_deg):
                best = i
                best_cnt = cnt
                best_deg = degree[i]
                if cnt == 2 and degree[i] >= 2:
                    break
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = 1 << (d.bit_length() - 1)  # largest value first
            d ^= bit
            child = dom[:]
            child[best] = bit
            got = search(child, [best])
            if got is not None:
                return got
        return None

    solved = search(dom0, stack0)
    return [d.bit_length() for d in solved]


def solve_batch(data):
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos], nums[pos + 1], nums[pos + 2], nums[pos + 3]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        grid = solve_puzzle(n, givens, ineq)
        for r in range(n):
            out_lines.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(solve_batch(data))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve_batch(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
