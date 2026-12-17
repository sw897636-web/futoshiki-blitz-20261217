"""Futoshiki Blitz solver: queue-driven bitmask propagation + MRV search.

Reads a batch of puzzles from the single file in /input and writes the
solved grids to /output under the same basename (.in -> .out).  When no
/input directory exists (local sample check) it reads stdin and prints.

Propagation, to a fixed point, after every guess:
  * a cell reduced to one value removes that value from its row/column;
  * an inequality a < b trims a to values below max(b) and b to values
    above min(a), so bounds travel through still-empty cells;
  * a value that fits in only one cell of a row/column is placed there
    (hidden single), and a value fitting nowhere fails the node.
Only cells whose domain shrank are re-queued.  Branching picks the open
cell with the fewest remaining values (ties: most inequality neighbours),
trying values smallest first.  Domains are a flat list of int bitmasks,
copied per branch.
"""

import os
import sys

_PEERS = {}
_UNITS = {}
_ROW = {}
_COL = {}
# Bound-trim masks indexed by a domain's min / max value (1..8):
# a < b keeps in b only values above min(a), in a only below max(b).
_KEEP_ABOVE = [0] + [~((1 << v) - 1) for v in range(1, 9)]
_KEEP_BELOW = [0, 0] + [(1 << (v - 1)) - 1 for v in range(2, 9)]
_LO = [0] * 256
_HI = [0] * 256
for _mask in range(1, 256):
    _LO[_mask] = (_mask & -_mask).bit_length()
    _HI[_mask] = _mask.bit_length()


def _tables(n):
    peers = _PEERS.get(n)
    if peers is None:
        peers = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + cc for cc in range(n) if cc != c]
                ps += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(ps))
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        _PEERS[n] = peers
        _UNITS[n] = units
        _ROW[n] = [i // n for i in range(n * n)]
        _COL[n] = [n + i % n for i in range(n * n)]
    return peers, _UNITS[n], _ROW[n], _COL[n]


def _propagate(dom, stack, peers, less, greater, inq, dirty, row_of, col_of):
    """Drain the work stack; False on contradiction.

    Every shrink marks the cell's row and column dirty, so the hidden
    single sweep only revisits units that changed since it last ran.
    """
    while stack:
        i = stack.pop()
        inq[i] = 0
        d = dom[i]
        if d == 0:
            return False
        if d & (d - 1) == 0:
            nd_bit = ~d
            for p in peers[i]:
                pd = dom[p]
                if pd & d:
                    pd &= nd_bit
                    if pd == 0:
                        return False
                    dom[p] = pd
                    dirty[row_of[p]] = 1
                    dirty[col_of[p]] = 1
                    if not inq[p]:
                        inq[p] = 1
                        stack.append(p)
        # i < b: b must exceed min(i)
        keep = _KEEP_ABOVE[_LO[d]]
        for b in greater[i]:
            bd = dom[b]
            nd = bd & keep
            if nd != bd:
                if nd == 0:
                    return False
                dom[b] = nd
                dirty[row_of[b]] = 1
                dirty[col_of[b]] = 1
                if not inq[b]:
                    inq[b] = 1
                    stack.append(b)
        # a < i: a must stay below max(i)
        keep = _KEEP_BELOW[_HI[d]]
        for a in less[i]:
            ad = dom[a]
            nd = ad & keep
            if nd != ad:
                if nd == 0:
                    return False
                dom[a] = nd
                dirty[row_of[a]] = 1
                dirty[col_of[a]] = 1
                if not inq[a]:
                    inq[a] = 1
                    stack.append(a)
    return True


def _hidden(dom, units, full, dirty, row_of, col_of):
    """Place hidden singles in dirty units; changed cells, or None.

    Units untouched since the last sweep cannot hold a new hidden
    single (their domains are unchanged), so they are skipped.
    """
    changed = []
    for u in range(len(units)):
        if not dirty[u]:
            continue
        dirty[u] = 0
        unit = units[u]
        once = 0
        twice = 0
        for i in unit:
            d = dom[i]
            twice |= once & d
            once |= d
        if once != full:
            return None
        singles = once & ~twice
        if singles:
            # One pass over the unit places every hidden single: a cell
            # holding such a value is its only possible home.  Two of
            # them landing on the same cell is a contradiction.
            for i in unit:
                hit = dom[i] & singles
                if hit:
                    if hit & (hit - 1):
                        return None
                    if dom[i] != hit:
                        dom[i] = hit
                        dirty[row_of[i]] = 1
                        dirty[col_of[i]] = 1
                        changed.append(i)
    return changed


def _search(dom, stack, peers, units, less, greater, deg, full, m,
            row_of, col_of, inq, dirty):
    for i in stack:
        inq[i] = 1
    while stack or any(dirty):
        if not _propagate(dom, stack, peers, less, greater, inq, dirty,
                          row_of, col_of):
            for i in stack:  # inq/stack are shared with the parent node
                inq[i] = 0
            stack.clear()
            return None
        changed = _hidden(dom, units, full, dirty, row_of, col_of)
        if changed is None:
            return None
        stack = changed
        for i in stack:
            inq[i] = 1
    # MRV branch cell: fewest values, then most inequality neighbours.
    best = -1
    best_key = 99
    for i in range(m):
        d = dom[i]
        if d & (d - 1):
            key = d.bit_count() * 16 - deg[i]
            if key < best_key:
                best_key = key
                best = i
                if key < 32:  # 2 values and high degree: good enough
                    pass
    if best < 0:
        return dom
    d = dom[best]
    while d:
        bit = d & -d
        d ^= bit
        child = dom[:]
        child[best] = bit
        child_dirty = bytearray(len(units))
        child_dirty[row_of[best]] = 1
        child_dirty[col_of[best]] = 1
        stack.append(best)
        got = _search(child, stack, peers, units, less, greater, deg, full,
                      m, row_of, col_of, inq, child_dirty)
        if got is not None:
            return got
    return None


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        full = (1 << n) - 1
        dom = [full] * m
        for i in range(m):
            v = nums[pos + i]
            if v:
                dom[i] = 1 << (v - 1)
        pos += m
        less = [[] for _ in range(m)]
        greater = [[] for _ in range(m)]
        deg = [0] * m
        for _ in range(k):
            a = nums[pos] * n + nums[pos + 1]
            b = nums[pos + 2] * n + nums[pos + 3]
            pos += 4
            greater[a].append(b)
            less[b].append(a)
            deg[a] += 1
            deg[b] += 1
        peers, units, row_of, col_of = _tables(n)
        solved = _search(dom, list(range(m)), peers, units, less, greater,
                         deg, full, m, row_of, col_of, bytearray(m),
                         bytearray(b"\x01" * (2 * n)))
        rows = []
        for r in range(n):
            base = r * n
            rows.append(" ".join(str(solved[base + c].bit_length())
                                 for c in range(n)))
        out.append("\n".join(rows))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    name = None
    if os.path.isdir(in_dir):
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(solve_batch(data))
    else:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
