"""Chromatic Blitz: exact chromatic number for batches of graphs.

Reads the batch from /input/<id>.in (the only file in /input) and writes one
chromatic number per graph to /output/<id>.out. When /input is absent or
empty, falls back to reading stdin and writing stdout (sample check only).

Method per graph: split into connected components (the answer is the max
over components), then per component a greedy colouring for an upper bound,
a greedy max-clique for a lower bound, and a DSATUR branch-and-bound
k-colourability test for k between the bounds. Bitmask adjacency with
Python ints; stdlib only, no network, deterministic.
"""

import os
import sys

sys.setrecursionlimit(100000)


def _read_batch():
    """Return (data_bytes, output_path_or_None)."""
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    names = [n for n in names if n.endswith(".in")]
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        stem = name[:-3]
        return data, "/output/" + stem + ".out"
    return sys.stdin.buffer.read(), None


def _components(adj, n):
    """Yield (local_adj, size) for each connected component."""
    full = (1 << n) - 1
    seen = 0
    while seen != full:
        rest = full ^ seen
        v = (rest & -rest).bit_length() - 1
        comp = 0
        frontier = 1 << v
        while frontier:
            comp |= frontier
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & ~comp
        seen |= comp
        verts = []
        c = comp
        while c:
            b = c & -c
            verts.append(b.bit_length() - 1)
            c ^= b
        # relabel to 0..m-1 preserving order
        idx = {v: i for i, v in enumerate(verts)}
        m = len(verts)
        ladj = [0] * m
        for i, v in enumerate(verts):
            a = adj[v] & comp
            while a:
                b = a & -a
                ladj[i] |= 1 << idx[b.bit_length() - 1]
                a ^= b
        yield ladj, m


def _greedy_ub_dsatur(adj, n, deg):
    """Greedy colouring in DSATUR order (most saturated first).

    Usually tighter than degree order on sparse / triangle-free graphs,
    which avoids k-colourability tests entirely when it meets the clique bound.
    """
    color = [-1] * n
    sat = [0] * n
    uncolored = (1 << n) - 1
    ub = 0
    while uncolored:
        best = -1
        best_sat = -1
        best_deg = -1
        m = uncolored
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            s = sat[v].bit_count()
            if s > best_sat or (s == best_sat and deg[v] > best_deg):
                best = v
                best_sat = s
                best_deg = deg[v]
        v = best
        used = sat[v]
        c = 0
        while (used >> c) & 1:
            c += 1
        color[v] = c
        if c + 1 > ub:
            ub = c + 1
        bit = 1 << c
        a = adj[v]
        while a:
            b = a & -a
            u = b.bit_length() - 1
            if color[u] < 0:
                sat[u] |= bit
            a ^= b
        uncolored ^= 1 << v
    return ub


def _greedy_ub(adj, n, deg):
    """Greedy colouring in descending-degree order; returns colour count."""
    order = sorted(range(n), key=lambda v: (-deg[v], v))
    color = [-1] * n
    ub = 0
    for v in order:
        used = 0
        a = adj[v]
        while a:
            b = a & -a
            u = b.bit_length() - 1
            if color[u] >= 0:
                used |= 1 << color[u]
            a ^= b
        c = 0
        while (used >> c) & 1:
            c += 1
        color[v] = c
        if c + 1 > ub:
            ub = c + 1
    return ub


def _greedy_clique(adj, n, deg):
    """Lower bound: largest greedy clique found from several starts."""
    order = sorted(range(n), key=lambda v: (-deg[v], v))
    best = 1
    for start in order[:8]:
        clique = 1
        cand = adj[start]
        while cand:
            # pick candidate with max degree inside cand
            pick = -1
            pick_deg = -1
            c = cand
            while c:
                b = c & -c
                u = b.bit_length() - 1
                d = (adj[u] & cand).bit_count()
                if d > pick_deg:
                    pick_deg = d
                    pick = u
                c ^= b
            clique += 1
            cand &= adj[pick]
        if clique > best:
            best = clique
            if best >= n:
                break
    return best


def _k_colorable(adj, n, k, deg, neigh):
    """DSATUR branch-and-bound k-colourability test with forward checking.

    Vertices with exactly one colour left are forced (unit propagation)
    before any branching; a vertex with no colour left fails at once.
    Neighbour lists are built once per component by the caller.
    """
    color = [-1] * n
    sat = [0] * n
    # cnt[u][c]: coloured neighbours of u using colour c; sat[u] has bit c
    # exactly when cnt[u][c] > 0, so undo is O(1) per neighbour.
    cnt = [[0] * k for _ in range(n)]
    full_mask = (1 << k) - 1

    def _assign(v, c, used):
        """Assign colour c to v; update neighbours' saturation.

        Returns (changed, ok): every uncoloured neighbour whose cnt[c]
        was incremented (undo decrements each of them), and False when
        some neighbour just lost its last colour.
        """
        bit = 1 << c
        color[v] = c
        changed = []
        ok = True
        for u in neigh[v]:
            if color[u] < 0:
                if cnt[u][c] == 0:
                    sat[u] |= bit
                    if sat[u] == full_mask:
                        ok = False
                        cnt[u][c] += 1
                        changed.append(u)
                        break
                cnt[u][c] += 1
                changed.append(u)
        return changed, ok, used + (1 if c == used else 0)

    def _undo(v, c, changed):
        color[v] = -1
        bit = 1 << c
        for u in changed:
            cnt[u][c] -= 1
            if cnt[u][c] == 0:
                sat[u] &= ~bit

    def rec(uncolored, used):
        if not uncolored:
            return True
        # pick vertex: a forced one (one colour left) first, else max
        # saturation, tie max degree; a vertex with no colour left fails.
        best = -1
        best_sat = -1
        best_deg = -1
        forced = -1
        forced_c = -1
        m = uncolored
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            free = full_mask ^ sat[v]
            if not free:
                return False
            if free & (free - 1) == 0:
                forced = v
                forced_c = free.bit_length() - 1
                break
            s = sat[v].bit_count()
            if s > best_sat or (s == best_sat and deg[v] > best_deg):
                best = v
                best_sat = s
                best_deg = deg[v]
        if forced >= 0:
            changed, ok, used2 = _assign(forced, forced_c, used)
            if ok and rec(uncolored ^ (1 << forced), used2):
                return True
            _undo(forced, forced_c, changed)
            return False
        v = best
        forb = sat[v]
        limit = used + 1 if used + 1 < k else k
        for c in range(limit):
            if (forb >> c) & 1:
                continue
            changed, ok, used2 = _assign(v, c, used)
            if ok and rec(uncolored ^ (1 << v), used2):
                return True
            _undo(v, c, changed)
        return False

    return rec((1 << n) - 1, 0)


def _chi_component(adj, n):
    if n <= 1:
        return 1
    deg = [a.bit_count() for a in adj]
    if not any(deg):
        return 1
    if all(d == n - 1 for d in deg):
        return n
    ub = _greedy_ub(adj, n, deg)
    if ub <= 2:
        return ub
    ub2 = _greedy_ub_dsatur(adj, n, deg)
    if ub2 < ub:
        ub = ub2
    if ub <= 2:
        return ub
    lb = _greedy_clique(adj, n, deg)
    if lb >= ub:
        return ub
    neigh = []
    for v in range(n):
        lst = []
        a = adj[v]
        while a:
            b = a & -a
            lst.append(b.bit_length() - 1)
            a ^= b
        neigh.append(lst)
    for k in range(lb, ub):
        if _k_colorable(adj, n, k, deg, neigh):
            return k
    return ub


def chromatic_number(adj, n):
    best = 1
    for ladj, m in _components(adj, n):
        c = _chi_component(ladj, m)
        if c > best:
            best = c
    return best


def main():
    data, out_path = _read_batch()
    nums = list(map(int, data.split()))
    if not nums:
        answers = []
    else:
        t = nums[0]
        pos = 1
        answers = []
        for _ in range(t):
            n = nums[pos]
            m = nums[pos + 1]
            pos += 2
            adj = [0] * n
            for _ in range(m):
                u = nums[pos]
                v = nums[pos + 1]
                pos += 2
                adj[u] |= 1 << v
                adj[v] |= 1 << u
            answers.append(str(chromatic_number(adj, n)))
    out = ("\n".join(answers) + "\n").encode() if answers else b""
    if out_path is not None:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "wb") as f:
            f.write(out)
    else:
        sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()
