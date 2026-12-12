"""Minimum spanning tree weight, exact, for one graph file.

Reads the only file in the input directory (MAKEFUN_INPUT_DIR or /input)
and writes the answer to the matching .out file in the output directory
(MAKEFUN_OUTPUT_DIR or /output). Input: "n m" then m lines "u v w",
undirected, 0-based, 0 <= w < 2^62. Output: the exact MST total weight
(it may pass 2^63), or -1 when the graph is not connected. One vertex
answers 0; loops never join a tree; repeated edges keep their cheapest.

Method: Kruskal with filtering. The clean decimal input is parsed by
turning spaces and newlines into commas and letting the standard
library's C JSON scanner produce the exact integers, which is markedly
faster than converting token by token. Edge indices are sorted by
weight with the built-in sort, then scanned in chunks with an inlined
union-find (path halving, union by size). Between chunks, edges whose
endpoints already share a component are dropped by a list-comprehension
filter, so shapes whose tree only completes near the heaviest edges
(a dense graph with one heavy vertex, a long chain, a disconnected
graph) do not pay a Python-level scan over every remaining edge.
Very dense graphs (m > 20n) skip the full sort: repeated
heapq.nsmallest chunks plus the same filter reach the tree sooner.
A vertex touched by no edge proves the graph disconnected at once.
"""

import heapq
import json
import os

_SEPARATORS = bytes.maketrans(b" \n", b",,")


def _columns(data):
    """Parse the whole input into (n, us, vs, ws) exact integer lists."""
    if len(data) < 4096:
        vals = list(map(int, data.split()))
    else:
        vals = json.loads(b"[" + data.translate(_SEPARATORS).rstrip(b",") + b"]")
    return vals[0], vals[2::3], vals[3::3], vals[4::3]


def _scan(chunk, us, vs, ws, parent, size, need, taken, total):
    """Run Kruskal's union-find over one weight-ordered chunk of edges.

    Returns (taken, total); taken == need means the tree is complete.
    Loops are harmless here: both endpoints find the same root.
    """
    for i in chunk:
        x = us[i]
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        y = vs[i]
        while parent[y] != y:
            parent[y] = parent[parent[y]]
            y = parent[y]
        if x != y:
            if size[x] < size[y]:
                x, y = y, x
            parent[y] = x
            size[x] += size[y]
            total += ws[i]
            taken += 1
            if taken == need:
                break
    return taken, total


def _filter(idx, us, vs, parent):
    """Drop edges already inside one component.

    Two parent hops are enough to prove two endpoints share a component
    (equal ancestors); edges not proven internal are kept, so the
    filter can only remove edges Kruskal would have rejected anyway.
    """
    p = parent
    return [i for i in idx if p[p[us[i]]] != p[p[vs[i]]]]


def _solve_sorted(n, us, vs, ws):
    """Filter-Kruskal over a fully weight-sorted edge index list."""
    idx = list(range(len(us)))
    idx.sort(key=ws.__getitem__)
    parent = list(range(n))
    size = [1] * n
    need = n - 1
    taken = 0
    total = 0
    pos = 0
    while pos < len(idx):
        end = min(len(idx), pos + max(4096, 2 * (n - taken)))
        taken, total = _scan(idx[pos:end], us, vs, ws, parent, size,
                             need, taken, total)
        if taken == need:
            return total
        pos = end
        if pos < len(idx) and len(idx) - pos > n - taken:
            # In-place slice assignment: the already-scanned prefix is
            # never copied again, only the surviving tail is rewritten.
            idx[pos:] = _filter(idx[pos:], us, vs, parent)
    return -1


def _solve_dense(n, us, vs, ws):
    """Filter-Kruskal by nsmallest chunks, for m far larger than n."""
    idx = list(range(len(us)))
    parent = list(range(n))
    size = [1] * n
    need = n - 1
    taken = 0
    total = 0
    getw = ws.__getitem__
    while idx:
        k = max(2048, 2 * (n - taken))
        if k >= len(idx):
            chunk = sorted(idx, key=getw)
            idx = []
        else:
            chunk = heapq.nsmallest(k, idx, key=getw)
            mark = bytearray(len(us))
            for i in chunk:
                mark[i] = 1
            idx = [i for i in idx if not mark[i]]
        taken, total = _scan(chunk, us, vs, ws, parent, size,
                             need, taken, total)
        if taken == need:
            return total
        if idx:
            idx = _filter(idx, us, vs, parent)
    return -1


def solve(data):
    """Return the MST total weight of the graph in bytes `data`, or -1."""
    sp = data.index(b" ")
    nl = data.index(b"\n")
    n = int(data[:sp])
    m = int(data[sp + 1:nl])
    if n == 1:
        return 0
    if m < n - 1:
        return -1
    n, us, vs, ws = _columns(data)
    if m > 20 * n:
        return _solve_dense(n, us, vs, ws)
    seen = set(us)
    seen.update(vs)
    if len(seen) < n:
        return -1
    return _solve_sorted(n, us, vs, ws)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    answer = solve(data)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write(str(answer) + "\n")


if __name__ == "__main__":
    main()
