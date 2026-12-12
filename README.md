# Minimum Spanning Tree Blitz

Exact MST total weight for one graph file, in pure Python 3 standard library.

Reads the only file in `MAKEFUN_INPUT_DIR` (default `/input`), named
`<id>.in`, and writes the answer to `<id>.out` in `MAKEFUN_OUTPUT_DIR`
(default `/output`). Input is `n m` followed by `m` lines `u v w`
(undirected, 0-based, `0 <= w < 2^62`); output is the exact MST total
weight, or `-1` when the graph is not connected.

Approach: fast exact parsing via the standard library's C JSON scanner,
then filter-Kruskal — weight-sorted edge indices scanned in chunks with
an inlined union-find, dropping edges that fall inside one component
between chunks; very dense graphs use `heapq.nsmallest` chunks instead
of a full sort. See `main.py` for details.

License: MIT.
