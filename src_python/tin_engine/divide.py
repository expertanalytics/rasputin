"""The node set of a catchment that follows the DEM's drainage, and its keep band.

:func:`node_set` takes the nodes inside a current outline and keeps those that
drain to the seed (the routing catchment), so no node inside drains out across
the outline but through a filled one-cell hole; nothing outside the current
outline is added. :func:`keep_band` gives the nodes near the set's boundary,
on both sides, that the outline's reduction must leave on their side.

Boolean grids and `accumulate`'s `flow_to` only: no file, path, polygon or
CRS. NumPy only.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

type Bool2 = npt.NDArray[np.bool_]

#: Neighbour offsets (row, col) whose pairs join 4- and 8-connected pieces.
_SIDES = ((0, 1), (1, 0))
_DIAGONALS = ((1, 1), (1, -1))
#: `flow_to`'s code for an outlet or NoData.
_OUTLET = 255


@dataclass(frozen=True, slots=True)
class NodeSet:
    """The node set (`mask`), and its counts: filled nodes draining out of it
    (`pinch_nodes`), nodes in it but not in the current outline (`moved_in`),
    nodes in the current outline but not in it (`moved_out`), and nodes of
    the current outline that drain to the seed but lie in another piece
    (`lost`)."""

    mask: Bool2
    pinch_nodes: int
    moved_in: int
    moved_out: int
    lost: int


def node_set(
    current: Bool2, catchment: Bool2, seed: Bool2, flow_to: npt.NDArray[np.uint8]
) -> NodeSet:
    """The 8-connected piece of `current` and `catchment` holding a `seed`
    node, its holes (out-nodes not 4-connected to the window's edge) filled.
    Every grid is rows x cols; `flow_to` is `accumulate`'s. A missing
    `current` is a `TypeError`; no seed node in both is a `ValueError`."""
    if not isinstance(current, np.ndarray):
        raise TypeError("node_set: the current outline's nodes are required")
    current = np.asarray(current, dtype=bool)
    both = current & np.asarray(catchment, dtype=bool)
    roots = _pieces(both, _SIDES + _DIAGONALS)
    held = np.unique(roots[both & np.asarray(seed, dtype=bool)])
    if held.size == 0:
        raise ValueError("no seed node lies inside the current outline")
    piece = both & np.isin(roots, held)
    # Holes: out-nodes in no 4-piece of the outside framed by one ring of out-nodes.
    outside = np.pad(~piece, 1, constant_values=True)
    out_roots = _pieces(outside, _SIDES)
    mask = ~(out_roots == out_roots[0, 0])[1:-1, 1:-1]
    filled = mask & ~both
    return NodeSet(
        mask=mask,
        pinch_nodes=int((filled & _leaves(mask, flow_to)).sum()),
        moved_in=int((mask & ~current).sum()),
        moved_out=int((current & ~mask).sum()),
        lost=int((both & ~mask).sum()),
    )


def keep_band(mask: Bool2, cells: int) -> Bool2:
    """The nodes within `cells` (8-connected steps) of a node on the other
    side of `mask`, in and out; nodes beyond the window count as out."""
    inside = np.pad(np.asarray(mask, dtype=bool), cells, constant_values=False)
    near_in, near_out = _grown(inside, cells), _grown(~inside, cells)
    band: Bool2 = (near_in & ~inside) | (near_out & inside)
    return band[cells : band.shape[0] - cells, cells : band.shape[1] - cells]


def band_cells(tolerance_m: float, cell_x_m: float, cell_y_m: float) -> int:
    """The keep band's width in cells: the tolerance over the smaller cell
    side, rounded up, plus one."""
    return math.ceil(tolerance_m / min(cell_x_m, cell_y_m)) + 1


def _grown(mask: Bool2, cells: int) -> Bool2:
    """`mask` dilated by `cells` 8-connected steps, the window's edge cut off."""
    out = mask.copy()
    for _ in range(cells):
        step = out.copy()
        step[1:] |= out[:-1]
        step[:-1] |= out[1:]
        wide = step.copy()
        wide[:, 1:] |= step[:, :-1]
        wide[:, :-1] |= step[:, 1:]
        out = wide
    return out


def _pieces(mask: Bool2, offsets: tuple[tuple[int, int], ...]) -> npt.NDArray[np.int64]:
    """Each node's piece of `mask`, joined over `offsets` (and their opposites),
    as the flat index of one node of it; -1 outside `mask`. Union-find over
    arrays: link every root to its smallest neighbouring root, then halve the
    paths until each node points at its root, until no pair differs."""
    rows, cols = mask.shape
    index = np.arange(rows * cols, dtype=np.int64).reshape(rows, cols)
    pairs = []
    for dr, dc in offsets:
        a = mask[: rows - dr, max(0, -dc) : cols - max(0, dc)]
        b = mask[dr:, max(0, dc) : cols - max(0, -dc)]
        ia = index[: rows - dr, max(0, -dc) : cols - max(0, dc)]
        ib = index[dr:, max(0, dc) : cols - max(0, -dc)]
        both = a & b
        pairs.append((ia[both], ib[both]))
    u = np.concatenate([p[0] for p in pairs]) if pairs else np.zeros(0, np.int64)
    v = np.concatenate([p[1] for p in pairs]) if pairs else np.zeros(0, np.int64)
    parent = index.ravel().copy()
    while True:
        ru, rv = parent[u], parent[v]
        differ = ru != rv
        if not differ.any():
            break
        u, v, ru, rv = u[differ], v[differ], ru[differ], rv[differ]
        np.minimum.at(parent, np.maximum(ru, rv), np.minimum(ru, rv))
        while True:
            up = parent[parent]
            if np.array_equal(up, parent):
                break
            parent = up
    return np.where(mask.ravel(), parent, -1).reshape(rows, cols)


def _leaves(mask: Bool2, flow_to: npt.NDArray[np.uint8]) -> Bool2:
    """The nodes whose `flow_to` leaves `mask`: to an out-node, past the
    window's edge, or an outlet."""
    rows, cols = mask.shape
    code = np.asarray(flow_to).astype(np.int64)
    r, c = np.indices((rows, cols))
    tr, tc = r + code // 3 - 1, c + code % 3 - 1
    inside = (code != _OUTLET) & (tr >= 0) & (tr < rows) & (tc >= 0) & (tc < cols)
    stays = np.zeros((rows, cols), dtype=bool)
    stays[inside] = mask[tr[inside], tc[inside]]
    return ~stays


__all__ = ["NodeSet", "band_cells", "keep_band", "node_set"]
