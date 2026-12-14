#
# The MIT License
#
# Copyright 2017 Joao Felipe Pimentel

# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:

# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.

# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
#
"""Fast path of APTED for cost models whose costs are plain integers.

It computes what apted.py, single_path_functions.py and config.py compute
(the same distance, the same delta matrix, the same mapping), on other data
structures. apted.py uses it when ``Engine`` accepts the configuration, and
keeps the general code for everything else.

The identities it relies on
---------------------------

Costs: ``d[v]`` deletes node v of tree 1, ``i[w]`` inserts node w of tree 2,
``u[v][w]`` renames v to w; ``sd[v]`` and ``si[w]`` are the sums over a
subtree. The general code keeps ``delta[v][w]``, the distance between the
forests under v and under w. This module keeps the *saving* of the pair

    S[v][w] = sd[v] + si[w] - u[v][w] - delta[v][w]

which is what mapping v to w, and their subtrees as well as possible, saves
over deleting one subtree and inserting the other. Every forest distance of
the general code becomes a forest saving the same way, and each of its
recurrences ``min(up + delete, left + insert, corner + delta + rename)``
becomes ``max(up, left, corner + S)``: no cost is added in the inner loops,
a saving that is not positive never changes a maximum, and the rows and
columns without a positive saving drop out of a table without changing it
("live" rows and columns below). ``delta`` is rebuilt from S on demand.

Initially ``S[v][w] = d[v] + i[w] - u[v][w]``, the *credit* of the pair,
which is also what the general code's ``ted_init`` stores for the pairs
with a leaf. A single path function then adds, for each pair of inner
nodes it is responsible for, the saving between the forests under them.

The decomposition strategy of a pair of subtrees depends on their shapes
only, so it is computed once per pair of distinct shapes. What ``gted``
stores for a pair of subtrees depends on their shapes and on the costs of
their nodes only, so it is computed once per pair of distinct classes of
subtrees and copied for the others.

A bound on the distance
-----------------------

When no node costs 0 to delete or to insert, two forests whose numbers of
nodes differ by k are at least k times the cheapest of those costs apart.
The cells of a table whose forests differ by more than a bound allows can
then be left out (a "band" around the diagonal), as long as the distance
turns out to be within the bound: every cell on the way to it is. The
engine starts from a bound a little above what the distance cannot be
below, and when the distance it gets exceeds the bound it tries a larger
one (the distance it got is one that holds). Under a bound S is exact
only for the pairs within it, so ``delta`` is computed again without one
when it is asked for; the distance and the mapping never depend on the
rest, and the mapping checks that for each of its tables.

What it asks of the cost model
------------------------------

``valuecls`` is int; ``delete``, ``insert`` and ``rename`` return plain
non-negative ints and depend on their arguments only (each is called once
per node or per pair of nodes, before anything else, instead of when the
general code would); every node is truthy. Anything else raises
NotApplicable and the general code runs, as it does for a config whose
``fast_path`` is False. ``Config.cost_key`` is optional: with it,
``rename`` is called once per pair of distinct keys.

The module needs itertools.accumulate: apted.py keeps to the general code
on a Python where importing it fails.
"""
from __future__ import (absolute_import, division)

from bisect import bisect_left, bisect_right
from itertools import accumulate, compress, repeat
from operator import sub

# pylint: disable=invalid-name
# pylint: disable=too-many-locals
# pylint: disable=too-many-branches
# pylint: disable=too-many-statements
# pylint: disable=too-many-instance-attributes
# pylint: disable=too-many-arguments
# pylint: disable=too-few-public-methods
# pylint: disable=too-many-nested-blocks


# A table is filled only near its diagonal when a bound on the distance is
# known and the table is at least BAND_FACTOR times as long as the band is
# wide: a cell of the band costs about that many cells of a whole table.
BAND_FACTOR = 6
# The first bound allows this many insertions or deletions besides the
# difference of the sizes of the trees; each failed bound multiplies it.
BAND_SLACK = 4
BAND_GROWTH = 4


class NotApplicable(Exception):
    """The fast path does not cover this input: use the general code"""


class _Inexact(Exception):
    """A result may depend on what the bound left out: compute without it"""


class _Tree(object):
    """Arrays of one indexed tree, all by left-to-right preorder id"""

    def __init__(self, indexer, cost):
        infos = indexer.pre_ltr_info
        n = self.n = indexer.tree_size
        self.nodes = nodes = [info.node for info in infos]
        # The general code tests NodeInfo objects for truth, which asks the
        # user's node: with a falsy node it takes other branches.
        if not all(nodes):
            raise NotApplicable("falsy node")
        self.size = [info.size for info in infos]
        self.parent = [info.parent.pre_ltr for info in infos]
        # pylint: disable=protected-access
        self.children = children = [
            [child.pre_ltr for child in info._children] for info in infos
        ]
        self.first_child = [kids[0] if kids else -1 for kids in children]
        self.last_child = [kids[-1] if kids else -1 for kids in children]
        self.lld = [info.lld.pre_ltr for info in infos]
        self.lnl = [info.lnl.pre_ltr for info in infos]
        self.lnr = [info.lnr.pre_ltr for info in infos]
        self.rtl = [info.pre_rtl for info in infos]
        self.pre_of_rtl = [info.pre_ltr for info in indexer.pre_rtl_info]
        self.identity = list(range(n))

        # The two orders a side single path function walks a subtree in:
        # left-to-right postorder (left paths) and reversed preorder (right
        # paths). In both, a subtree is a run that ends at its root, and a
        # node of the main path of a subtree is at the position of its size.
        self.pos_l = pos_l = [info.post_ltr for info in infos]
        self.ord_l = [info.pre_ltr for info in indexer.post_ltr_info]
        self.pos_r = pos_r = list(range(n - 1, -1, -1))
        self.ord_r = list(range(n - 1, -1, -1))
        # Keyroots of each order, by position: the nodes that are not on the
        # main path of their parent.
        keyroots = [not info.type_l for info in infos]
        self.kr_l = sorted(compress(pos_l, keyroots))
        keyroots = [not info.type_r for info in infos]
        self.kr_r = sorted(compress(pos_r, keyroots))

        self.cost = costs = [cost(node) for node in nodes]
        if set(map(type, costs)) != {int} or min(costs) < 0:
            raise NotApplicable("cost that is not a non-negative int")
        self.sum_cost = sums = costs[:]
        parent = self.parent
        for node in range(n - 1, 0, -1):
            sums[parent[node]] += sums[node]
        # Shape of each subtree, as an id shared by the two trees, and what
        # the strategy needs of a shape
        self.shape = [0] * n
        self.infos = infos


def _scan(block, start, end):
    """Where the savings of a block of S are positive: per row, None for
    nowhere, the offsets of the columns from ``start``, or True for a row
    with too many to be worth listing. Returns None when no row has any."""
    count = end - start
    step = 16 if count >= 64 else 0
    limit = count >> 3
    found = False
    hits = []
    append = hits.append
    for row in block:
        values = row[start:end]
        if max(values) <= 0:
            append(None)
            continue
        found = True
        if step:
            sample = values[::step]
            if len([1 for value in sample if value > 0]) * 4 > len(sample):
                append(True)
                continue
        positive = [j for j, value in enumerate(values) if value > 0]
        append(positive if len(positive) <= limit or not step else True)
    return hits if found else None


def _dp_rows(srows, xk, xon, ys, yk, ykd, sparse):
    """Savings between the forests of two subtrees, row by row.

    The rows are the live nodes of a subtree of tree 1 and the columns the
    live nodes of a subtree of tree 2, both in the order of their side.
    ``srows`` are the rows of S of the former; ``xk`` gives, for each, the
    row of the table that precedes its subtree and ``xon`` whether it is on
    the main path; ``yk`` gives, for each column, the index of the column
    that precedes its subtree, and ``ykd`` the index of the column before
    it if it is on the main path, both -1 for none: every row ends with a
    0 that such an index reaches. ``sparse`` gives, for each row, the
    columns where its saving is positive, in order, or None to visit all.
    """
    cols = len(ys)
    rows = [[0] * (cols + 1)]
    for srow, before, on_path, hits in zip(srows, xk, xon, sparse):
        prev = rows[-1]
        if on_path:
            base, ks = prev, ykd
        else:
            base, ks = rows[before], yk
        if hits is None:
            cur = 0
            row = []
            append = row.append
            for y, k, up in zip(ys, ks, prev):
                value = base[k] + srow[y]
                if up > cur:
                    cur = up
                if value > cur:
                    cur = value
                append(cur)
            append(0)
        else:
            # A row is the one above it, raised from each column where a
            # pair of subtrees saves more up to the first that has as much
            row = prev
            for c in hits:
                value = base[ks[c]] + srow[ys[c]]
                if value > row[c]:
                    if row is prev:
                        row = prev[:]
                    stop = bisect_left(row, value, c + 1, cols)
                    if stop - c == 1:
                        row[c] = value
                    else:
                        row[c:stop] = [value] * (stop - c)
        rows.append(row)
    return rows


def _dp_cols(srows, xk, xkd, ys, yk, yon, sparse):
    """The table of _dp_rows, column by column: for a subtree of tree 2 with
    few live nodes against one of tree 1 with many. ``sparse`` gives, for
    each column, the rows where the saving is positive, or None."""
    count = len(srows)
    cols = [[0] * (count + 1)]
    for y, before, on_path, hits in zip(ys, yk, yon, sparse):
        prev = cols[-1]
        if on_path:
            base, ks = prev, xkd
        else:
            base, ks = cols[before], xk
        if hits is None:
            cur = 0
            col = []
            append = col.append
            for srow, k, left in zip(srows, ks, prev):
                value = base[k] + srow[y]
                if left > cur:
                    cur = left
                if value > cur:
                    cur = value
                append(cur)
            append(0)
        else:
            col = prev
            for r in hits:
                value = base[ks[r]] + srows[r][y]
                if value > col[r]:
                    if col is prev:
                        col = prev[:]
                    stop = bisect_left(col, value, r + 1, count)
                    if stop - r == 1:
                        col[r] = value
                    else:
                        col[r:stop] = [value] * (stop - r)
        cols.append(col)
    return cols


def _dp_band(srows, xq, xk, xon, ys, yq, yk, yon, width):
    """The table of _dp_rows near its diagonal only.

    ``xq`` and ``yq`` give how many nodes, live or not, the forest of each
    row and of each column has; a cell is filled when the two differ by at
    most ``width``. ``xk`` and ``yk`` count the live rows and the live
    columns that precede the subtree of each, and ``xon`` and ``yon`` tell
    which are on the main paths. Returns, per row from the empty one, the
    first column filled, the values, and a value for the columns after
    them; see _band_cell.

    A cell that is not filled reads as a saving that the forests certainly
    reach (0 to the left, the last value of the row to the right), so every
    value is at most the one of the whole table, and equal to it wherever
    the distance between the forests is within the bound the width comes
    from: its cheapest edit script goes through such cells only.
    """
    los, rows, tails = [0], [[]], [0]
    if not ys:
        return los, rows, tails
    last = yq[-1] + width
    plo, prev, ptail = 0, [], 0
    for srow, p, before, on_path in zip(srows, xq, xk, xon):
        if p > last:
            break
        lo = bisect_left(yq, p - width)
        hi = bisect_right(yq, p + width)
        # The row above, in the columns of this one
        ups = prev[lo - plo:hi - plo]
        if len(ups) < hi - lo:
            ups += [ptail] * (hi - lo - len(ups))
        row = []
        append = row.append
        cur = 0
        if on_path:
            # The same, one column to the left
            if lo > plo:
                diagonal = prev[lo - plo - 1:hi - plo - 1]
            else:
                diagonal = [0] + prev[:hi - plo - 1]
            if len(diagonal) < hi - lo:
                diagonal += [ptail] * (hi - lo - len(diagonal))
            for y, on, up, corner in zip(ys[lo:hi], yon[lo:hi], ups, diagonal):
                if up > cur:
                    cur = up
                value = srow[y] + corner if on else srow[y]
                if value > cur:
                    cur = value
                append(cur)
        else:
            base, btail = rows[before], tails[before]
            bcount = len(base)
            shift = los[before] + 1
            for y, k, up in zip(ys[lo:hi], yk[lo:hi], ups):
                if up > cur:
                    cur = up
                value = srow[y]
                k -= shift
                if k >= 0:
                    value += base[k] if k < bcount else btail
                if value > cur:
                    cur = value
                append(cur)
        if row:
            ptail = cur
        los.append(lo)
        rows.append(row)
        tails.append(ptail)
        plo, prev = lo, row
    return los, rows, tails


def _band_cell(table, row, column):
    """The value of a table of _dp_band"""
    los, rows, tails = table
    if row >= len(rows):
        return 0
    column -= los[row]
    if column < 0:
        return 0
    values = rows[row]
    return values[column] if column < len(values) else tails[row]


class Engine(object):
    """Computes distance, delta and mapping of an APTED object"""

    def __init__(self, apted):
        config = apted.config
        if not getattr(config, "fast_path", True):
            raise NotApplicable("turned off")
        if config.valuecls is not int:
            raise NotApplicable("valuecls")
        self.apted = apted
        self.t1 = t1 = _Tree(apted.it1, config.delete)
        self.t2 = t2 = _Tree(apted.it2, config.insert)
        self._credits(config.rename, getattr(config, "cost_key", None))
        self._classes()
        self._strategy(apted.it1.lchl < apted.it1.rchl)
        self.S = [row[:] for row in self.credit]
        self.memo = {}
        self.memo1 = {}
        self.max_size = max(t1.n, t2.n) + 1
        self.result = None
        # The bound on the distance that the tables are filled for, if any
        self.min_cost = min(min(t1.cost), min(t2.cost))
        # No distance is below these two: the nodes that one tree has more
        # than the other, and what is left of the costs of all the nodes
        # after the best credit of each node of either tree
        self.floor = max(
            self.min_cost * abs(t1.n - t2.n),
            t1.sum_cost[0] + t2.sum_cost[0] - self.most
        )
        self.slack = BAND_SLACK
        self.stale = False
        self._set_bound(
            self.floor + self.min_cost * self.slack if self.min_cost else None
        )

    def _set_bound(self, bound):
        """Fills the tables for distances up to ``bound`` only, or whole
        with None. Under a bound, the savings S keeps are exact for every
        pair of subtrees within it and never above the exact ones for the
        others, and so are the distances gted returns."""
        if bound is not None:
            width = bound // self.min_cost
            band_min = BAND_FACTOR * (2 * width + 1)
            if band_min > self.max_size:
                bound = None
        if bound is None:
            self.bound = self.width = None
            self.band_min = self.max_size + 1
        else:
            self.bound, self.width, self.band_min = bound, width, band_min

    def _restart(self, bound):
        """Prepares another run of gted, under another bound. What the last
        one stored for the pairs of subtrees that are both too small for a
        band is exact, and stays; gted clears the rest as it gets there."""
        size1, size2, exact = self.t1.size, self.t2.size, self.band_min
        self.memo = {
            key: known for key, known in self.memo.items()
            if size1[known[0]] < exact and size2[known[1]] < exact
        }
        self.stale = True
        self.result = None
        self._set_bound(bound)

    # ------------------------------------------------------------------
    # Costs
    # ------------------------------------------------------------------

    def _credits(self, rename, cost_key):
        """Calls rename once per pair of nodes, or once per pair of the
        values Config.cost_key gives them, and keeps the credit rows

        credit[v][w] = d[v] + i[w] - u[v][w]. Equal rows are stored once.
        """
        t1, t2 = self.t1, self.t2
        n2, ins = t2.n, t2.cost
        # The nodes of tree 2 that stand for the others, and the one that
        # stands for each
        nodes2, expand = t2.nodes, None
        if cost_key is not None:
            seen = {}
            column = [
                seen.setdefault(index if key is None else (key,), len(seen))
                for index, key in enumerate(map(cost_key, nodes2))
            ]
            if len(seen) < n2:
                first = {}
                for index, col in enumerate(column):
                    first.setdefault(col, index)
                nodes2 = [nodes2[first[col]] for col in range(len(seen))]
                expand = column
        count2 = len(nodes2)
        distinct = {}
        known = {}
        rows = []
        self.row_id = row_id = []
        bases = {}
        for position, (node, cost) in enumerate(zip(t1.nodes, t1.cost)):
            if cost_key is not None:
                key = cost_key(node)
                if key is not None:
                    index = known.get((key, cost))
                    if index is not None:
                        row_id.append(index)
                        continue
            costs = tuple(map(rename, repeat(node, count2), nodes2))
            key2 = (cost, costs)
            index = distinct.get(key2)
            # Equal tuples may hold values of other types (True == 1)
            if set(map(type, costs)) != {int}:
                raise NotApplicable("rename cost that is not an int")
            if index is None:
                if min(costs) < 0:
                    raise NotApplicable("negative rename cost")
                base = bases.get(cost)
                if base is None:
                    base = bases[cost] = [cost + other for other in ins]
                index = distinct[key2] = len(rows)
                if expand is not None:
                    costs = map(costs.__getitem__, expand)
                rows.append(list(map(sub, base, costs)))
            if cost_key is not None and key is not None:
                known[(key, cost)] = index
            row_id.append(index)
        self.credit_rows = rows
        self.credit = [rows[index] for index in row_id]
        # What the pair keeps of the costs of its two subtrees besides the
        # credit: delta[v][w] = off1[v] + off2[w] + credit[v][w] - S[v][w]
        self.off1 = [total - cost for total, cost in zip(t1.sum_cost, t1.cost)]
        self.off2 = [total - cost for total, cost in zip(t2.sum_cost, t2.cost)]

    def _classes(self):
        """Numbers the distinct subtrees of each tree, and their shapes

        Two nodes of tree 1 are interchangeable when they cost the same to
        delete and to rename into each node of tree 2 (the same credit row);
        two nodes of tree 2, when they cost the same to insert and every
        node of tree 1 costs the same to rename into either (the same
        column of the credit rows). Two subtrees are of the same class when
        their roots are interchangeable and their children are, in order,
        of the same classes.
        """
        t1, t2 = self.t1, self.t2
        columns = {}
        key2 = [
            columns.setdefault(column, len(columns))
            for column in zip(t2.cost, *self.credit_rows)
        ]
        # The most that the pairs of any mapping can save: each node is in
        # one pair at most, with its best credit at most
        best = [max(0, max(row)) for row in self.credit_rows]
        most = sum([best[index] for index in self.row_id])
        best = [0] * len(columns)
        for column, index in columns.items():
            best[index] = max(0, max(column[1:]))
        self.most = min(most, sum([best[index] for index in key2]))
        shapes = {}
        self.shape_nodes = shape_nodes = []
        for tree, keys in ((t1, self.row_id), (t2, key2)):
            classes = {}
            tree.cls = cls = [0] * tree.n
            shape = tree.shape
            children = tree.children
            for node in range(tree.n - 1, -1, -1):
                kids = children[node]
                cls[node] = classes.setdefault(
                    (keys[node],) + tuple([cls[kid] for kid in kids]),
                    len(classes)
                )
                key = tuple([shape[kid] for kid in kids])
                index = shapes.get(key)
                if index is None:
                    index = shapes[key] = len(shape_nodes)
                    shape_nodes.append((tree, node))
                shape[node] = index

    # ------------------------------------------------------------------
    # Strategy
    # ------------------------------------------------------------------

    def _strategy(self, left):
        """Optimal strategy of [2, Algorithm 1] per pair of shapes

        The general code fills one cell per pair of nodes; the cost of a
        pair, and the path chosen for it, depend on the two shapes only.
        ``left`` selects the variant: compute_opt_strategy_post_l or _r.
        The paths are kept as (choice, offset of the leaf from the root).
        """
        t1, t2 = self.t1, self.t2
        shapes = []
        for tree, node in self.shape_nodes:
            info = tree.infos[node]
            kids = tree.children[node]
            last = len(kids) - 1
            shapes.append((
                info.size, info.kr_sum, info.rev_kr_sum, int(info.desc_sum),
                [
                    (tree.shape[kid], kid - node, index == 0, index == last)
                    for index, kid in enumerate(kids)
                ]
            ))
        ids1 = sorted(set(t1.shape))
        ids2 = sorted(set(t2.shape))
        index1 = {shape: i for i, shape in enumerate(ids1)}
        index2 = {shape: i for i, shape in enumerate(ids2)}
        t1.shape_index = [index1[shape] for shape in t1.shape]
        t2.shape_index = [index2[shape] for shape in t2.shape]
        count2 = len(ids2)
        # Per shape of tree 1, a row over the shapes of tree 2
        mins, lefts, rights, inners, paths = [], [], [], [], []
        self.choice = choices = []
        self.choice_path = choice_paths = []
        shapes2 = []
        for shape in ids2:
            size, kr_sum, rev_kr_sum, desc_sum, kids = shapes[shape]
            kids = [
                (index2[kid], offset, first, is_last)
                for kid, offset, first, is_last in kids
            ]
            if not left:
                kids.reverse()
            shapes2.append((size, kr_sum, rev_kr_sum, desc_sum, kids))

        for shape in ids1:
            size_v, kr_sum_v, rev_kr_sum_v, desc_sum_v, kids = shapes[shape]
            # Costs accumulated from the children of v, per w
            if not kids:
                cost_l = [0] * count2
                cost_r = cost_l
                cost_i = cost_l
                path = cost_l
            else:
                cost_l = [0] * count2
                cost_r = [0] * count2
                cost_i = [0] * count2
                path = [None] * count2
                if not left:
                    kids = kids[::-1]
                for kid, offset, first, is_last in kids:
                    kid = index1[kid]
                    kid_min, kid_l, kid_r = mins[kid], lefts[kid], rights[kid]
                    kid_i, kid_path = inners[kid], paths[kid]
                    for w in range(count2):
                        min_cost = kid_min[w]
                        tmp_cost = kid_i[w] - min_cost
                        if tmp_cost < cost_i[w]:
                            cost_i[w] = tmp_cost
                            below = kid_path[w]
                            path[w] = None if below is None else offset + below
                        if left:
                            cost_r[w] += min_cost
                            if is_last:
                                cost_i[w] += cost_r[w]
                                cost_r[w] += kid_r[w] - min_cost
                            if first:
                                cost_l[w] += kid_l[w]
                            else:
                                cost_l[w] += min_cost
                        else:
                            cost_l[w] += min_cost
                            if first:
                                cost_i[w] += cost_l[w]
                                cost_l[w] += kid_l[w] - min_cost
                            if is_last:
                                cost_r[w] += kid_r[w]
                            else:
                                cost_r[w] += min_cost
            # Costs accumulated from the children of w, for this v
            row_min = [0] * count2
            row_choice = [0] * count2
            row_path = [0] * count2
            w_l = [0] * count2
            w_r = [0] * count2
            w_i = [0] * count2
            w_path = [0] * count2
            for w, shape2 in enumerate(shapes2):
                size_w, kr_sum_w, rev_kr_sum_w, desc_sum_w, kids = shape2
                if kids:
                    acc_l = acc_r = acc_i = 0
                    acc_path = None
                    for kid, offset, first, is_last in kids:
                        min_cost = row_min[kid]
                        tmp_cost = w_i[kid] - min_cost
                        if tmp_cost < acc_i:
                            acc_i = tmp_cost
                            below = w_path[kid]
                            acc_path = None if below is None else offset + below
                        if left:
                            acc_r += min_cost
                            if is_last:
                                acc_i += acc_r
                                acc_r += w_r[kid] - min_cost
                            if first:
                                acc_l += w_l[kid]
                            else:
                                acc_l += min_cost
                        else:
                            acc_l += min_cost
                            if first:
                                acc_i += acc_l
                                acc_l += w_l[kid] - min_cost
                            if is_last:
                                acc_r += w_r[kid]
                            else:
                                acc_r += min_cost
                    w_l[w], w_r[w], w_i[w], w_path[w] = (
                        acc_l, acc_r, acc_i, acc_path
                    )
                if size_v <= 1 or size_w <= 1:
                    row_min[w] = max(size_v, size_w)
                    continue
                best = size_v * kr_sum_w + cost_l[w]
                choice = 1
                cost = size_v * rev_kr_sum_w + cost_r[w]
                if cost < best:
                    best, choice = cost, 2
                cost = size_v * desc_sum_w + cost_i[w]
                if cost < best:
                    best, choice = cost, 3
                cost = size_w * kr_sum_v + w_l[w]
                if cost < best:
                    best, choice = cost, 4
                cost = size_w * rev_kr_sum_v + w_r[w]
                if cost < best:
                    best, choice = cost, 5
                cost = size_w * desc_sum_v + w_i[w]
                if cost < best:
                    best, choice = cost, 6
                row_min[w] = best
                row_choice[w] = choice
                if choice == 3:
                    row_path[w] = path[w]
                elif choice == 6:
                    row_path[w] = w_path[w]
                if row_path[w] is None:
                    # The general code would read a path that no child set
                    raise NotApplicable("inner path that no child set")
            mins.append(row_min)
            lefts.append(cost_l)
            rights.append(cost_r)
            inners.append(cost_i)
            paths.append(path)
            choices.append(row_choice)
            choice_paths.append(row_path)

    # ------------------------------------------------------------------
    # GTED
    # ------------------------------------------------------------------

    def run(self):
        """Returns the tree edit distance"""
        if self.result is None:
            result = self.gted(0, 0)
            while self.bound is not None and result > self.bound:
                # The distance is at most ``result``, which is then a bound
                # that holds; a smaller one is tried first while the gap is
                # large, since a wider band costs more
                self.slack = max(self.slack * BAND_GROWTH, self.slack + 1)
                self._restart(
                    min(result, self.floor + self.min_cost * self.slack)
                )
                result = self.gted(0, 0)
            self.result = result
        return self.result

    def exact(self):
        """Makes S hold the savings of the general code for every pair"""
        self.run()
        if self.bound is not None:
            self._restart(None)
            self.result = self.gted(0, 0)

    def gted(self, v, w):
        """Stores the savings of every pair of nodes under v and w, and
        returns the distance between the two subtrees [1, Section 3.4]"""
        t1, t2 = self.t1, self.t2
        size_v, size_w = t1.size[v], t2.size[w]
        key = (t1.cls[v], t2.cls[w])
        if size_v == 1 or size_w == 1:
            result = self.memo1.get(key)
            if result is None:
                result = self.memo1[key] = self.spf1(v, w)
            # As the general code does: the distance of the trees, in the
            # place of the distance of the forests under their roots
            self.S[v][w] = (
                self.off1[v] + self.off2[w] + self.credit[v][w] - result
            )
            return result

        known = self.memo.get(key)
        if known is not None:
            v0, w0, result = known
            if v0 != v or w0 != w:
                S = self.S
                for target, source in zip(S[v:v + size_v], S[v0:v0 + size_v]):
                    target[w:w + size_w] = source[w0:w0 + size_w]
            return result

        index1, index2 = t1.shape_index[v], t2.shape_index[w]
        choice = self.choice[index1][index2]
        offset = self.choice_path[index1][index2]
        gted = self.gted
        if choice <= 3:
            if choice == 1:
                leaf = t1.lld[v]
            elif choice == 2:
                leaf = v + size_v - 1
            else:
                leaf = v + offset
            parent, children = t1.parent, t1.children
            if self.stale:
                # What an earlier run stored for the nodes of the path
                S, credit = self.S, self.credit
                end = w + size_w
                last = leaf
                while True:
                    S[last][w:end] = credit[last][w:end]
                    if last == v:
                        break
                    last = parent[last]
            last = leaf
            while last != v:
                node = parent[last]
                for child in children[node]:
                    if child != last:
                        gted(child, w)
                last = node
            if choice == 1:
                saving = self.spf_side(v, w, True, True)
            elif leaf == v + size_v - 1:
                saving = self.spf_side(v, w, True, False)
            else:
                saving = self.spf_inner(v, w, leaf, False)
        else:
            if choice == 4:
                leaf = t2.lld[w]
            elif choice == 5:
                leaf = w + size_w - 1
            else:
                leaf = w + offset
            parent, children = t2.parent, t2.children
            if self.stale:
                path = []
                last = leaf
                while True:
                    path.append(last)
                    if last == w:
                        break
                    last = parent[last]
                end = v + size_v
                for row, credits in zip(self.S[v:end], self.credit[v:end]):
                    for node in path:
                        row[node] = credits[node]
            cls2, size2 = t2.cls, t2.size
            last = leaf
            while last != w:
                node = parent[last]
                kids = children[node]
                count = len(kids)
                i = 0
                while i < count:
                    child = kids[i]
                    i += 1
                    if child == last:
                        continue
                    gted(v, child)
                    size = size2[child]
                    if size == 1:
                        continue
                    # The siblings that follow with an equal subtree get
                    # what was stored for this one: their columns come
                    # next, so each row takes them in one assignment
                    j = i
                    while (j < count and kids[j] != last and
                           cls2[kids[j]] == cls2[child]):
                        j += 1
                    if j > i:
                        stop = child + size
                        end = stop + (j - i) * size
                        for row in self.S[v:v + size_v]:
                            row[stop:end] = row[child:stop] * (j - i)
                        i = j
                last = node
            if choice == 4:
                saving = self.spf_side(v, w, False, True)
            elif leaf == w + size_w - 1:
                saving = self.spf_side(v, w, False, False)
            else:
                saving = self.spf_inner(w, v, leaf, True)
        result = t1.sum_cost[v] + t2.sum_cost[w] - saving
        self.memo[key] = (v, w, result)
        return result

    def spf1(self, v, w):
        """Distance when one of the subtrees is a single node
        [2, Section 6.1, Algorithm 2], as single_path_functions.spf1"""
        t1, t2 = self.t1, self.t2
        size_v, size_w = t1.size[v], t2.size[w]
        delete, insert = t1.cost[v], t2.cost[w]
        if size_v == 1 and size_w == 1:
            rename = delete + insert - self.credit[v][w]
            return min(rename, delete + insert)
        if size_v == 1:
            # min over x under w of rename(v, x) - insert(x)
            cost = t2.sum_cost[w]
            best = delete - max(self.credit[v][w:w + size_w])
            return min(min(cost, best) + cost, cost + delete)
        cost = t1.sum_cost[v]
        best = insert - max([row[w] for row in self.credit[v:v + size_v]])
        return min(min(cost, best) + cost, cost + insert)

    # ------------------------------------------------------------------
    # Single path functions for left and right paths
    # ------------------------------------------------------------------

    def _live(self, v, w, block=None):
        """Which nodes under v and under w have a positive saving with some
        node of the other subtree, and where: the result of _scan, a flag
        per node under v and one per node under w. The latter is None when
        some row has too many to list: all are taken as live then, which
        costs nothing but the work that the dead ones would save. Returns
        None when no saving is positive."""
        size_w = self.t2.size[w]
        if block is None:
            block = self.S[v:v + self.t1.size[v]]
        hits = _scan(block, w, w + size_w)
        if hits is None:
            return None
        xflags = [hit is not None for hit in hits]
        if True in hits:
            return hits, xflags, None
        yflags = bytearray(size_w)
        for j in set().union(*compress(hits, xflags)):
            yflags[j] = 1
        return hits, xflags, yflags

    def _row_hits(self, hits, xs, v, ys, w, yflags, left):
        """For each live row, the live columns where it has a positive
        saving, by their index among the live columns and in their order,
        or None for a row with too many to list"""
        if yflags is not None:
            index = dict(zip([y - w for y in ys], range(len(ys))))
        elif left:
            pos, count = self.t2.pos_l, self.t2.size[w]
            base = pos[w] - count + 1
            index = [p - base for p in pos[w:w + count]]
        else:
            index = range(self.t2.size[w] - 1, -1, -1)
        result = []
        for x in xs:
            found = hits[x - v]
            if found is True:
                result.append(None)
                continue
            found = [index[j] for j in found]
            if left:
                found.sort()
            else:
                found.reverse()
            result.append(found)
        return result

    @staticmethod
    def _order(tree, root, left, flags):
        """The live nodes under root in the order of the side, their
        positions in the subtree (from 1), how many live nodes precede the
        subtree of each, and how many live nodes there are up to each
        position"""
        size = tree.size
        count = size[root]
        if left:
            pos = tree.pos_l
            base = pos[root] - count
            nodes = tree.ord_l[base + 1:base + count + 1]
            if flags is not None:
                flags = [flags[node - root] > 0 for node in nodes]
        else:
            pos = tree.pos_r
            base = pos[root] - count
            nodes = tree.ord_r[base + 1:base + count + 1]
            if flags is not None:
                flags = [flag > 0 for flag in reversed(flags)]
        if flags is None:
            counts = range(count + 1)
        else:
            counts = [0]
            counts.extend(accumulate(flags))
            nodes = list(compress(nodes, flags))
        positions = [pos[node] - base for node in nodes]
        sizes = [size[node] for node in nodes]
        before = [counts[p - s] for p, s in zip(positions, sizes)]
        return nodes, positions, sizes, before, counts

    @staticmethod
    def _keyroots(tree, root, left):
        """The keyroots under root, each after the ones under it, with the
        position of each in the subtree"""
        if left:
            pos, order, keyroots = tree.pos_l, tree.ord_l, tree.kr_l
        else:
            pos, order, keyroots = tree.pos_r, tree.ord_r, tree.kr_r
        top = pos[root]
        base = top - tree.size[root]
        positions = keyroots[bisect_right(keyroots, base):
                             bisect_right(keyroots, top)]
        result = [(order[p], p - base) for p in positions]
        if not result or result[-1][0] != root:
            result.append((root, top - base))
        return result

    def spf_side(self, v, w, in1, left):
        """Single path function for a left or a right path, which is in the
        subtree of v (tree 1) when in1, of w (tree 2) otherwise
        [1, Sections 3.3, 3.4, 3.5]. Returns the saving between v and w.

        As Zhang and Shasha's algorithm: one table between the subtree that
        holds the path and each keyroot of the other. The table of a pair
        gives the saving between the forests under each node of one main
        path and each node of the other, which are added to S.
        """
        t1, t2, S = self.t1, self.t2, self.S
        size1, size2 = t1.size, t2.size
        width, band_min = self.width, self.band_min
        if (size1[v] if in1 else size2[w]) >= band_min:
            # Every table of this call is filled near its diagonal only:
            # which nodes are live is not worth finding out
            hits = xflags = yflags = None
        else:
            live = self._live(v, w)
            if live is None:
                return 0
            hits, xflags, yflags = live
        xs, xpos, xsizes, xbefore, xcounts = self._order(t1, v, left, xflags)
        ys, ypos, ysizes, ybefore, ycounts = self._order(t2, w, left, yflags)
        main1 = t1.first_child if left else t1.last_child
        main2 = t2.first_child if left else t2.last_child
        rows, cols = len(xs), len(ys)
        if hits is None:
            row_hits = [None] * rows
        else:
            row_hits = self._row_hits(hits, xs, v, ys, w, yflags, left)
        top = 0
        if in1:
            # The rows are the same for every keyroot of w
            srows = [S[x] for x in xs]
            xon = [p == s for p, s in zip(xpos, xsizes)]
            xk = [before - 1 for before in xbefore]
            xkd = [r - 1 if on else -1 for r, on in enumerate(xon)]
            xmain = []
            x = v
            while x >= 0:
                xmain.append((x, xcounts[size1[x] - 1]))
                x = main1[x]
            # The sizes of the nodes of the main path, negated to ascend
            xmain_sizes = [-size1[x] for x, _ in xmain]
            # The live rows where each live column has a positive saving
            if yflags is None:
                col_hits = [None] * cols
            else:
                col_hits = [[] for _ in range(cols)]
                for r, found in enumerate(row_hits):
                    for c in found:
                        col_hits[c].append(r)
                limit = rows >> 3
                col_hits = [
                    found if len(found) <= limit else None
                    for found in col_hits
                ]
            for root, position in self._keyroots(t2, w, left):
                start = position - size2[root]
                low, high = ycounts[start], ycounts[position]
                count = high - low
                if not count:
                    continue
                yon = [
                    p - start == s
                    for p, s in zip(ypos[low:high], ysizes[low:high])
                ]
                if size1[v] >= band_min or size2[root] >= band_min:
                    table = _dp_band(
                        srows, xpos, xbefore, xon, ys[low:high],
                        [p - start for p in ypos[low:high]],
                        [before - low for before in ybefore[low:high]],
                        yon, width
                    )
                    top = _band_cell(table, rows, count - 1)
                    y = root
                    while y >= 0:
                        size = size2[y]
                        before = ycounts[start + size - 1] - low
                        if not before:
                            break
                        for x, k in xmain[
                                bisect_left(xmain_sizes, -size - width):
                                bisect_right(xmain_sizes, width - size)]:
                            value = _band_cell(table, k, before - 1)
                            if value > 0:
                                S[x][y] += value
                        y = main2[y]
                elif count > 4 * rows:
                    low1 = low + 1
                    limit = count >> 3
                    sparse = []
                    for found in row_hits:
                        if found is not None:
                            found = found[bisect_left(found, low):
                                          bisect_left(found, high)]
                            found = (
                                [c - low for c in found]
                                if len(found) <= limit else None
                            )
                        sparse.append(found)
                    table = _dp_rows(
                        srows, xbefore, xon, ys[low:high],
                        [before - low1 for before in ybefore[low:high]],
                        [c - 1 if on else -1 for c, on in enumerate(yon)],
                        sparse
                    )
                    top = table[-1][count - 1]
                    if top > 0:
                        ymain = []
                        y = root
                        while y >= 0:
                            before = ycounts[start + size2[y] - 1] - low
                            if not before:
                                break
                            ymain.append((y, before - 1))
                            y = main2[y]
                        for x, before in xmain:
                            row = table[before]
                            if row[count - 1] <= 0:
                                break
                            srow = S[x]
                            for y, k in ymain:
                                value = row[k]
                                if value <= 0:
                                    break
                                srow[y] += value
                else:
                    table = _dp_cols(
                        srows, xk, xkd, ys[low:high],
                        [before - low for before in ybefore[low:high]], yon,
                        col_hits[low:high]
                    )
                    top = table[-1][rows - 1]
                    if top > 0:
                        y = root
                        while y >= 0:
                            col = table[ycounts[start + size2[y] - 1] - low]
                            if col[rows - 1] <= 0:
                                break
                            for x, before in xmain:
                                if not before:
                                    break
                                value = col[before - 1]
                                if value <= 0:
                                    break
                                S[x][y] += value
                            y = main2[y]
        else:
            # The columns are the same for every keyroot of v
            yon = [p == s for p, s in zip(ypos, ysizes)]
            yk = [before - 1 for before in ybefore]
            ykd = [c - 1 if on else -1 for c, on in enumerate(yon)]
            ymain = []
            y = w
            while y >= 0:
                ymain.append((y, ycounts[size2[y] - 1]))
                y = main2[y]
            ymain_sizes = [-size2[y] for y, _ in ymain]
            limit = cols >> 3
            row_hits = [
                found if found is not None and len(found) <= limit else None
                for found in row_hits
            ]
            for root, position in self._keyroots(t1, v, left):
                start = position - size1[root]
                low, high = xcounts[start], xcounts[position]
                count = high - low
                if not count:
                    continue
                srows = [S[x] for x in xs[low:high]]
                xon = [
                    p - start == s
                    for p, s in zip(xpos[low:high], xsizes[low:high])
                ]
                if size2[w] >= band_min or size1[root] >= band_min:
                    table = _dp_band(
                        srows, [p - start for p in xpos[low:high]],
                        [before - low for before in xbefore[low:high]],
                        xon, ys, ypos, ybefore, yon, width
                    )
                    top = _band_cell(table, count, cols - 1)
                    x = root
                    while x >= 0:
                        size = size1[x]
                        before = xcounts[start + size - 1] - low
                        if not before:
                            break
                        srow = S[x]
                        for y, k in ymain[
                                bisect_left(ymain_sizes, -size - width):
                                bisect_right(ymain_sizes, width - size)]:
                            value = _band_cell(table, before, k - 1)
                            if value > 0:
                                srow[y] += value
                        x = main1[x]
                elif count <= 4 * cols:
                    table = _dp_rows(
                        srows, [before - low for before in xbefore[low:high]],
                        xon, ys, yk, ykd, row_hits[low:high]
                    )
                    top = table[-1][cols - 1]
                    if top > 0:
                        x = root
                        while x >= 0:
                            row = table[xcounts[start + size1[x] - 1] - low]
                            if row[cols - 1] <= 0:
                                break
                            srow = S[x]
                            for y, before in ymain:
                                if not before:
                                    break
                                value = row[before - 1]
                                if value <= 0:
                                    break
                                srow[y] += value
                            x = main1[x]
                else:
                    low1 = low + 1
                    table = _dp_cols(
                        srows, [before - low1 for before in xbefore[low:high]],
                        [r - 1 if on else -1 for r, on in enumerate(xon)],
                        ys, ybefore, yon, repeat(None)
                    )
                    top = table[-1][count - 1]
                    if top > 0:
                        xmain = []
                        x = root
                        while x >= 0:
                            before = xcounts[start + size1[x] - 1] - low
                            if not before:
                                break
                            xmain.append((x, before - 1))
                            x = main1[x]
                        for y, before in ymain:
                            col = table[before]
                            if col[count - 1] <= 0:
                                break
                            for x, k in xmain:
                                value = col[k]
                                if value <= 0:
                                    break
                                S[x][y] += value
        return top

    # ------------------------------------------------------------------
    # Single path function for inner paths
    # ------------------------------------------------------------------

    def spf_inner(self, f0, g0, leaf, swapped):
        """Single path function spfA [1, Sections 7 and 8], for the path
        that ends at ``leaf`` in the subtree of f0, against the subtree of
        g0. f0 is of tree 2 when swapped. Returns the saving between them.

        It follows SinglePathFunction.spf_a statement by statement, with
        the same arrays and the same indexes, on savings: where the general
        code takes the cost of a whole forest, the saving is 0.
        """
        if swapped:
            tf, tg = self.t2, self.t1
            live = self._live(g0, f0)
        else:
            tf, tg = self.t1, self.t2
            live = self._live(f0, g0)
        if live is None:
            return 0
        S, credit = self.S, self.credit
        size_f, size_g = tf.size, tg.size
        count_f, count_g = size_f[f0], size_g[g0]
        rtl_f, rtl_g = tf.rtl, tg.rtl
        parent_f, parent_g = tf.parent, tg.parent
        max_size = self.max_size
        s = [[0] * (count_g + 1) for _ in range(count_f + 1)]
        t = [[0] * (count_g + 1) for _ in range(count_g + 1)]
        q = [0] * max_size
        loff2, roff2 = g0, rtl_g[g0]
        result = 0

        v = -1
        vparent = leaf
        while True:
            vp_ltr, vp_rtl = vparent, rtl_f[vparent]
            if v >= 0:
                v_ltr, v_rtl = v, rtl_f[v]
                left_part = v_ltr - vp_ltr > 1
                right_part = v_rtl - vp_rtl > 1
            else:
                v_ltr = v_rtl = -1
                left_part = right_part = False
            passes = []
            if left_part:
                # Nodes to the left of the path. When there are nodes to
                # the right too, what this pass would store in delta is
                # stored again by the next one: only the latter is kept.
                passes.append((
                    True, v_ltr - 1, vp_ltr + int(right_part), v_rtl,
                    -1 if right_part else vp_rtl, left_part, not right_part
                ))
            if right_part or not left_part:
                # Nodes to the right of the path, and the path node
                if v >= 0:
                    passes.append((
                        False, v_rtl - 1, vp_rtl, vp_ltr + 1, vp_ltr,
                        right_part, True
                    ))
                else:
                    passes.append((
                        False, vp_rtl, vp_rtl, vp_ltr, vp_ltr,
                        right_part, True
                    ))
            vp_parent = parent_f[vparent]
            only_child = vp_parent >= 0 and len(tf.children[vp_parent]) == 1
            for (left, af_first, af_last, bf_first, bf_last, a_part,
                 store) in passes:
                # Loop B
                if left:
                    a2pre_f, pre2b_f = tf.identity, rtl_f
                    b2pre_g, pre2a_g, a2pre_g = (
                        tg.pre_of_rtl, tg.identity, tg.identity
                    )
                    lna, amost, bmost = tg.lnl, tg.first_child, tg.last_child
                    off1, doff2 = vp_ltr, loff2
                    current2_atb, bg_last = g0, rtl_g[g0]
                    v_atb = v_ltr
                else:
                    a2pre_f, pre2b_f = tf.pre_of_rtl, tf.identity
                    b2pre_g, pre2a_g, a2pre_g = (
                        tg.identity, rtl_g, tg.pre_of_rtl
                    )
                    lna, amost, bmost = tg.lnr, tg.last_child, tg.first_child
                    off1, doff2 = vp_rtl, roff2
                    current2_atb, bg_last = rtl_g[g0], g0
                    v_atb = v_rtl
                fn = [-1] * max_size
                ft = [-1] * max_size
                finish_inner = pre2a_g[amost[g0]]
                af_range = range(af_first, af_last - 1, -1)
                s_last = s[af_last - off1]
                for bg in range(bg_last + count_g - 1, bg_last - 1, -1):
                    g = b2pre_g[bg]
                    bg_atb = pre2a_g[g]
                    leaf_g = lna[g]
                    bg_ln = pre2a_g[leaf_g] if leaf_g >= 0 else -1
                    index = bg_ln if bg_ln >= current2_atb else -1
                    fn[bg_atb], fn[index] = fn[index], bg_atb
                    ft[bg_atb] = bg_ln
                    if fn[bg_atb] > -1:
                        ft[fn[bg_atb]] = bg_atb
                    finish = current2_atb if g == g0 else finish_inner
                    ags = [bg_atb]
                    current = ft[bg_atb]
                    while current >= finish:
                        ags.append(current)
                        current = ft[current]
                    gs = [a2pre_g[ag] for ag in ags]
                    single = size_g[g] == 1

                    # Loop C
                    bf = bf_first
                    for af in af_range:
                        f = a2pre_f[af]
                        if af == af_last:
                            bf = bf_last
                        f_size = size_f[f]
                        distance = v_atb - af
                        sp1source = 2 if distance == 1 else 1
                        sp3source = 1
                        if pre2b_f[f] == bf:
                            if f_size == 1:
                                sp1source = 3
                            sp3source = 2
                        elif distance == f_size:
                            sp3source = 3
                        sp1_s = s[af + 1 - off1]
                        swrite = s[af - off1]
                        sp3_s = s[af + f_size - off1] if sp3source == 1 else None
                        srow = None if swapped else S[f]

                        # Loop D
                        first = True
                        for ag, g_node in zip(ags, gs):
                            if sp1source == 1:
                                value = sp1_s[ag - doff2]
                            elif sp1source == 2:
                                if left:
                                    value = t[ag - loff2][bg - roff2]
                                else:
                                    value = t[bg - loff2][ag - roff2]
                            else:
                                value = 0
                            if swapped:
                                sp3 = S[g_node][f]
                            else:
                                sp3 = srow[g_node]
                            if first:
                                first = False
                                sp2 = 0 if single else q[af]
                            else:
                                sp2 = swrite[fn[ag] - doff2]
                                if sp3source == 1:
                                    sp3 += sp3_s[
                                        fn[ag + size_g[g_node] - 1] - doff2
                                    ]
                                elif sp3source == 3:
                                    index = fn[ag + size_g[g_node] - 1]
                                    if left:
                                        sp3 += t[index - loff2][bg - roff2]
                                    else:
                                        sp3 += t[bg - loff2][index - roff2]
                            if sp2 > value:
                                value = sp2
                            if sp3 > value:
                                value = sp3
                            swrite[ag - doff2] = value
                            result = value

                    # Update delta, q and t [1, Algorithm 4]
                    if bg > bg_last:
                        g_parent = parent_g[g]
                        if bmost[g_parent] == g:
                            index = pre2a_g[g_parent] + 1 - doff2
                            if store:
                                if a_part:
                                    value = s[af_last + 1 - off1][index]
                                    if swapped:
                                        S[g_parent][vparent] = (
                                            credit[g_parent][vparent] + value
                                        )
                                    else:
                                        S[vparent][g_parent] = (
                                            credit[vparent][g_parent] + value
                                        )
                                if only_child:
                                    value = s_last[index]
                                    if swapped:
                                        S[g_parent][vp_parent] = (
                                            credit[g_parent][vp_parent] + value
                                        )
                                    else:
                                        S[vp_parent][g_parent] = (
                                            credit[vp_parent][g_parent] + value
                                        )
                            for af in af_range:
                                q[af] = s[af - off1][index]
                    if left:
                        column = bg - roff2
                        for ag in ags:
                            t[ag - loff2][column] = s_last[ag - doff2]
                    else:
                        row = t[bg - loff2]
                        for ag in ags:
                            row[ag - roff2] = s_last[ag - doff2]
            if vparent == f0:
                break
            v, vparent = vparent, vp_parent
        return result

    # ------------------------------------------------------------------
    # Mapping
    # ------------------------------------------------------------------

    def mapping(self):
        """The edit mapping, as Config.compute_edit_mapping builds it"""
        self.run()
        try:
            return self._mapping()
        except _Inexact:
            self.exact()
            return self._mapping()

    def _mapping(self):
        """The mapping that S gives. Under a bound it is the one of the
        exact savings as long as every table ends within the bound, which
        the tables check: the cells that decide the way back are then
        within it too, where both give the same values."""
        t1, t2 = self.t1, self.t2
        size1, size2 = t1.size, t2.size
        nodes1, nodes2 = t1.nodes, t2.nodes
        pos1, pos2 = t1.pos_l, t2.pos_l
        order1, order2 = t1.ord_l, t2.ord_l
        mapping = []
        add = mapping.append
        pairs = [(0, 0)]
        while pairs:
            v, w = pairs.pop()
            count1, count2 = size1[v], size2[w]
            base1, base2 = pos1[v] - count1, pos2[w] - count2
            cell, xcounts, ycounts = self._mapping_table(v, w)
            i, j = count1, count2
            while i > 0 or j > 0:
                row = xcounts[i]
                k = ycounts[j] - 1
                cur = cell(row, k)
                if i > 0 and cell(xcounts[i - 1], k) == cur:
                    add((nodes1[order1[base1 + i]], None))
                    i -= 1
                elif j > 0 and cell(row, ycounts[j - 1] - 1) == cur:
                    add((None, nodes2[order2[base2 + j]]))
                    j -= 1
                else:
                    x, y = order1[base1 + i], order2[base2 + j]
                    if size1[x] == i and size2[y] == j:
                        add((nodes1[x], nodes2[y]))
                        i -= 1
                        j -= 1
                    else:
                        pairs.append((x, y))
                        i -= size1[x]
                        j -= size2[y]
        return mapping

    def _mapping_table(self, v, w):
        """Savings between the forests of the subtrees of v and w in
        left-to-right postorder, as Config.forest_dist fills forestdist:
        for a pair of nodes of the two leftmost paths it takes the rename
        and the forests under them, for any other pair what S has. Returns
        a function of a row and a column, and what the two arguments are
        for each number of nodes of a forest."""
        t1, t2, S, credit = self.t1, self.t2, self.S, self.credit
        count1, count2 = t1.size[v], t2.size[w]
        block = S[v:v + count1]
        # Rows of the leftmost path of v: the credit in the columns of the
        # leftmost path of w
        path2 = []
        y = w
        while y >= 0:
            path2.append(y)
            y = t2.first_child[y]
        x = v
        while x >= 0:
            row = block[x - v] = block[x - v][:]
            credits = credit[x]
            for y in path2:
                row[y] = credits[y]
            x = t1.first_child[x]
        banded = count1 >= self.band_min or count2 >= self.band_min
        if banded:
            hits = xflags = yflags = None
        else:
            live = self._live(v, w, block)
            if live is None:
                # Nothing to gain from any pair: all deleted and inserted
                if self.bound is not None and (
                        t1.sum_cost[v] + t2.sum_cost[w] > self.bound):
                    raise _Inexact()
                return (lambda row, column: 0), [0] * (count1 + 1), \
                    [0] * (count2 + 1)
            hits, xflags, yflags = live
        xs, xpos, xsizes, xbefore, xcounts = self._order(t1, v, True, xflags)
        ys, ypos, ysizes, ybefore, ycounts = self._order(t2, w, True, yflags)
        cols = len(ys)
        xon = [p == s for p, s in zip(xpos, xsizes)]
        yon = [p == s for p, s in zip(ypos, ysizes)]
        if banded:
            table = _dp_band(
                [block[x - v] for x in xs], xpos, xbefore, xon,
                ys, ypos, ybefore, yon, self.width
            )

            def cell(row, column):
                return _band_cell(table, row, column)
        else:
            limit = cols >> 3
            sparse = [
                found if found is not None and len(found) <= limit else None
                for found in self._row_hits(hits, xs, v, ys, w, yflags, True)
            ]
            rows = _dp_rows(
                [block[x - v] for x in xs], xbefore, xon, ys,
                [before - 1 for before in ybefore],
                [c - 1 if on else -1 for c, on in enumerate(yon)], sparse
            )

            def cell(row, column):
                return rows[row][column]
        if self.bound is not None:
            saving = cell(xcounts[count1], ycounts[count2] - 1)
            if t1.sum_cost[v] + t2.sum_cost[w] - saving > self.bound:
                raise _Inexact()
        return cell, xcounts, ycounts

    # ------------------------------------------------------------------
    # What the general code leaves in the APTED object
    # ------------------------------------------------------------------

    def delta(self):
        """The delta matrix the general code ends with"""
        self.exact()
        off2 = self.off2
        return [
            [
                off1 + other + credit - saving
                for other, credit, saving in zip(off2, credits, savings)
            ]
            for off1, credits, savings in zip(self.off1, self.credit, self.S)
        ]
