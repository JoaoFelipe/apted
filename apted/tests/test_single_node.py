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
"""Tests of pairs of trees of which one is a single node: the distance must be
the least cost of a mapping between the two trees, whatever a rename costs,
in the general code and in the fast path (fast.py)."""
# pylint: disable=missing-docstring
import random

from ..helpers import Tree
from ..config import PerEditOperationConfig
from .test_fast_path import random_tree
from .test_node_costs import NodeCostsCase, PATHS

# Costs of deleting, of inserting and of renaming a node. With the first
# three, one way round or the other, renaming the single node costs more than
# deleting or inserting the whole other tree
COSTS = [(10, 1, 10), (1, 10, 10), (1, 6, 9), (2, 3, 4), (1, 1, 1)]


class TestSingleNodeTree(NodeCostsCase):
    """One of the two trees is a single node"""

    def check(self, tree1, tree2, costs, expected=None):
        def config_class():
            return PerEditOperationConfig(*costs)

        least = self.least_cost(tree1, tree2, config_class)
        if expected is not None:
            self.assertEqual(expected, least)
        for path, fast_path in PATHS:
            label = "{}, {}: {} {}".format(costs, path, tree1, tree2)
            apted = self.solve(tree1, tree2, config_class, fast_path, label)
            self.assertEqual(least, apted.compute_edit_distance(), label)
            mapping = apted.compute_edit_mapping()
            self.assertEqual(least, apted.mapping_cost(mapping), label)

    def test_rename_dearer_than_the_other_tree(self):
        """Renaming the single node into a node of the other tree costs
        more than that whole tree, and so does deleting or inserting it"""
        cases = [
            ("{a}", "{b{c}}", (10, 1, 10), 11),
            ("{a}", "{b{c}{d}}", (10, 1, 10), 12),
            ("{b{c}}", "{a}", (1, 10, 10), 11),
            ("{b{c}{d}}", "{a}", (1, 6, 9), 9),
        ]
        for text1, text2, costs, distance in cases:
            self.check(
                Tree.from_text(text1), Tree.from_text(text2), costs, distance
            )

    def test_against_all_possible_mappings(self):
        """A single node and a seeded random tree of up to 6 nodes, one way
        and the other"""
        for seed in range(30):
            rng = random.Random(seed)
            single = random_tree(rng, 1, "ab", "any")
            other = random_tree(rng, 2 + seed % 5, "ab", "any")
            for costs in COSTS:
                self.check(single, other, costs)
                self.check(other, single, costs)
