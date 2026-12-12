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
"""Tests of cost models whose costs depend on the nodes: the distance must be
the least cost of a mapping between the two trees and the cost of the mapping
returned, in the general code and in the fast path (fast.py)."""
# pylint: disable=missing-docstring
import random
import unittest

from ..helpers import Tree
from ..config import Config
from ..apted import APTED, Engine
from ..all_possible_mappings_ted import AllPossibleMappingsTED
from .test_fast_path import pick, random_tree, weight


class DeleteByNode(Config):
    """Only the cost of deleting depends on the node"""

    def delete(self, node):
        return 1 + weight(node, 3)


class InsertByNode(Config):
    """Only the cost of inserting depends on the node"""

    def insert(self, node):
        return 1 + weight(node, 3)


class RenameByNodes(Config):
    """Only the cost of renaming depends on the nodes"""

    def rename(self, node1, node2):
        if node1.name == node2.name:
            return 0
        return 1 + (weight(node1, 5) + weight(node2, 7)) % 2


class NodeCosts(DeleteByNode, InsertByNode, RenameByNodes):
    """The three costs depend on the nodes"""


CONFIGS = [
    ("deleting by node", DeleteByNode),
    ("inserting by node", InsertByNode),
    ("renaming by nodes", RenameByNodes),
    ("the three costs by node", NodeCosts),
]

# The code that computes the distance: the general one and, on a Python that
# fast.py runs on, the fast path
PATHS = [("general code", False)]
if Engine is not None:
    PATHS.append(("fast path", True))

# Pairs of trees whose distance depends on what delta holds for a pair of
# subtrees of which one is a single node, and that gted reaches as such a
# pair: (cost model, tree 1, tree 2, distance)
PAIRS = [
    (DeleteByNode, "{z{w{e}}{n{g}}{w}}", "{z{r}{r{s}}{a}{u}}", 7),
    (DeleteByNode, "{a{a{a}}{a{c}}}", "{x{x}{x{x}}{x}}", 6),
    (InsertByNode, "{c{b}{c{b}}{c}}", "{a{c}{a{c}}{b}{a}}", 6),
    (RenameByNodes, "{a{a}{a{b}}{b}}", "{d{c}{d{d}}{d}}", 7),
    (NodeCosts, "{c{f{e}}{d{f}}}", "{b{c}{e{d}}{a}}", 7),
]


def unrelated_pair(seed, low, high):
    """Two random trees of ``low`` to ``high`` nodes each, with nothing in
    common but the labels they draw from"""
    rng = random.Random(seed)
    labels = pick(rng, ["abcd", "abcdefghijklmnopqrstuvwxyz"])
    return tuple(
        random_tree(
            rng, low + int(rng.random() * (high - low + 1)), labels,
            pick(rng, ["any", "deep", "wide"])
        )
        for _ in range(2)
    )


class NodeCostsCase(unittest.TestCase):
    """Runs a pair of trees through the general code or the fast path"""

    def solve(self, tree1, tree2, config_class, fast_path, label):
        """An APTED that has computed the distance, in the code asked for"""
        config = config_class()
        config.fast_path = fast_path
        apted = APTED(tree1, tree2, config)
        apted.compute_edit_distance()
        self.assertEqual(fast_path, apted.engine is not None, label)
        return apted

    def least_cost(self, tree1, tree2, config_class):
        """The least cost among all the mappings between the two trees"""
        return AllPossibleMappingsTED(
            tree1, tree2, config_class()
        ).compute_edit_distance()


class TestNodeCostsPairs(NodeCostsCase):
    """The pairs of PAIRS"""

    def each(self):
        for config_class, text1, text2, distance in PAIRS:
            tree1, tree2 = Tree.from_text(text1), Tree.from_text(text2)
            for path, fast_path in PATHS:
                label = "{}, {}: {} {}".format(
                    config_class.__name__, path, text1, text2
                )
                apted = self.solve(
                    tree1, tree2, config_class, fast_path, label
                )
                yield apted, tree1, tree2, config_class, distance, label

    def test_distance_is_the_least_cost_of_a_mapping(self):
        for apted, tree1, tree2, config_class, distance, label in self.each():
            self.assertEqual(distance, apted.compute_edit_distance(), label)
            self.assertEqual(
                distance, self.least_cost(tree1, tree2, config_class), label
            )

    def test_distance_is_the_cost_of_the_mapping(self):
        for apted, _, _, _, distance, label in self.each():
            mapping = apted.compute_edit_mapping()
            self.assertEqual(distance, apted.mapping_cost(mapping), label)

    def test_delta_of_a_pair_with_a_leaf(self):
        """delta keeps the distance between the forests under two nodes.
        When one of them is a leaf, that is the cost of inserting or of
        deleting every node under the other"""
        for apted, _, _, _, _, label in self.each():
            delete, insert = apted.config.delete, apted.config.insert
            for row, info1 in zip(apted.delta, apted.it1.pre_ltr_info):
                for value, info2 in zip(row, apted.it2.pre_ltr_info):
                    if info1.size == 1:
                        expected = info2.sum_cost - insert(info2.node)
                    elif info2.size == 1:
                        expected = info1.sum_cost - delete(info1.node)
                    else:
                        continue
                    self.assertEqual(
                        expected, value, "{}, delta[{}][{}]".format(
                            label, info1.pre_ltr, info2.pre_ltr
                        )
                    )


class TestNodeCostsRandomTrees(NodeCostsCase):
    """Seeded random trees"""

    def test_small_trees_against_all_possible_mappings(self):
        """Trees of up to 6 nodes: all the mappings between two of them can
        be tried"""
        for seed in range(60):
            tree1, tree2 = unrelated_pair(seed, 1, 6)
            for name, config_class in CONFIGS:
                expected = self.least_cost(tree1, tree2, config_class)
                for path, fast_path in PATHS:
                    label = "seed {}, {}, {}: {} {}".format(
                        seed, name, path, tree1, tree2
                    )
                    apted = self.solve(
                        tree1, tree2, config_class, fast_path, label
                    )
                    self.assertEqual(
                        expected, apted.compute_edit_distance(), label
                    )
                    mapping = apted.compute_edit_mapping()
                    self.assertEqual(
                        expected, apted.mapping_cost(mapping), label
                    )

    def test_distance_is_the_cost_of_the_mapping(self):
        """Larger trees, where the pairs of subtrees with a single node are
        many: the mapping returned costs the distance"""
        for seed in range(40):
            tree1, tree2 = unrelated_pair(seed, 15, 30)
            for name, config_class in CONFIGS:
                distances = []
                for path, fast_path in PATHS:
                    label = "seed {}, {}, {}: {} {}".format(
                        seed, name, path, tree1, tree2
                    )
                    apted = self.solve(
                        tree1, tree2, config_class, fast_path, label
                    )
                    distance = apted.compute_edit_distance()
                    mapping = apted.compute_edit_mapping()
                    self.assertEqual(
                        distance, apted.mapping_cost(mapping), label
                    )
                    distances.append(distance)
                self.assertEqual(1, len(set(distances)), label)
