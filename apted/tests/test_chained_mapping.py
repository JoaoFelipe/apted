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
"""Tests of the mapping that a chained config keeps track of: it must be an
edit mapping between the two trees, and cost the distance."""
# pylint: disable=missing-docstring
import unittest

from ..helpers import ChainedValue, Tree
from ..config import Config, PerEditOperationConfig, meta_chained_config
from ..apted import APTED
from ..all_possible_mappings_ted import AllPossibleMappingsTED
from ..single_path_functions import SinglePathFunction, UseOnlySPFA
from .test_node_costs import NodeCosts, unrelated_pair


def expensive_rename():
    return PerEditOperationConfig(10, 1, 10)


def chained_expensive_rename():
    return meta_chained_config(PerEditOperationConfig)(10, 1, 10)


# (name, the cost model, the same one keeping track of the mapping)
CHAINED_CONFIGS = [
    ("unit costs", Config, meta_chained_config(Config)),
    ("costs by node", NodeCosts, meta_chained_config(NodeCosts)),
    ("expensive rename", expensive_rename, chained_expensive_rename),
]

# Pairs of trees whose mapping, with unit costs, came out without a node or
# with a node in two pairs: (tree 1, tree 2, distance)
CHAINED_PAIRS = [
    ("{c{c}}", "{c{c}{c{a}}{b{d}}{d}}", 5),
    ("{b{a}{d}}", "{a{d}{d{c}}{c{c}}{d}}", 6),
    ("{d{a}{c{d}}{b{b}}{a}}", "{d{c}}", 5),
]


def places(tree):
    """The place of each node of the tree in left-to-right preorder and in
    postorder, by the identity of the node"""
    table, counters = {}, [0, 0]

    def visit(node):
        preorder = counters[0]
        counters[0] += 1
        for child in node.children:
            visit(child)
        table[id(node)] = (preorder, counters[1])
        counters[1] += 1

    visit(tree)
    return table


class ChainedCase(unittest.TestCase):
    """Checks the mapping of a chained config"""

    def assert_edit_mapping(self, mapping, tree1, tree2, label):
        """Every node of the two trees is in the mapping once, and the
        nodes of two pairs are, in the second tree, the ancestor and the
        descendant, or the one to the left and the one to the right, that
        they are in the first"""
        places1, places2 = places(tree1), places(tree2)
        self.assertEqual(
            sorted(places1),
            sorted(id(node) for node, _ in mapping if node is not None),
            label
        )
        self.assertEqual(
            sorted(places2),
            sorted(id(node) for _, node in mapping if node is not None),
            label
        )
        pairs = sorted(
            (places1[id(node1)], places2[id(node2)])
            for node1, node2 in mapping
            if node1 is not None and node2 is not None
        )
        for index, (first1, first2) in enumerate(pairs):
            for second1, second2 in pairs[index + 1:]:
                # first1 comes before second1 in preorder
                self.assertLess(first2[0], second2[0], label)
                self.assertEqual(
                    first1[1] < second1[1], first2[1] < second2[1], label
                )

    def check(self, tree1, tree2, chained_class, spf, label):
        """Returns the distance of a chained config, after checking that
        its mapping is an edit mapping that costs it"""
        apted = APTED(tree1, tree2, chained_class(), spf=spf)
        distance = apted.compute_edit_distance().value
        mapping = apted.compute_edit_mapping()
        self.assert_edit_mapping(mapping, tree1, tree2, label)
        self.assertEqual(distance, apted.mapping_cost(mapping), label)
        return distance


class TestChainedValue(unittest.TestCase):
    """The operations that a chained value keeps"""

    def setUp(self):
        self.costs = [
            ChainedValue(cost, [(cost, None)]) for cost in (1, 2, 4, 8)
        ]

    def test_value_that_is_an_operand_twice(self):
        """Each of the values that a value is an operand of has its
        operations, and has them each time they are asked for"""
        first, second, third, fourth = self.costs
        both = first + second
        one, other = both + third, both + fourth
        for _ in range(2):
            self.assertEqual(
                {(1, None): 1, (2, None): 1, (4, None): 1}, one.operations()
            )
            self.assertEqual(
                {(1, None): 1, (2, None): 1, (8, None): 1}, other.operations()
            )
            self.assertEqual({(1, None): 1, (2, None): 1}, both.operations())

    def test_difference_takes_what_a_sum_brought(self):
        first, second, third, _ = self.costs
        both = first + second
        rest = (both + third) - both
        self.assertEqual(4, rest.value)
        self.assertEqual(
            {(1, None): 0, (2, None): 0, (4, None): 1}, rest.operations()
        )
        self.assertEqual({(1, None): -1}, (-first).operations())

    def test_operation_there_twice_that_leaves_once(self):
        """As the cost of the forest that is left when a subtree of it is
        taken out, next to the cost of a node of that subtree"""
        first, second, third, _ = self.costs
        value = first + ((first + second + third) - (first + second))
        self.assertEqual(5, value.value)
        self.assertEqual(
            {(1, None): 1, (2, None): 0, (4, None): 1}, value.operations()
        )

    def test_value_without_operations(self):
        first = self.costs[0]
        self.assertEqual({}, ChainedValue().operations())
        self.assertEqual({(1, None): 1}, (ChainedValue() + first).operations())
        self.assertEqual({(1, None): 1}, (first - ChainedValue()).operations())


class TestChainedMappingPairs(ChainedCase):
    """The pairs of CHAINED_PAIRS, one way and the other"""

    def test_mapping_is_an_edit_mapping_that_costs_the_distance(self):
        chained_class = meta_chained_config(Config)
        for text1, text2, distance in CHAINED_PAIRS:
            for first, second in ((text1, text2), (text2, text1)):
                tree1, tree2 = Tree.from_text(first), Tree.from_text(second)
                for spf in (SinglePathFunction, UseOnlySPFA):
                    label = "{}: {} {}".format(spf.__name__, first, second)
                    self.assertEqual(
                        distance,
                        self.check(tree1, tree2, chained_class, spf, label),
                        label
                    )


class TestChainedMappingRandomTrees(ChainedCase):
    """Seeded random trees"""

    def test_small_trees_against_all_possible_mappings(self):
        """Trees of up to 6 nodes: all the mappings between two of them can
        be tried"""
        for seed in range(60):
            tree1, tree2 = unrelated_pair(seed, 1, 6)
            for name, config_class, chained_class in CHAINED_CONFIGS:
                label = "seed {}, {}: {} {}".format(seed, name, tree1, tree2)
                expected = AllPossibleMappingsTED(
                    tree1, tree2, config_class()
                ).compute_edit_distance()
                self.assertEqual(
                    expected, self.check(
                        tree1, tree2, chained_class, SinglePathFunction, label
                    ), label
                )

    def test_larger_trees(self):
        """The distance is the one of the cost model without the chain"""
        for seed in range(40):
            tree1, tree2 = unrelated_pair(seed, 8, 20)
            for name, config_class, chained_class in CHAINED_CONFIGS:
                expected = APTED(
                    tree1, tree2, config_class()
                ).compute_edit_distance()
                for spf in (SinglePathFunction, UseOnlySPFA):
                    label = "seed {}, {}, {}: {} {}".format(
                        seed, name, spf.__name__, tree1, tree2
                    )
                    self.assertEqual(
                        expected, self.check(
                            tree1, tree2, chained_class, spf, label
                        ), label
                    )
