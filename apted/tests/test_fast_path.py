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
"""Tests of the fast path (fast.py): for the cost models it accepts it must
give the distance, the mapping and the delta matrix of the general code, and
leave every other cost model to the general code."""
# pylint: disable=missing-docstring
import json
import os
import random
import unittest

from ..helpers import Tree
from ..config import Config, PerEditOperationConfig, meta_chained_config
from ..apted import APTED, Engine
from ..single_path_functions import SinglePathFunction, UseOnlySPFA

try:
    from .. import fast
except (ImportError, SyntaxError):
    fast = None

NO_FAST_PATH = "fast.py does not run on this Python"


def weight(node, modulo):
    """A number that depends on the label of the node only"""
    return sum(map(ord, str(node.name))) % modulo


class WeightedConfig(Config):
    """Costs that depend on the nodes"""

    def delete(self, node):
        return 1 + weight(node, 3)

    def insert(self, node):
        return 2 - weight(node, 2)

    def rename(self, node1, node2):
        if node1.name == node2.name:
            return 0
        return 1 + (weight(node1, 5) + weight(node2, 7)) % 4


class ZeroCostConfig(Config):
    """Some nodes cost nothing to delete, some pairs nothing to rename"""

    def delete(self, node):
        return weight(node, 2)

    def rename(self, node1, node2):
        return (weight(node1, 3) + 2 * weight(node2, 3)) % 3


class KeyedConfig(Config):
    """Unit costs, computed once per pair of labels"""

    def cost_key(self, node):
        return node.name


class HalfKeyedConfig(WeightedConfig):
    """Costs that depend on the nodes, with a key for some of them only"""

    def cost_key(self, node):
        return node.name if weight(node, 2) else None


def per_edit_operation():
    return PerEditOperationConfig(2, 3, 4)


def expensive_rename():
    """Only nodes with the same label are worth pairing: renaming costs
    more than deleting one and inserting the other"""
    return PerEditOperationConfig(1, 1, 3)


# Cost models that the fast path accepts. The first five have no free
# deletion or insertion, which is what a bound on the distance needs.
BOUNDED = [
    ("unit costs", Config),
    ("a cost per edit operation", per_edit_operation),
    ("an expensive rename", expensive_rename),
    ("costs of the nodes", WeightedConfig),
    ("unit costs with cost_key", KeyedConfig),
]
CONFIGS = BOUNDED + [
    ("costs of the nodes with cost_key for some", HalfKeyedConfig),
    ("zero costs", ZeroCostConfig),
]


def pick(rng, items):
    """An item, drawn with random() alone: the same on every Python"""
    return items[int(rng.random() * len(items))]


def random_tree(rng, size, labels, style):
    """A tree of ``size`` nodes"""
    nodes = [Tree(pick(rng, labels))]
    for index in range(1, size):
        if style == "deep" and rng.random() < 0.8:
            parent = index - 1
        elif style == "wide":
            parent = int(rng.random() * max(1, index // 4))
        else:
            parent = int(rng.random() * index)
        node = Tree(pick(rng, labels))
        nodes[parent].children.append(node)
        nodes.append(node)
    return nodes[0]


def repetitive_tree(rng, size, labels):
    """A tree whose nodes have runs of equal subtrees as children"""
    shapes = [
        random_tree(rng, 1 + int(rng.random() * 3), labels, "any")
        for _ in range(2)
    ]
    root = Tree(pick(rng, labels))
    node, count = root, 1
    while count < size:
        shape = pick(rng, shapes)
        for _ in range(1 + int(rng.random() * 4)):
            node.children.append(Tree.from_text(repr(shape)))
            count += len(repr(shape)) // 2
        if rng.random() < 0.3:
            node = node.children[0]
    return root


def edited(rng, tree, labels, rate):
    """A copy of the tree with some nodes renamed, removed or added"""
    children = []
    for child in tree.children:
        copy = edited(rng, child, labels, rate)
        draw = rng.random()
        if draw < rate:
            children.extend(copy.children)
        elif draw < 2 * rate:
            children.append(Tree(pick(rng, labels), copy))
        else:
            children.append(copy)
    name = pick(rng, labels) if rng.random() < rate else tree.name
    return Tree(name, *children)


def random_pair(seed, max_size=26):
    """Two trees: one out of three pairs are unrelated, the others are a
    tree and an edited copy of it"""
    rng = random.Random(seed)
    labels = pick(rng, ["a", "ab", "abcd", "abcdefghijklmnopqrstuvwxyz"])
    style = pick(rng, ["any", "deep", "wide", "repetitive"])
    size = 1 + int(rng.random() * max_size)
    if style == "repetitive":
        tree1 = repetitive_tree(rng, size, labels)
    else:
        tree1 = random_tree(rng, size, labels, style)
    if rng.random() < 0.33:
        other = pick(rng, ["any", "deep", "wide"])
        tree2 = random_tree(
            rng, 1 + int(rng.random() * max_size), labels, other
        )
    else:
        tree2 = edited(rng, tree1, labels, rng.random() * 0.2)
    return tree1, tree2


def identities(mapping):
    """The pairs of a mapping, by the identity of their nodes"""
    return [(id(node1), id(node2)) for node1, node2 in mapping]


def resource_cases(name):
    path = os.path.abspath(os.path.join(
        __file__, "..", "..", "resources", name
    ))
    with open(path) as data_file:
        return json.load(data_file)


class FastPathCase(unittest.TestCase):
    """Runs a pair of trees through the fast path and the general code"""

    def general(self, tree1, tree2, make_config):
        """What the general code gives: the distance, the mapping and the
        delta matrix"""
        config = make_config()
        config.fast_path = False
        apted = APTED(tree1, tree2, config)
        distance = apted.compute_edit_distance()
        self.assertIsNone(apted.engine)
        # The cost of the mapping is not compared with the distance: with
        # costs that depend on the nodes, the general code gives, for some
        # trees, a distance above the cost of its own mapping
        mapping = identities(apted.compute_edit_mapping())
        return distance, mapping, apted.delta

    def quick(self, expected, tree1, tree2, make_config, label,
              delta_first=False):
        """Compares the fast path with what the general code gave, and
        returns its APTED with whether it ended under a bound and whether
        it widened one"""
        distance, mapping, delta = expected
        apted = APTED(tree1, tree2, make_config())
        result = apted.compute_edit_distance()
        self.assertIsNotNone(apted.engine, label)
        banded = apted.engine.bound is not None
        widened = apted.engine.slack > fast.BAND_SLACK
        self.assertEqual(distance, result, label)
        self.assertIs(type(distance), type(result), label)
        if delta_first:
            self.assertEqual(delta, apted.delta, label)
        self.assertEqual(
            mapping, identities(apted.compute_edit_mapping()), label
        )
        self.assertEqual(delta, apted.delta, label)
        return apted, banded, widened

    def both(self, tree1, tree2, make_config, label, delta_first=False):
        """The two on the same pair of trees"""
        return self.quick(
            self.general(tree1, tree2, make_config), tree1, tree2,
            make_config, label, delta_first
        )


@unittest.skipIf(Engine is None, NO_FAST_PATH)
class TestFastPathRandomTrees(FastPathCase):
    """The fast path against the general code on seeded random trees"""

    def test_same_distance_mapping_and_delta(self):
        for seed in range(40):
            tree1, tree2 = random_pair(seed)
            for name, make_config in CONFIGS:
                self.both(tree1, tree2, make_config, "seed {}, {}: {} {}"
                          .format(seed, name, tree1, tree2))

    def test_delta_read_before_the_mapping(self):
        for seed in range(40, 50):
            tree1, tree2 = random_pair(seed)
            for name, make_config in CONFIGS:
                self.both(tree1, tree2, make_config, "seed {}, {}: {} {}"
                          .format(seed, name, tree1, tree2), delta_first=True)


@unittest.skipIf(Engine is None, NO_FAST_PATH)
class TestFastPathResources(FastPathCase):
    """The fast path against the general code on the trees of resources"""

    def check(self, name):
        for test in resource_cases(name):
            tree1 = Tree.from_text(test["t1"])
            tree2 = Tree.from_text(test["t2"])
            for config_name, make_config in CONFIGS:
                label = "{} {}, {}".format(name, test["testID"], config_name)
                quick, _, _ = self.both(tree1, tree2, make_config, label)
                if make_config is Config:
                    self.assertEqual(test["d"], quick.result, label)
                self.both(tree2, tree1, make_config, label + ", reversed")

    def test_correctness_test_cases(self):
        self.check("correctness_test_cases.json")

    def test_mini(self):
        self.check("mini.json")


@unittest.skipIf(Engine is None, NO_FAST_PATH)
class TestFastPathBound(FastPathCase):
    """The tables filled near their diagonal only, for a bounded distance.
    Trees as small as these get no bound with the constants of fast.py, so
    most tests set them to bound every table"""

    def setUp(self):
        self.constants = fast.BAND_FACTOR, fast.BAND_SLACK, fast.BAND_GROWTH

    def tearDown(self):
        fast.BAND_FACTOR, fast.BAND_SLACK, fast.BAND_GROWTH = self.constants

    def test_every_table_under_a_bound(self):
        fast.BAND_FACTOR = 0
        settings = ((0, 4), (1, 2), (4, 4))
        banded = dict.fromkeys(settings, 0)
        widened = dict.fromkeys(settings, 0)
        for seed in range(100, 125):
            tree1, tree2 = random_pair(seed)
            for name, make_config in BOUNDED:
                expected = self.general(tree1, tree2, make_config)
                for setting in settings:
                    fast.BAND_SLACK, fast.BAND_GROWTH = setting
                    result = self.quick(
                        expected, tree1, tree2, make_config,
                        "slack and growth {}, seed {}, {}: {} {}"
                        .format(setting, seed, name, tree1, tree2),
                        delta_first=seed % 2 == 0
                    )
                    banded[setting] += result[1]
                    widened[setting] += result[2]
        for setting in settings:
            # The test means nothing if the bound was not there
            self.assertGreater(banded[setting], 50, setting)
            if setting[0] < 4:
                self.assertGreater(widened[setting], 10, setting)

    def test_a_bound_that_fails_is_widened(self):
        """The same labels in both trees, so the first bound is as low as
        it gets, and the children in the opposite order, which costs a
        rename for each of them"""
        fast.BAND_FACTOR, fast.BAND_SLACK = 0, 1
        tree1 = Tree.from_text("{a{b}{c}{d}{e}{f}{g}{h}{i}{j}{k}{l}{m}}")
        tree2 = Tree.from_text("{a{m}{l}{k}{j}{i}{h}{g}{f}{e}{d}{c}{b}}")
        quick = APTED(tree1, tree2)
        self.assertEqual(12, quick.compute_edit_distance())
        self.assertEqual(0, quick.engine.floor)
        self.assertGreater(quick.engine.slack, 1)
        # The bound it ended under is one that the distance fits in
        self.assertIsNotNone(quick.engine.bound)
        self.assertGreaterEqual(quick.engine.bound, 12)
        _, banded, widened = self.both(tree1, tree2, Config, "reversed")
        self.assertTrue(banded and widened)

    def test_delta_is_computed_when_it_is_read(self):
        """Under a bound the fast path does not have the whole of delta:
        reading it computes it, and the mapping is the same after it"""
        fast.BAND_FACTOR = 0
        tree1 = Tree.from_text("{a{b{c}{d}}{e{f}{g{h}}}{i}}")
        tree2 = Tree.from_text("{a{b{c}{d}}{e{f}{g}}{i{j}}}")
        _, mapping, delta = self.general(tree1, tree2, Config)
        quick = APTED(tree1, tree2)
        self.assertEqual(2, quick.compute_edit_distance())
        self.assertIsNotNone(quick.engine.bound)
        self.assertEqual(delta, quick.delta)
        self.assertIsNone(quick.engine.bound)
        self.assertIs(quick.delta, quick.delta)
        self.assertEqual(mapping, identities(quick.compute_edit_mapping()))

    def test_a_mapping_table_out_of_the_bound_drops_the_bound(self):
        """The mapping trusts a bound only while its tables end within it"""
        fast.BAND_FACTOR = 0
        tree1, tree2 = random_pair(7)
        quick = APTED(tree1, tree2)
        quick.compute_edit_distance()
        self.assertIsNotNone(quick.engine.bound)
        quick.engine.bound = -1
        _, mapping, _ = self.general(tree1, tree2, Config)
        self.assertEqual(mapping, identities(quick.compute_edit_mapping()))
        self.assertIsNone(quick.engine.bound)

    def test_free_deletions_take_no_bound(self):
        """Without a least cost per node, the sizes of two forests say
        nothing about their distance"""
        fast.BAND_FACTOR = 0
        tree1 = Tree.from_text("{a{b}{c{d}{b}}{e}}")
        tree2 = Tree.from_text("{a{c{d}}{b}{e{f}}}")
        self.assertEqual(0, ZeroCostConfig().delete(tree1.children[0]))
        quick, banded, _ = self.both(tree1, tree2, ZeroCostConfig, "zero")
        self.assertFalse(banded)
        self.assertIsNone(quick.engine.width)
        _, banded, _ = self.both(tree1, tree2, Config, "unit")
        self.assertTrue(banded)



@unittest.skipIf(Engine is None, NO_FAST_PATH)
class TestFastPathLargerTrees(FastPathCase):
    """Trees of a hundred nodes or so: large enough for a bound with the
    constants of fast.py, and for the rows and the columns that are filled
    only where a pair of nodes saves something"""

    CONFIGS = [
        ("an expensive rename", expensive_rename),
        ("costs of the nodes", WeightedConfig),
        ("zero costs", ZeroCostConfig),
    ]

    def setUp(self):
        self.factor = fast.BAND_FACTOR

    def tearDown(self):
        fast.BAND_FACTOR = self.factor

    def pairs(self):
        labels = "abcdefghijklmnopqrstuvwxyz"
        for seed, style in enumerate(("any", "deep", "wide", "repetitive")):
            rng = random.Random(200 + seed)
            size = 70 + int(rng.random() * 50)
            if style == "repetitive":
                tree1 = repetitive_tree(rng, size, labels[:4])
            else:
                tree1 = random_tree(rng, size, labels, style)
            yield style, tree1, edited(rng, tree1, labels, 0.02)
            if style != "repetitive":
                size = 70 + int(rng.random() * 50)
                yield style + ", unrelated", tree1, random_tree(
                    rng, size, labels, "any"
                )

    def test_with_a_bound_and_without(self):
        factor = fast.BAND_FACTOR
        banded = 0
        for style, tree1, tree2 in self.pairs():
            for name, make_config in self.CONFIGS:
                label = "{}, {}".format(style, name)
                expected = self.general(tree1, tree2, make_config)
                fast.BAND_FACTOR = factor
                banded += self.quick(
                    expected, tree1, tree2, make_config, label
                )[1]
                # No table is long enough for a bound
                fast.BAND_FACTOR = 10 ** 9
                self.assertFalse(self.quick(
                    expected, tree1, tree2, make_config, label + ", whole"
                )[1], label)
        self.assertGreater(banded, 0)


class TestFastPathApplies(unittest.TestCase):
    """Which cost models and options the fast path takes"""

    def setUp(self):
        self.tree1 = Tree.from_text("{a{b}{c{d}{e}}}")
        self.tree2 = Tree.from_text("{a{b{d}}{c{e}}}")

    def distance(self, config=None, **kwargs):
        """The distance, after checking that the general code computed it"""
        apted = APTED(self.tree1, self.tree2, config, **kwargs)
        result = apted.compute_edit_distance()
        self.assertIsNone(apted.engine)
        # One row of delta per node of the first tree
        self.assertEqual(5, len(apted.delta))
        apted.compute_edit_mapping()
        return result

    @unittest.skipIf(Engine is None, NO_FAST_PATH)
    def test_integer_costs_take_it(self):
        for name, make_config in CONFIGS:
            apted = APTED(self.tree1, self.tree2, make_config())
            apted.compute_edit_distance()
            self.assertIsNotNone(apted.engine, name)
        apted = APTED(self.tree1, self.tree2)
        self.assertEqual(2, apted.compute_edit_distance())
        self.assertIsNotNone(apted.engine)

    def test_fast_path_turned_off(self):
        config = Config()
        config.fast_path = False
        self.assertEqual(2, self.distance(config))

    def test_float_costs(self):
        result = self.distance(PerEditOperationConfig(.4, .4, .6))
        self.assertAlmostEqual(.8, result)

    def test_a_float_from_an_integer_cost_model(self):
        class HalfRename(Config):
            def rename(self, node1, node2):
                return 0.5 if node1.name != node2.name else 0

        self.tree2 = Tree.from_text("{a{b}{c{d}{f}}}")
        self.assertEqual(0.5, self.distance(HalfRename()))

    def test_a_bool_is_not_a_plain_int(self):
        class BoolRename(Config):
            def rename(self, node1, node2):
                return node1.name != node2.name

        self.assertEqual(2, self.distance(BoolRename()))

    def test_negative_costs(self):
        class Refund(Config):
            def delete(self, node):
                return -1 if node.name == "e" else 1

        self.distance(Refund())

    def test_chained_values(self):
        self.assertEqual(2, self.distance(meta_chained_config(Config)()).value)

    def test_another_single_path_function(self):
        class SameFunctions(SinglePathFunction):
            pass

        self.assertEqual(2, self.distance(spf=UseOnlySPFA))
        self.assertEqual(2, self.distance(spf=SameFunctions))

    def test_falsy_nodes(self):
        class Sized(Tree):
            def __len__(self):
                return len(self.children)

        self.tree1 = Sized.from_text(repr(self.tree1))
        self.tree2 = Sized.from_text(repr(self.tree2))
        self.distance()

    @unittest.skipIf(Engine is None, NO_FAST_PATH)
    def test_spf_test_methods_after_the_fast_path(self):
        """The methods that force a single path function do not use it"""
        for spf_type in (0, 1):
            apted = APTED(self.tree1, self.tree2)
            self.assertEqual(2, apted.compute_edit_distance_spf_test(spf_type))
            self.assertIsNone(apted.engine)


@unittest.skipIf(Engine is None, NO_FAST_PATH)
class TestFastPathCostCalls(unittest.TestCase):
    """How often the fast path calls the cost functions"""

    def setUp(self):
        calls = self.calls = {"delete": 0, "insert": 0, "rename": 0}

        class Counting(Config):
            def delete(self, node):
                calls["delete"] += 1
                return 1

            def insert(self, node):
                calls["insert"] += 1
                return 1

            def rename(self, node1, node2):
                calls["rename"] += 1
                return int(node1.name != node2.name)

        class CountingKeyed(Counting):
            def cost_key(self, node):
                return node.name

        self.configs = Counting, CountingKeyed
        # 7 nodes with 3 labels, 6 nodes with 5 labels
        self.tree1 = Tree.from_text("{a{b}{b}{c{b}{b}{a}}}")
        self.tree2 = Tree.from_text("{a{b}{d}{c{b}{e}}}")

    def run_with(self, config_class):
        apted = APTED(self.tree1, self.tree2, config_class())
        distance = apted.compute_edit_distance()
        mapping = apted.compute_edit_mapping()
        self.assertIsNotNone(apted.engine)
        return distance, identities(mapping), apted.delta

    def test_once_per_node_and_per_pair_of_nodes(self):
        """delete and insert once for the node indexer and once for the
        fast path, rename once per pair of nodes, mapping included"""
        self.run_with(self.configs[0])
        self.assertEqual(
            {"delete": 2 * 7, "insert": 2 * 6, "rename": 7 * 6}, self.calls
        )

    def test_cost_key_calls_rename_once_per_pair_of_keys(self):
        plain = self.run_with(self.configs[0])
        self.calls.update(delete=0, insert=0, rename=0)
        keyed = self.run_with(self.configs[1])
        self.assertEqual(
            {"delete": 2 * 7, "insert": 2 * 6, "rename": 3 * 5}, self.calls
        )
        self.assertEqual(plain, keyed)
