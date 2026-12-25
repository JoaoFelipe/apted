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
"""Tests of the command line interface"""
# pylint: disable=missing-docstring
import os
import subprocess
import sys
import tempfile
import unittest


class TestCommandLine(unittest.TestCase):
    """Run ``python -m apted``"""

    def run_apted(self, *args):
        return subprocess.run(
            [sys.executable, "-m", "apted"] + list(args),
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True, check=False
        )

    def test_trees(self):
        result = self.run_apted("-t", "{a{b}{c}}", "{a{b{d}}}")
        self.assertEqual(0, result.returncode, result.stderr)
        self.assertEqual("2", result.stdout.strip())

    def test_files_ending_with_newline(self):
        """A text file usually ends with a newline"""
        folder = tempfile.mkdtemp()
        names = []
        try:
            for name, tree in (("1.tree", "{a{b}{c}}"), ("2.tree", "{a{b{d}}}")):
                names.append(os.path.join(folder, name))
                with open(names[-1], "w") as fil:
                    fil.write(tree + "\n")
            result = self.run_apted("-f", *names)
        finally:
            for name in names:
                os.remove(name)
            os.rmdir(folder)
        self.assertEqual(0, result.returncode, result.stderr)
        self.assertEqual("2", result.stdout.strip())
