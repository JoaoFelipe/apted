"""Integration tests for package builds."""
import email
import importlib.util
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
import zipfile


ROOT = Path(__file__).resolve().parents[1]
BUILD_TOOLS_AVAILABLE = (
    shutil.which("git")
    and importlib.util.find_spec("build")
    and importlib.util.find_spec("setuptools_scm")
)


@unittest.skipUnless(BUILD_TOOLS_AVAILABLE, "Git and build requirements are needed")
class PackagingTest(unittest.TestCase):
    def test_tagged_and_development_builds(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary) / "source"
            shutil.copytree(
                ROOT, root,
                ignore=shutil.ignore_patterns(
                    ".git", "__pycache__", "*.egg-info", "build", "dist"
                ),
            )

            def run(*command):
                return subprocess.check_output(
                    command, cwd=str(root), stderr=subprocess.STDOUT
                )

            run("git", "init")
            run("git", "config", "user.name", "Packaging Test")
            run("git", "config", "user.email", "packaging-test@example.invalid")
            run("git", "add", ".")
            run("git", "commit", "-m", "Initial commit")
            run("git", "tag", "v2.4.6")

            output = Path(temporary) / "release"
            run(sys.executable, "-m", "build", "--no-isolation", "--outdir", str(output))
            sdist, = output.glob("*.tar.gz")
            wheel, = output.glob("*.whl")
            self.assertEqual(sdist.name, "apted-2.4.6.tar.gz")
            self.assertEqual(wheel.name, "apted-2.4.6-py2.py3-none-any.whl")

            with tarfile.open(sdist) as archive:
                self.assertIn("apted-2.4.6/apted/resources/mini.json", archive.getnames())
            with zipfile.ZipFile(wheel) as archive:
                self.assertIn("apted/resources/mini.json", archive.namelist())
                self.assertIn("apted/resources/correctness_test_cases.json", archive.namelist())
                metadata = email.message_from_bytes(
                    archive.read("apted-2.4.6.dist-info/METADATA")
                )
                self.assertEqual(metadata["Version"], "2.4.6")
                self.assertEqual(metadata["Description-Content-Type"], "text/markdown")

            (root / "change").write_text("next commit", encoding="utf-8")
            run("git", "add", "change")
            run("git", "commit", "-m", "Next commit")
            development = Path(temporary) / "development"
            run(
                sys.executable, "-m", "build", "--no-isolation", "--wheel",
                "--outdir", str(development),
            )
            dev_wheel, = development.glob("*.whl")
            self.assertRegex(dev_wheel.name, r"^apted-2\.4\.7\.dev1\+g")


if __name__ == "__main__":
    unittest.main()
