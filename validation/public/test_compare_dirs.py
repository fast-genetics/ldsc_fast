"""Run with python3 validation/public/test_compare_dirs.py."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class Comparison(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dirs = [Path(tmp.name) / name for name in ("original", "exact", "default")]
        for d in self.dirs:
            d.mkdir()
            (d / "score").write_bytes(b"1\n")

    def compare(self, status, *args):
        p = subprocess.run([sys.executable, Path(__file__).with_name("compare_dirs.py"),
                            *args, *self.dirs], capture_output=True, text=True)
        self.assertEqual(p.returncode, status, p.stdout + p.stderr)
        return p.stdout + p.stderr

    def test_missing_or_extra_file(self):
        for d in self.dirs:
            with self.subTest(directory=d.name):
                (d / "score").unlink()
                self.assertIn("score", self.compare(1))
            (d / "score").write_bytes(b"1\n")
            with self.subTest(extra=d.name):
                (d / "extra").write_bytes(b"1\n")
                self.assertIn("extra", self.compare(1))
            (d / "extra").unlink()

    def test_empty_evidence(self):
        for d in self.dirs:
            (d / "score").write_bytes(b"")
        self.compare(1)
        for d in self.dirs:
            (d / "score").unlink()
        self.compare(1)

    def test_changed_output(self):
        self.compare(0)
        _, exact, default = self.dirs
        (default / "score").write_bytes(b"2\n")
        self.compare(1, "--corrected-default", default)
        for d in self.dirs:
            (d / "score").rename(d / "score.log")
        (default / "score.log").write_bytes(b"2\n3\n")
        self.compare(1)
        report = self.compare(0, "--corrected-default", default)
        self.assertIn("1 files with 2 differing lines", report)
        (exact / "score.log").write_bytes(b"2\n3\n")
        self.compare(1, "--corrected-default", default)
        self.assertIn("score.log line 1", self.compare(0, "--pip"))
        (default / "score.log").unlink()
        self.compare(1, "--pip")
        self.compare(1, "--corrected-default", default)


if __name__ == "__main__":
    unittest.main()
