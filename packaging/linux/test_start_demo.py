"""Exercise the demo launcher in a disposable package, without starting a server."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


class StartDemo(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / "kit"
        self.root.mkdir()
        self.launcher = Path(shutil.copy(Path(__file__).with_name("start-demo"), self.root))
        # Stand in for bootstrap and make the final serve invocation observable.
        (self.root / "helixweave").symlink_to("/bin/echo")
        self.state = self.root / "demo-state"

    def launch(self, *args, password=""):
        return subprocess.run([self.launcher, *args], input=password, text=True,
                              capture_output=True, timeout=5, cwd=self.root)

    def check_options(self):
        def snapshot():
            return {p: p.stat().st_mtime_ns for p in self.root.rglob("*")}

        before = snapshot()
        for flag in ("-h", "--help"):
            result = self.launch(flag)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stderr, "")
            self.assertIn("用法：./start-demo", result.stdout)
            self.assertIn("demo-state/", result.stdout)
            self.assertNotIn("serve --config", result.stdout)
        for args in (("--unknown",), ("other",), ("-h", "extra"), ("--bad", "--help")):
            result = self.launch(*args, password="test-only\n")
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertIn("用法：./start-demo", result.stderr)
            self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(snapshot(), before)

    def test_help_and_errors_before_and_after_first_start(self):
        self.check_options()
        first = self.launch(password="test-only\n")
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertIn("example.tsv", first.stdout)
        self.assertIn("serve --config", first.stdout)
        site = self.state / "site.json"
        original = site.read_bytes()
        self.check_options()
        reopened = self.launch()
        self.assertEqual(reopened.returncode, 0, reopened.stderr)
        self.assertIn("原密码", reopened.stdout)
        self.assertIn("serve --config", reopened.stdout)
        self.assertEqual(site.read_bytes(), original)

    def test_missing_or_short_password_does_not_create_state(self):
        for password in ("", "short\n"):
            result = self.launch(password=password)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("密码", result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertFalse(self.state.exists())

    def test_moved_demo_can_show_help_but_cannot_start(self):
        self.assertEqual(self.launch(password="test-only\n").returncode, 0)
        self.root = self.root.rename(self.root.with_name("moved"))
        self.launcher = self.root / "start-demo"
        self.check_options()
        result = self.launch()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("已移动", result.stderr)


if __name__ == "__main__":
    unittest.main()
