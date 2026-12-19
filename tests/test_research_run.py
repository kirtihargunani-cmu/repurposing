import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


RUNNER = Path(__file__).resolve().parents[1] / "scripts/research_run.py"


class RunReviewTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.entry = Path(tmp.name) / "entry"
        self.assertEqual(self.call("prepare").returncode, 0)

    def call(self, command, *args):
        return subprocess.run([sys.executable, str(RUNNER), command, str(self.entry), *args],
                              capture_output=True, text=True)

    def fill(self, filename, value):
        path = self.entry / filename
        fields = json.loads(path.read_text())
        path.write_text(json.dumps(dict.fromkeys(fields, value)))

    def test_plan_and_closeout(self):
        command = ("--", sys.executable, "-c", "pass")
        self.assertNotEqual(self.call("run", *command).returncode, 0)
        self.assertFalse((self.entry / "started.json").exists())
        self.fill("plan.json", "documented plan")
        self.assertEqual(self.call("run", *command).returncode, 0)
        self.assertNotEqual(self.call("run", *command).returncode, 0)
        self.assertNotEqual(self.call("close").returncode, 0)
        self.fill("review.json", "reviewed evidence")
        self.assertEqual(self.call("close").returncode, 0)
        self.assertEqual(self.call("close").returncode, 0)
        self.fill("review.json", "different conclusion")
        self.assertNotEqual(self.call("close").returncode, 0)

    def test_failed_command_and_changed_plan(self):
        self.fill("plan.json", "original")
        self.assertEqual(self.call("run", "--", sys.executable, "-c", "raise SystemExit(7)").returncode, 7)
        self.fill("review.json", "complete")
        self.assertNotEqual(self.call("close").returncode, 0)
        self.fill("review.json", "Failed to finish")
        self.fill("plan.json", "altered")
        self.assertNotEqual(self.call("close").returncode, 0)
        self.fill("plan.json", "original")
        self.assertEqual(self.call("close").returncode, 0)


if __name__ == "__main__":
    unittest.main()
