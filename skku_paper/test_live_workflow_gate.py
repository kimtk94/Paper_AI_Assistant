"""Prevent accidental live PubMed backfill on pull requests."""
import re
import unittest
from pathlib import Path

WORKFLOWS = Path(__file__).resolve().parents[1] / ".github" / "workflows"
LIVE = (
    "pubmed-backfill", "pubmed-scaleout", "pubmed-resume-1000",
    "pubmed-resume-2000", "pubmed-resume-3000", "pubmed-final-5000",
)

class LiveWorkflowGateTests(unittest.TestCase):
    def test_live_workflows_are_manual_only(self):
        for name in LIVE:
            with self.subTest(workflow=name):
                source = (WORKFLOWS / f"skku-{name}.yml").read_text()
                trigger = re.search(r"^on:\s*\n((?:[ \t]+[^\n]*\n)+)", source, re.M)
                self.assertIsNotNone(trigger)
                self.assertEqual(trigger.group(1).strip(), "workflow_dispatch:")
                self.assertIn("python skku_paper/", source)

if __name__ == "__main__":
    unittest.main()
