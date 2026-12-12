import tempfile
import unittest
from pathlib import Path

from paalib import repo_downloader


class LogRepoVersionTests(unittest.TestCase):
    def _repo(self, tmpdir, md5_files=(), last_updated=None):
        repo = Path(tmpdir)
        (repo / "GRCh38").mkdir()
        for name, md5 in md5_files:
            (repo / name).write_text(md5 + "  /nucleus/libs/AmpliconArchitect/release/indexed/x.tar.gz\n")
        if last_updated:
            (repo / "GRCh38" / "last_updated.txt").write_text(last_updated + "\n")
        return str(repo) + "/"

    def test_indexed_bundle_is_reported_with_md5_and_date(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            repo = self._repo(tmpdir, [("GRCh38_indexed_md5sum.txt", "918846bc60bbdc83151b6fb5a58d285e")],
                              "Sat Dec 12 12:10:03 AM PST 2026")
            with self.assertLogs(level="INFO") as logs:
                info = repo_downloader.log_repo_version(repo, "GRCh38")
        self.assertEqual(info, {"AA_data_repo_bundle": "GRCh38_indexed",
                                "AA_data_repo_md5": "918846bc60bbdc83151b6fb5a58d285e",
                                "AA_data_repo_last_updated": "Sat Dec 12 12:10:03 AM PST 2026"})
        text = "\n".join(logs.output)
        self.assertIn("GRCh38 data repo constructed on Sat Dec 12 12:10:03 AM PST 2026", text)
        self.assertIn("Data repo version: GRCh38_indexed md5 918846bc60bbdc83151b6fb5a58d285e", text)

    def test_unindexed_bundle(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            repo = self._repo(tmpdir, [("GRCh38_md5sum.txt", "97e7994b70329983133ac217c3f85bb9")])
            with self.assertLogs(level="INFO"):
                info = repo_downloader.log_repo_version(repo, "GRCh38")
        self.assertEqual(info["AA_data_repo_bundle"], "GRCh38")
        self.assertEqual(info["AA_data_repo_md5"], "97e7994b70329983133ac217c3f85bb9")
        self.assertEqual(info["AA_data_repo_last_updated"], "NA")

    def test_repo_without_md5_is_reported_as_unknown(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            repo = self._repo(tmpdir, last_updated="Fri Jun 26 08:43:33 PM PDT 2026")
            with self.assertLogs(level="INFO") as logs:
                info = repo_downloader.log_repo_version(repo, "GRCh38")
        self.assertEqual(info["AA_data_repo_md5"], "NA")
        self.assertEqual(info["AA_data_repo_bundle"], "NA")
        self.assertIn("Data repo version: unknown", "\n".join(logs.output))


if __name__ == "__main__":
    unittest.main()
