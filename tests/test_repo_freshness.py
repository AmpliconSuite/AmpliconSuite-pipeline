import os
import stat
import tempfile
import unittest
from unittest import mock

from paalib import repo_downloader as rd


class RepoCheckCacheTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.repo = self.tmp.name + "/"
        with open(os.path.join(self.repo, "GRCh38_md5sum.txt"), "w") as f:
            f.write("abc123  GRCh38.tar.gz\n")

    def tearDown(self):
        self.tmp.cleanup()

    def cache_path(self):
        return os.path.join(self.repo, rd.REPO_CHECK_CACHE_NAME)

    def test_write_then_read_round_trip(self):
        rd._write_check_cache(self.repo, {"GRCh38": ("ok", "abc123", 100.0)})
        self.assertEqual(rd._read_check_cache(self.repo), {"GRCh38": ("ok", "abc123", 100.0)})
        self.assertEqual(stat.S_IMODE(os.stat(self.cache_path()).st_mode), 0o664)

    def test_write_leaves_no_temp_files(self):
        rd._write_check_cache(self.repo, {"GRCh38": ("ok", "abc123", 100.0)})
        leftovers = [n for n in os.listdir(self.repo) if n.startswith(rd.REPO_CHECK_CACHE_NAME + ".")]
        self.assertEqual(leftovers, [])

    def test_existing_unwritable_cache_file_is_replaced(self):
        # Stands in for a cache file left by another user: the file is read-only, the directory is writable.
        with open(self.cache_path(), "w") as f:
            f.write("GRCh38 ok old 1.0\n")
        os.chmod(self.cache_path(), 0o444)
        rd._write_check_cache(self.repo, {"GRCh38": ("ok", "abc123", 2.0)})
        self.assertEqual(rd._read_check_cache(self.repo), {"GRCh38": ("ok", "abc123", 2.0)})

    def test_read_only_repo_is_ignored(self):
        os.chmod(self.repo, 0o555)
        try:
            rd._write_check_cache(self.repo, {"GRCh38": ("ok", "abc123", 2.0)})
        finally:
            os.chmod(self.repo, 0o755)
        self.assertFalse(os.path.exists(self.cache_path()))

    def test_up_to_date_repo_is_cached(self):
        with mock.patch.object(rd, "_fetch_remote_md5", return_value="abc123") as fetch:
            rd.check_repo_freshness(self.repo, "GRCh38")
            rd.check_repo_freshness(self.repo, "GRCh38")
        self.assertEqual(fetch.call_count, 1)
        self.assertEqual(rd._read_check_cache(self.repo)["GRCh38"][:2], ("ok", "abc123"))

    def test_out_of_date_repo_warns_every_run(self):
        with mock.patch.object(rd, "_fetch_remote_md5", return_value="def456") as fetch:
            with self.assertLogs(level="WARNING") as logs:
                rd.check_repo_freshness(self.repo, "GRCh38")
                rd.check_repo_freshness(self.repo, "GRCh38")
        self.assertEqual(fetch.call_count, 2)
        self.assertEqual(sum("OUT OF DATE" in m for m in logs.output), 2)

    def test_strict_out_of_date_repo_exits(self):
        with mock.patch.object(rd, "_fetch_remote_md5", return_value="def456"):
            with self.assertLogs(level="ERROR"), self.assertRaises(SystemExit):
                rd.check_repo_freshness(self.repo, "GRCh38", strict=True)


if __name__ == "__main__":
    unittest.main()
