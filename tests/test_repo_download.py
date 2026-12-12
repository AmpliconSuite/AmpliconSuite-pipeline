import contextlib
import hashlib
import http.server
import io
import os
import tarfile
import tempfile
import threading
import unittest
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from paalib import repo_downloader

FASTA = "ref.fa"
BWA_EXTS = (".amb", ".ann", ".bwt", ".pac", ".sa")


class _QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


def _add(tar, name, data=b"", mtime=1600000000):
    info = tarfile.TarInfo(name)
    info.size = len(data)
    info.mtime = mtime
    info.mode = 0o664
    tar.addfile(info, io.BytesIO(data))


def _write_bundle(path, ref_dir, files, extra=None):
    """Write a bundle with ref_dir/<name> for each item of files; extra(tar) may add odd members."""
    with tarfile.open(path, "w:gz") as tar:
        info = tarfile.TarInfo(ref_dir)
        info.type = tarfile.DIRTYPE
        info.mode = 0o775
        tar.addfile(info)
        for name, data in files.items():
            _add(tar, ref_dir + "/" + name, data)
        if extra:
            extra(tar)
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def _repo_files(version):
    return {
        "file_list.txt": ("fa_file " + FASTA + "\n").encode(),
        FASTA: b">chr1\nACGT\n",
        "conserved.bed": ("chr1\t0\t" + version + "\n").encode(),
    }


class InstallRepoTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.server_dir = Path(tmp.name) / "server"
        self.repo = Path(tmp.name) / "repo"
        self.server_dir.mkdir()
        self.repo.mkdir()

        handler = partial(_QuietHandler, directory=str(self.server_dir))
        self.httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()
        self.addCleanup(self.httpd.server_close)
        self.addCleanup(self.httpd.shutdown)
        url = "http://127.0.0.1:{}/".format(self.httpd.server_address[1])
        patcher = patch.object(repo_downloader, "DATA_REPO_BASE_URL", url)
        patcher.start()
        self.addCleanup(patcher.stop)

    def _publish(self, variant, files=None, extra=None, md5=None):
        ref_dir = variant.replace("_indexed", "")
        real_md5 = _write_bundle(self.server_dir / (variant + ".tar.gz"), ref_dir,
                                 files if files is not None else _repo_files("v2"), extra)
        (self.server_dir / (variant + "_md5sum.txt")).write_text(
            (md5 or real_md5) + "  /release/" + variant + ".tar.gz\n")
        return real_md5

    def _install(self, variant):
        with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()):
            repo_downloader.install_repo(str(self.repo) + "/", variant)
        return out.getvalue()

    def _install_old_version(self, variant="GRCh38", extra_files=()):
        """An installed v1 repo, as an earlier download left it, plus coverage.stats at the top."""
        ref_dir = self.repo / variant.replace("_indexed", "")
        ref_dir.mkdir()
        for name, data in _repo_files("v1").items():
            (ref_dir / name).write_bytes(data)
            os.utime(ref_dir / name, (1600000000, 1600000000))
        for name in extra_files:
            (ref_dir / name).write_text("old")
        (self.repo / (variant + "_md5sum.txt")).write_text("0" * 32 + "  old\n")
        (self.repo / "coverage.stats").write_text("sample 30.0\n")

    def _leftovers(self):
        return sorted(p.name for p in self.repo.iterdir() if p.name.startswith(".GRCh38"))

    def test_fresh_install(self):
        md5 = self._publish("GRCh38")
        out = self._install("GRCh38")

        self.assertEqual((self.repo / "GRCh38" / "conserved.bed").read_text(), "chr1\t0\tv2\n")
        self.assertTrue((self.repo / "GRCh38_md5sum.txt").read_text().startswith(md5))
        self.assertEqual(oct((self.repo / "GRCh38" / FASTA).stat().st_mode & 0o777), "0o664")
        self.assertEqual(self._leftovers(), [])
        self.assertIn("Installed GRCh38", out)

    def test_update_replaces_the_whole_folder(self):
        self._install_old_version(extra_files=["stale.bed"] + [FASTA + e for e in BWA_EXTS])
        (self.repo / "GRCh38_indexed_md5sum.txt").write_text("f" * 32 + "  older indexed\n")
        md5 = self._publish("GRCh38")

        out = self._install("GRCh38")

        ref_dir = self.repo / "GRCh38"
        self.assertEqual((ref_dir / "conserved.bed").read_text(), "chr1\t0\tv2\n")
        self.assertEqual(sorted(p.name for p in ref_dir.iterdir()), sorted(_repo_files("v2")))
        self.assertIn("Removed 6 file(s)", out)
        self.assertTrue((self.repo / "GRCh38_md5sum.txt").read_text().startswith(md5))
        # The indexed md5 described the old folder, which now has the unindexed version.
        self.assertFalse((self.repo / "GRCh38_indexed_md5sum.txt").exists())
        self.assertEqual((self.repo / "coverage.stats").read_text(), "sample 30.0\n")
        self.assertEqual(self._leftovers(), [])

    def test_md5_mismatch_leaves_installed_repo_unchanged(self):
        self._install_old_version()
        self._publish("GRCh38", md5="1" * 32)

        with self.assertRaisesRegex(repo_downloader.RepoDownloadError, "published md5"):
            self._install("GRCh38")

        self.assertEqual((self.repo / "GRCh38" / "conserved.bed").read_text(), "chr1\t0\tv1\n")
        self.assertTrue((self.repo / "GRCh38_md5sum.txt").read_text().startswith("0" * 32))
        self.assertEqual(self._leftovers(), [])

    def test_missing_bundle_leaves_installed_repo_unchanged(self):
        self._install_old_version()
        self._publish("GRCh38")
        (self.server_dir / "GRCh38.tar.gz").unlink()

        with self.assertRaises(repo_downloader.RepoDownloadError):
            self._install("GRCh38")

        self.assertEqual((self.repo / "GRCh38" / "conserved.bed").read_text(), "chr1\t0\tv1\n")
        self.assertEqual(self._leftovers(), [])

    def test_member_outside_the_reference_folder_is_refused(self):
        self._publish("GRCh38", extra=lambda tar: _add(tar, "GRCh38/../escaped.txt", b"x"))

        with self.assertRaisesRegex(repo_downloader.RepoDownloadError, "unexpected path"):
            self._install("GRCh38")

        self.assertFalse((self.repo / "escaped.txt").exists())
        self.assertFalse((self.repo / "GRCh38").exists())
        self.assertFalse((self.repo / "GRCh38_md5sum.txt").exists())
        self.assertEqual(self._leftovers(), [])

    def test_link_member_is_refused(self):
        def add_link(tar):
            info = tarfile.TarInfo("GRCh38/link")
            info.type = tarfile.SYMTYPE
            info.linkname = "/etc/passwd"
            tar.addfile(info)

        self._publish("GRCh38", extra=add_link)

        with self.assertRaisesRegex(repo_downloader.RepoDownloadError, "link or special file"):
            self._install("GRCh38")

        self.assertFalse((self.repo / "GRCh38").exists())

    def test_bundle_without_file_list_is_refused(self):
        files = _repo_files("v2")
        del files["file_list.txt"]
        self._publish("GRCh38", files=files)

        with self.assertRaisesRegex(repo_downloader.RepoDownloadError, "file_list.txt"):
            self._install("GRCh38")

    def test_old_copy_left_by_an_interrupted_swap_is_restored_first(self):
        self._install_old_version()
        os.rename(self.repo / "GRCh38", self.repo / ".GRCh38.old")
        self._publish("GRCh38", md5="1" * 32)

        with self.assertRaises(repo_downloader.RepoDownloadError):
            self._install("GRCh38")

        self.assertEqual((self.repo / "GRCh38" / "conserved.bed").read_text(), "chr1\t0\tv1\n")
        self.assertEqual(self._leftovers(), [])

    def test_indexed_variant_installs_into_the_plain_folder(self):
        self._install_old_version()
        files = _repo_files("v2")
        files.update({FASTA + e: b"bundled" for e in BWA_EXTS})
        md5 = self._publish("GRCh38_indexed", files=files)

        self._install("GRCh38_indexed")

        self.assertEqual((self.repo / "GRCh38" / (FASTA + ".bwt")).read_text(), "bundled")
        self.assertTrue((self.repo / "GRCh38_indexed_md5sum.txt").read_text().startswith(md5))
        self.assertFalse((self.repo / "GRCh38_md5sum.txt").exists())

    def test_too_little_space_stops_before_downloading(self):
        self._publish("GRCh38")
        with patch("shutil.disk_usage", return_value=SimpleNamespace(total=100, used=90, free=10)):
            with self.assertRaisesRegex(repo_downloader.RepoDownloadError, "Not enough free space"):
                self._install("GRCh38")

        self.assertFalse((self.repo / "GRCh38").exists())
        self.assertEqual(self._leftovers(), [])


class HandleRepoDownloadTests(unittest.TestCase):
    def _run(self, variants):
        args = SimpleNamespace(download_repo=variants)
        with patch.object(repo_downloader, "install_repo"), \
                contextlib.redirect_stdout(io.StringIO()) as out, self.assertRaises(SystemExit) as stop:
            repo_downloader.handle_repo_download(args, "/repo/")
        self.assertEqual(stop.exception.code, 0)
        return out.getvalue().strip().splitlines()

    def test_unindexed_download_ends_with_a_pointer_to_the_indexed_version(self):
        lines = self._run(["GRCh38", "mm10_indexed"])
        self.assertIn("download GRCh38_indexed instead", lines[-1])
        self.assertNotIn("mm10", lines[-1])

    def test_no_pointer_when_the_indexed_version_was_downloaded(self):
        for variants in (["GRCh38_indexed"], ["GRCh38", "GRCh38_indexed"]):
            self.assertNotIn("BWA index", "\n".join(self._run(variants)))

    def test_failure_exits_nonzero(self):
        args = SimpleNamespace(download_repo=["GRCh38", "hg19"])
        with patch.object(repo_downloader, "install_repo",
                          side_effect=repo_downloader.RepoDownloadError("boom")) as install, \
                contextlib.redirect_stderr(io.StringIO()) as err:
            with self.assertRaises(SystemExit) as stop:
                repo_downloader.handle_repo_download(args, "/repo/")

        self.assertEqual(stop.exception.code, 1)
        self.assertIn("boom", err.getvalue())
        install.assert_called_once()


if __name__ == "__main__":
    unittest.main()
