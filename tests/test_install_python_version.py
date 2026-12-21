import os
import subprocess
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]


class InstallPythonVersionTests(unittest.TestCase):
    """install.sh must stop before installing anything when python3 is older than 3.9."""

    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.tmpdir = Path(self._tmpdir.name)
        self.fake_bin = self.tmpdir / "bin"
        self.fake_bin.mkdir()
        self.home = self.tmpdir / "home"
        self.home.mkdir()
        self.pip_log = self.tmpdir / "pip.log"
        fake_python = self.fake_bin / "python3"
        fake_python.write_text(
            "#!/bin/sh\n"
            "case \"$*\" in\n"
            "  --version) echo \"Python 3.8.18\" ;;\n"
            "  *version_info*) exit 1 ;;\n"
            "  *) echo \"$*\" >> \"$PIP_LOG\" ;;\n"
            "esac\n"
            "exit 0\n"
        )
        fake_python.chmod(0o755)

    def tearDown(self):
        self._tmpdir.cleanup()

    def test_full_install_rejects_python_38(self):
        env = os.environ.copy()
        env.update({
            "PATH": str(self.fake_bin) + os.pathsep + env.get("PATH", ""),
            "HOME": str(self.home),
            "PIP_LOG": str(self.pip_log),
        })
        result = subprocess.run(
            ["bash", str(REPO_ROOT / "install.sh")],
            cwd=self.tmpdir,
            env=env,
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("requires Python 3.9 or newer", result.stderr)
        self.assertIn("Python 3.8.18", result.stderr)
        self.assertFalse(self.pip_log.exists(), "install.sh ran python3 for more than the version check")
        self.assertEqual(list(self.home.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
