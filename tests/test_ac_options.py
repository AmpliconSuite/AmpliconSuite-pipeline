import argparse
import importlib.util
import json
import logging
import os
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("AC_SRC", str(REPO_ROOT))

from paalib import ac_options  # noqa: E402
import GroupedAnalysisAmpSuite as grouped  # noqa: E402

SPEC = importlib.util.spec_from_file_location("ampsuite_pipeline_ac", REPO_ROOT / "AmpliconSuite-pipeline.py")
PIPELINE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PIPELINE)

AC_21_HELP = "--jobs --bfb_threads --no_results_table --config --no_known_false_filter --bfb_solver"
AC_20_HELP = "--jobs --bfb_threads --no_results_table --config"


def parse(argv):
    parser = argparse.ArgumentParser()
    ac_options.add_ac_arguments(parser)
    return parser.parse_args(argv)


class ParsingTests(unittest.TestCase):
    def test_defaults_request_nothing(self):
        args = parse([])
        self.assertEqual(ac_options.requested_ac_options(args), {})
        self.assertEqual(ac_options.ac_option_args({}, ""), [])

    def test_requested_options_become_ac_flags(self):
        args = parse(["--AC_config", "/x/cfg.json", "--no_known_false_filter", "--bfb_solver", "cbc"])
        requested = ac_options.requested_ac_options(args)
        self.assertEqual(ac_options.ac_option_args(requested, AC_21_HELP),
                         ["--config", "/x/cfg.json", "--no_known_false_filter", "--bfb_solver", "cbc"])

    def test_bfb_solver_choices(self):
        with self.assertRaises(SystemExit), unittest.mock.patch("sys.stderr"):
            parse(["--bfb_solver", "clarabel"])

    def test_missing_ac_flag_names_flag_and_version(self):
        requested = {"no_known_false_filter": True, "bfb_solver": "gurobi"}
        with self.assertRaises(ac_options.ACOptionError) as ctx:
            ac_options.ac_option_args(requested, AC_20_HELP)
        message = str(ctx.exception)
        self.assertIn("--no_known_false_filter", message)
        self.assertIn("--bfb_solver", message)
        self.assertIn("2.1.0", message)

    def test_config_path_made_absolute_and_checked(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg = Path(tmp) / "cfg.json"
            cfg.write_text("{}")
            args = parse(["--AC_config", os.path.relpath(cfg)])
            ac_options.validate_ac_config_path(args)
            self.assertEqual(args.AC_config, os.path.realpath(cfg))

            args = parse(["--AC_config", str(Path(tmp) / "missing.json")])
            with self.assertRaises(ac_options.ACOptionError):
                ac_options.validate_ac_config_path(args)


class KnownFalseListTests(unittest.TestCase):
    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmpdir.cleanup)
        self.ac_src = Path(self._tmpdir.name)
        resources = self.ac_src / "ampclasslib" / "resources"
        resources.mkdir(parents=True)
        (resources / "known_false_events_GRCh38.tsv").write_text(
            "#list_version\t1.2\n#reference\tGRCh38\nevent_id\tregion\n1\tchr1:1-2\n")
        (resources / "known_false_events_GRCh37.tsv").write_text("#list_version\t1.0\nevent_id\n")

    def test_list_version_by_reference(self):
        src = str(self.ac_src)
        self.assertEqual(ac_options.known_false_list(src, "GRCh38", False), "GRCh38 1.2")
        self.assertEqual(ac_options.known_false_list(src, "GRCh38_viral", False), "GRCh38 1.2")
        self.assertEqual(ac_options.known_false_list(src, "hg19", False), "GRCh37 1.0")
        self.assertEqual(ac_options.known_false_list(src, "mm10", False), "NA")

    def test_disabled_and_older_ac(self):
        self.assertEqual(ac_options.known_false_list(str(self.ac_src), "GRCh38", True), "off")
        self.assertEqual(ac_options.known_false_list(str(self.ac_src / "nowhere"), "GRCh38", False), "NA")

    def test_metadata_fields(self):
        meta = ac_options.ac_metadata({"bfb_solver": "cbc"}, str(self.ac_src), "GRCh38")
        self.assertEqual(meta, {"AC_config_file": "NA", "AC_bfb_solver": "cbc",
                                "AC_known_false_list": "GRCh38 1.2"})


class ContainerTests(unittest.TestCase):
    def test_config_is_mounted_read_only_under_fixed_folder(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg = Path(tmp) / "my cfg.json"
            cfg.write_text("{}")
            args = parse(["--AC_config", str(cfg), "--bfb_solver", "mosek", "--no_known_false_filter"])
            argstring, mount = ac_options.container_ac_options(args)
            self.assertEqual(mount, (os.path.realpath(cfg), "/home/ac_config/my cfg.json"))
            self.assertIn("--no_known_false_filter", argstring)
            self.assertIn("--bfb_solver mosek", argstring)

    def test_no_options_no_mount(self):
        self.assertEqual(ac_options.container_ac_options(parse([])), ("", None))


class GroupedArgstringTests(unittest.TestCase):
    def test_ac_options_not_forwarded_to_per_sample_runs(self):
        argstring = grouped.make_base_argstring({"ref": "GRCh38", "AC_config": "/x.json",
                                                 "no_known_false_filter": True, "bfb_solver": "cbc"})
        self.assertIn("--ref GRCh38", argstring)
        for flag in ("--AC_config", "--no_known_false_filter", "--bfb_solver"):
            self.assertNotIn(flag, argstring)


class SingleSampleRunACTests(unittest.TestCase):
    """run_AC passes the options through, records them, and reports AC's exit code."""

    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmpdir.cleanup)
        root = Path(self._tmpdir.name)
        self.ac_src = root / "ac"
        (self.ac_src / "ampclasslib" / "resources").mkdir(parents=True)
        (self.ac_src / "ampclasslib" / "resources" / "known_false_events_GRCh38.tsv").write_text(
            "#list_version\t1.2\nevent_id\n")
        self.aa_dir = root / "s_AA_results"
        self.aa_dir.mkdir()
        self.ac_out = str(root / "s_classification") + "/"
        os.mkdir(self.ac_out)
        self._write(self.ac_src / "make_input.sh",
                    "#!/bin/sh\nprintf 's\\ta_cycles.txt\\ta_graph.txt\\n' > \"$2.input\"\n")
        self._write(self.ac_src / "amplicon_classifier.py", """#!/usr/bin/env python3
import os, sys
if '--help' in sys.argv:
    print(os.environ.get('MOCK_AC_HELP', ''))
    sys.exit(0)
if '--version' in sys.argv:
    print('2.1.0')
    sys.exit(0)
prefix = sys.argv[sys.argv.index('-o') + 1]
with open(prefix + '_invocation.txt', 'w') as f:
    f.write(' '.join(sys.argv[1:]))
sys.exit(int(os.environ.get('MOCK_AC_EXIT', '0')))
""")
        PIPELINE.PY3_PATH = sys.executable
        PIPELINE.metadata_dict.clear()
        PIPELINE.sample_info_dict.clear()
        logging.disable(logging.CRITICAL)
        self.addCleanup(logging.disable, logging.NOTSET)

    @staticmethod
    def _write(path, text):
        path.write_text(text)
        path.chmod(0o755)

    def _run(self, argv, help_text=AC_21_HELP, exit_code=0):
        PIPELINE.args = argparse.Namespace(nthreads=4, **vars(parse(argv)))
        env = {"MOCK_AC_HELP": help_text, "MOCK_AC_EXIT": str(exit_code)}
        with unittest.mock.patch.dict(os.environ, env):
            return PIPELINE.run_AC(str(self.aa_dir) + "/", "s", "GRCh38", self.ac_out, str(self.ac_src))

    def test_options_reach_ac_and_metadata(self):
        self.assertTrue(self._run(["--no_known_false_filter", "--bfb_solver", "cbc"]))
        invocation = Path(self.ac_out + "s_invocation.txt").read_text()
        self.assertIn("--no_known_false_filter", invocation)
        self.assertIn("--bfb_solver cbc", invocation)
        self.assertEqual(PIPELINE.metadata_dict["AC_bfb_solver"], "cbc")
        self.assertEqual(PIPELINE.metadata_dict["AC_known_false_list"], "off")

    def test_defaults_add_nothing(self):
        self.assertTrue(self._run([]))
        invocation = Path(self.ac_out + "s_invocation.txt").read_text()
        self.assertNotIn("--bfb_solver", invocation)
        self.assertNotIn("--config", invocation)
        self.assertEqual(PIPELINE.metadata_dict["AC_known_false_list"], "GRCh38 1.2")

    def test_ac_failure_is_returned(self):
        self.assertFalse(self._run([], exit_code=1))

    def test_older_ac_stops_with_clear_error(self):
        with self.assertRaises(SystemExit):
            self._run(["--bfb_solver", "gurobi"], help_text=AC_20_HELP)


class GroupedRunACTests(unittest.TestCase):
    def test_options_reach_combined_ac(self):
        # Reuse the grouped test fixture, with a mock AC that knows the 2.1 flags.
        from test_grouped_analysis_ac import GroupedAnalysisACTests
        fixture = GroupedAnalysisACTests("test_combined_ac_failure_is_reported")
        fixture.setUp()
        self.addCleanup(fixture.tearDown)
        script = (fixture.ac_src / "amplicon_classifier.py")
        script.write_text(script.read_text().replace(
            "print('--jobs --bfb_threads --no_results_table')", "print('{}')".format(AC_21_HELP)))
        with unittest.mock.patch("sys.stdout"):
            prefix = grouped.run_grouped_ac(
                fixture.sample_lines, fixture.grouped_seeds, str(fixture.output_dir), str(fixture.group_input),
                "GRCh38", 4, sys.executable, str(fixture.ac_src), {"bfb_solver": "mosek"})
        self.assertIn("--bfb_solver mosek", Path(prefix + "_invocation.txt").read_text())
        run_metadata = json.loads((fixture.output_dir / "sample_a" / "sample_a_run_metadata.json").read_text())
        self.assertEqual(run_metadata["AC_bfb_solver"], "mosek")
        self.assertEqual(run_metadata["AC_known_false_list"], "NA")

    def test_older_ac_fails_combined_stage(self):
        from test_grouped_analysis_ac import GroupedAnalysisACTests
        fixture = GroupedAnalysisACTests("test_combined_ac_failure_is_reported")
        fixture.setUp()
        self.addCleanup(fixture.tearDown)
        with self.assertRaisesRegex(RuntimeError, "--no_known_false_filter"), unittest.mock.patch("sys.stdout"):
            grouped.run_grouped_ac(
                fixture.sample_lines, fixture.grouped_seeds, str(fixture.output_dir), str(fixture.group_input),
                "GRCh38", 4, sys.executable, str(fixture.ac_src), {"no_known_false_filter": True})


if __name__ == "__main__":
    unittest.main()
