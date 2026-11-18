import importlib.util
import logging
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("ampsuite_pipeline", REPO_ROOT / "AmpliconSuite-pipeline.py")
PIPELINE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PIPELINE)

CNS_HEADER = "chromosome\tstart\tend\tgene\tlog2\tdepth\tprobes\tweight\n"
CNS_ROWS = "chr1\t0\t1000\t-\t0.0\t30\t10\t1\nchr1\t1000\t2000\t-\t2.0\t90\t10\t1\n"


class CnvkitBedNamingTests(unittest.TestCase):
    """CNV_CALLS beds take the sample name; BAM stem and sample name differ (IP345_recal.bam, -s IP345)."""

    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmpdir.cleanup)
        self.dir = self._tmpdir.name + "/IP345_cnvkit_output/"
        Path(self.dir).mkdir()
        (Path(self.dir) / "IP345_recal.cns").write_text(CNS_HEADER + CNS_ROWS)

    def test_bed_is_named_after_sample(self):
        bed = PIPELINE.convert_cnvkit_cns_to_bed(self.dir, "IP345_recal", out_prefix="IP345")
        self.assertEqual(bed, self.dir + "IP345_CNV_CALLS.bed")
        self.assertTrue(Path(bed).is_file())
        self.assertFalse((Path(self.dir) / "IP345_recal_CNV_CALLS.bed").exists())
        rows = [line.split("\t") for line in Path(bed).read_text().splitlines()]
        self.assertEqual([float(r[4]) for r in rows], [2.0, 8.0])

    def test_raw_cnvkit_files_keep_bam_stem(self):
        PIPELINE.convert_cnvkit_cns_to_bed(self.dir, "IP345_recal", out_prefix="IP345")
        self.assertTrue((Path(self.dir) / "IP345_recal.cns").is_file())

    def test_rescaled_cns_is_read_by_bam_stem(self):
        (Path(self.dir) / "IP345_recal_rescaled.cns").write_text(CNS_HEADER + "chr1\t0\t1000\t-\t1.0\t30\t10\t1\n")
        bed = PIPELINE.convert_cnvkit_cns_to_bed(self.dir, "IP345_recal", rescaled=True, out_prefix="IP345")
        self.assertEqual(bed, self.dir + "IP345_CNV_CALLS.bed")
        self.assertEqual(float(Path(bed).read_text().split("\t")[4]), 4.0)

    def test_user_supplied_cns_file(self):
        user_cns = self._tmpdir.name + "/mine.cns"
        Path(user_cns).write_text(CNS_HEADER + CNS_ROWS)
        bed = PIPELINE.convert_cnvkit_cns_to_bed(self.dir, "IP345_recal", cnsfile=user_cns, nofilter=True,
                                                 out_prefix="IP345")
        self.assertEqual(bed, self.dir + "IP345_CNV_CALLS.bed")

    def test_default_prefix_is_unchanged_behaviour(self):
        bed = PIPELINE.convert_cnvkit_cns_to_bed(self.dir, "IP345_recal")
        self.assertEqual(bed, self.dir + "IP345_recal_CNV_CALLS.bed")

    def test_matching_bam_stem_and_sample_name(self):
        (Path(self.dir) / "IP345.cns").write_text(CNS_HEADER + CNS_ROWS)
        with self.assertNoLogs(level=logging.WARNING):
            bed = PIPELINE.convert_cnvkit_cns_to_bed(self.dir, "IP345", out_prefix="IP345")
        self.assertEqual(bed, self.dir + "IP345_CNV_CALLS.bed")

    def test_rerun_keeps_old_named_bed_and_warns(self):
        old = Path(self.dir) / "IP345_recal_CNV_CALLS.bed"
        old.write_text("chr1\t0\t1000\tCNVkit\t2.0\n")
        with self.assertLogs(level=logging.WARNING) as logs:
            bed = PIPELINE.convert_cnvkit_cns_to_bed(self.dir, "IP345_recal", out_prefix="IP345")
        self.assertEqual(old.read_text(), "chr1\t0\t1000\tCNVkit\t2.0\n")
        self.assertTrue(Path(bed).is_file())
        self.assertIn("IP345_recal_CNV_CALLS.bed", logs.output[0])


if __name__ == "__main__":
    unittest.main()
