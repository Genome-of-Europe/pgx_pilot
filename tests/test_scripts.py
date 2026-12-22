"""Unit tests for pipeline helper scripts."""

import os
import sys
import tempfile
import unittest

import pandas as pd

# Ensure repository root is on sys.path
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from scripts.calculate_pgx_stats import aggregate_pgx_stats  # noqa: E402
from scripts.chr_rename_map import check_for_chr  # noqa: E402
from scripts.extract_pgx_samples import extract_sample_dfs  # noqa: E402
from scripts.generate_groups import generate_genomics_metadata  # noqa: E402
from scripts.generate_sex_map import generate_sex_map  # noqa: E402
from scripts.preprocess_vcf_for_pypgx import (  # noqa: E402
    preprocess_vcf_for_pypgx,
)
from scripts.tag_variant_qc import (  # noqa: E402
    _extract_scalar,
    tag_variant_qc,
)
from utils.vcf import vcf_format_from_output_type  # noqa: E402


class TestMetadataParsing(unittest.TestCase):
    """Test header detection and parsing in metadata scripts."""

    def test_headerless_file_with_id_substring_in_sample(self):
        """Ensure sample IDs with 'id' or 'sample' are not taken as headers."""
        data = "patient_id_01\tM\tPT\nsample_id_02\tF\tES\nnormal_03\t1\tFR\n"
        with (
            tempfile.NamedTemporaryFile("w", delete=False) as f_in,
            tempfile.NamedTemporaryFile("w", delete=False) as f_groups,
            tempfile.NamedTemporaryFile("w", delete=False) as f_sex,
        ):
            f_in.write(data)
            in_path = f_in.name
            groups_path = f_groups.name
            sex_path = f_sex.name

        try:
            generate_genomics_metadata(in_path, groups_path)
            generate_sex_map(in_path, sex_path)

            groups_df = pd.read_csv(groups_path, sep="\t", header=None)
            sex_df = pd.read_csv(sex_path, sep="\t", header=None)

            # All 3 samples must be present, especially patient_id_01
            self.assertEqual(len(groups_df), 3)
            self.assertEqual(len(sex_df), 3)
            self.assertEqual(groups_df.iloc[0, 0], "patient_id_01")
            self.assertEqual(sex_df.iloc[0, 0], "patient_id_01")
            self.assertEqual(sex_df.iloc[0, 1], "M")
            self.assertEqual(sex_df.iloc[1, 1], "F")
            self.assertEqual(sex_df.iloc[2, 1], "M")
        finally:
            os.remove(in_path)
            os.remove(groups_path)
            os.remove(sex_path)

    def test_standard_header_file(self):
        """Ensure explicit headers are recognized and excluded from data rows."""
        data = "Sample_ID\tSex\tCountry_Code\nHG001\tFEMALE\tDE\nHG002\tMALE\tIT\n"
        with (
            tempfile.NamedTemporaryFile("w", delete=False) as f_in,
            tempfile.NamedTemporaryFile("w", delete=False) as f_groups,
            tempfile.NamedTemporaryFile("w", delete=False) as f_sex,
        ):
            f_in.write(data)
            in_path = f_in.name
            groups_path = f_groups.name
            sex_path = f_sex.name

        try:
            generate_genomics_metadata(in_path, groups_path)
            generate_sex_map(in_path, sex_path)

            groups_df = pd.read_csv(groups_path, sep="\t", header=None)
            sex_df = pd.read_csv(sex_path, sep="\t", header=None)

            self.assertEqual(len(groups_df), 2)
            self.assertEqual(len(sex_df), 2)
            self.assertEqual(sex_df.iloc[0, 0], "HG001")
            self.assertEqual(sex_df.iloc[0, 1], "F")
            self.assertEqual(sex_df.iloc[1, 0], "HG002")
            self.assertEqual(sex_df.iloc[1, 1], "M")
        finally:
            os.remove(in_path)
            os.remove(groups_path)
            os.remove(sex_path)

    def test_leading_zero_sample_ids_and_na_country_code(self):
        """Preserve leading zeros in numeric sample IDs and ISO 'NA' country code."""
        data = "sample_id\tsex\tcountry_code\n00123\tM\tNA\n00456\tF\tPT\n"
        with (
            tempfile.NamedTemporaryFile("w", delete=False) as f_in,
            tempfile.NamedTemporaryFile("w", delete=False) as f_groups,
            tempfile.NamedTemporaryFile("w", delete=False) as f_sex,
        ):
            f_in.write(data)
            in_path = f_in.name
            groups_path = f_groups.name
            sex_path = f_sex.name

        try:
            generate_genomics_metadata(in_path, groups_path)
            generate_sex_map(in_path, sex_path)

            groups_df = pd.read_csv(
                groups_path, sep="\t", header=None, dtype=str, keep_default_na=False
            )
            sex_df = pd.read_csv(
                sex_path, sep="\t", header=None, dtype=str, keep_default_na=False
            )

            self.assertEqual(groups_df.iloc[0, 0], "00123")
            self.assertEqual(groups_df.iloc[0, 1], "NA,M,NA_M")
            self.assertEqual(groups_df.iloc[1, 0], "00456")
            self.assertEqual(groups_df.iloc[1, 1], "PT,F,PT_F")
            self.assertEqual(sex_df.iloc[0, 0], "00123")
            self.assertEqual(sex_df.iloc[0, 1], "M")
            self.assertEqual(sex_df.iloc[1, 0], "00456")
            self.assertEqual(sex_df.iloc[1, 1], "F")
        finally:
            os.remove(in_path)
            os.remove(groups_path)
            os.remove(sex_path)

    def test_extract_sample_dfs_preserves_leading_zero_ids(self):
        """Ensure extract_sample_dfs preserves numeric sample IDs with leading zeros."""
        import zipfile

        tsv_content = (
            "\tGenotype\tPhenotype\n"
            "00123\t*1/*2\tIntermediate Metabolizer\n"
            "00456\t*1/*1\tNormal Metabolizer\n"
        )
        with tempfile.NamedTemporaryFile(suffix=".zip", delete=False) as f_zip:
            zip_path = f_zip.name

        try:
            with zipfile.ZipFile(zip_path, "w") as zf:
                zf.writestr("results/data.tsv", tsv_content)

            df_al, df_gt, df_ph = extract_sample_dfs(zip_path, "CYP2C19")
            self.assertEqual(df_gt["Sample"].tolist(), ["00123", "00456"])
            self.assertEqual(df_ph["Sample"].tolist(), ["00123", "00456"])
            self.assertEqual(
                df_al["Sample"].tolist(), ["00123", "00123", "00456", "00456"]
            )
        finally:
            if os.path.exists(zip_path):
                os.remove(zip_path)


class TestSnakefileSafety(unittest.TestCase):
    """Verify Snakefile strict shell error handling and configuration hygiene."""

    def test_snakefile_strict_mode_and_no_unchecked_process_sub(self):
        """Ensure shell.prefix restores set -euo pipefail and avoids tee >(...)."""
        snakefile_path = os.path.join(REPO_ROOT, "Snakefile")
        with open(snakefile_path, "r") as f:
            content = f.read()

        self.assertIn("set -euo pipefail", content)
        self.assertNotIn("tee >(", content)

    def test_snakefile_pypgx_clamps_java_threads(self):
        """Ensure Snakefile.pypgx clamps Beagle JVM processors."""
        pypgx_path = os.path.join(REPO_ROOT, "Snakefile.pypgx")
        with open(pypgx_path, "r") as f:
            content = f.read()

        self.assertIn("JAVA_TOOL_OPTIONS", content)
        self.assertIn("ActiveProcessorCount={threads}", content)

    def test_config_yaml_uses_true_null_thresholds(self):
        """Verify disabled QC thresholds in config.yaml parse as Python None."""
        import yaml

        cfg_path = os.path.join(REPO_ROOT, "config.yaml")
        with open(cfg_path, "r") as f:
            cfg = yaml.safe_load(f)

        qc = cfg["qc_thresholds"]
        for key in ("qual", "qd", "mq", "fs", "readpos", "hwe"):
            self.assertIsNone(
                qc[key], f"Expected config.yaml qc_thresholds.{key} to be null"
            )


class TestVcfUtilsAndChrRename(unittest.TestCase):
    """Test VCF format helpers and chromosome prefix detection."""

    def test_vcf_format_from_output_type(self):
        """Verify output extensions for all supported bcftools output types."""
        self.assertEqual(vcf_format_from_output_type("v"), "vcf")
        self.assertEqual(vcf_format_from_output_type("z4"), "vcf.gz")
        self.assertEqual(vcf_format_from_output_type("b1"), "bcf")
        self.assertEqual(vcf_format_from_output_type("u"), "bcf")
        with self.assertRaises(ValueError):
            vcf_format_from_output_type("u10")
        with self.assertRaises(ValueError):
            vcf_format_from_output_type("x")

    def test_check_for_chr_and_cli_map(self):
        """Verify chr prefix detection and rename map generation."""
        import subprocess

        script = os.path.join(REPO_ROOT, "scripts", "chr_rename_map.py")
        ensembl_vcf = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=1,length=10000>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "1\t100\t.\tA\tG\t50\tPASS\t.\n"
        )
        ucsc_vcf = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=10000>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t100\t.\tA\tG\t50\tPASS\t.\n"
        )
        with (
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_ens,
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_ucsc,
            tempfile.NamedTemporaryFile("w", delete=False) as f_map_ens,
            tempfile.NamedTemporaryFile("w", delete=False) as f_map_ucsc,
        ):
            f_ens.write(ensembl_vcf)
            f_ucsc.write(ucsc_vcf)
            ens_path, ucsc_path = f_ens.name, f_ucsc.name
            map_ens, map_ucsc = f_map_ens.name, f_map_ucsc.name

        try:
            self.assertFalse(check_for_chr(ens_path))
            self.assertTrue(check_for_chr(ucsc_path))

            subprocess.run([sys.executable, script, ens_path, map_ens], check=True)
            subprocess.run([sys.executable, script, ucsc_path, map_ucsc], check=True)

            with open(map_ens) as f:
                ens_lines = [line.strip() for line in f if line.strip()]
            self.assertIn("1\tchr1", ens_lines)
            self.assertIn("MT\tchrM", ens_lines)
            self.assertEqual(len(ens_lines), 25)

            with open(map_ucsc) as f:
                self.assertEqual(f.read().strip(), "")
        finally:
            for p in (ens_path, ucsc_path, map_ens, map_ucsc):
                if os.path.exists(p):
                    os.remove(p)

    def test_mixed_chr_and_mt_rename_map(self):
        """Verify mixed UCSC chr* + Ensembl MT VCF maps only MT -> chrM."""
        import subprocess

        script = os.path.join(REPO_ROOT, "scripts", "chr_rename_map.py")
        mixed_vcf = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=10000>\n"
            "##contig=<ID=MT,length=16569>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t100\t.\tA\tG\t50\tPASS\t.\n"
        )
        with (
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_vcf,
            tempfile.NamedTemporaryFile("w", delete=False) as f_map,
        ):
            f_vcf.write(mixed_vcf)
            vcf_path, map_path = f_vcf.name, f_map.name

        try:
            subprocess.run([sys.executable, script, vcf_path, map_path], check=True)
            with open(map_path) as f:
                lines = [line.strip() for line in f if line.strip()]
            self.assertEqual(lines, ["MT\tchrM"])
        finally:
            for p in (vcf_path, map_path):
                if os.path.exists(p):
                    os.remove(p)


class TestCalculatePgxStats(unittest.TestCase):
    """Test stratified PGx allele, genotype, and phenotype aggregation."""

    def test_aggregate_pgx_stats(self):
        """Verify AC, AN, AF, genotype, and phenotype frequencies across strata."""
        df_alleles = pd.DataFrame(
            [
                {
                    "Sample": "S1",
                    "Gene": "CYP2C19",
                    "Allele": "*1",
                    "Function": "Normal Function",
                },
                {
                    "Sample": "S1",
                    "Gene": "CYP2C19",
                    "Allele": "*2",
                    "Function": "No Function",
                },
                {
                    "Sample": "S2",
                    "Gene": "CYP2C19",
                    "Allele": "*1",
                    "Function": "Normal Function",
                },
                {
                    "Sample": "S2",
                    "Gene": "CYP2C19",
                    "Allele": "*1",
                    "Function": "Normal Function",
                },
            ]
        )
        df_genotypes = pd.DataFrame(
            [
                {
                    "Sample": "S1",
                    "Gene": "CYP2C19",
                    "Genotype": "*1/*2",
                    "Phenotype": "Intermediate Metabolizer",
                },
                {
                    "Sample": "S2",
                    "Gene": "CYP2C19",
                    "Genotype": "*1/*1",
                    "Phenotype": "Normal Metabolizer",
                },
            ]
        )
        df_phenotypes = pd.DataFrame(
            [
                {
                    "Sample": "S1",
                    "Gene": "CYP2C19",
                    "Phenotype": "Intermediate Metabolizer",
                },
                {"Sample": "S2", "Gene": "CYP2C19", "Phenotype": "Normal Metabolizer"},
            ]
        )
        groups_txt = "S1\tPT,M,PT_M\nS2\tPT,F,PT_F\n"

        with (
            tempfile.NamedTemporaryFile("w", delete=False) as f_grp,
            tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as f_al,
            tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as f_gt,
            tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as f_ph,
        ):
            f_grp.write(groups_txt)
            grp_p, al_p, gt_p, ph_p = f_grp.name, f_al.name, f_gt.name, f_ph.name

        try:
            aggregate_pgx_stats(
                df_alleles=df_alleles,
                df_genotypes=df_genotypes,
                df_phenotypes=df_phenotypes,
                groups_path=grp_p,
                gene="CYP2C19",
                out_alleles=al_p,
                out_genotypes=gt_p,
                out_phenotypes=ph_p,
            )
            al_out = pd.read_csv(al_p)
            gt_out = pd.read_csv(gt_p)
            ph_out = pd.read_csv(ph_p)

            all_al = al_out[al_out["Group"] == "ALL"].set_index("Allele")
            self.assertEqual(int(all_al.loc["*1", "AC"]), 3)
            self.assertEqual(int(all_al.loc["*1", "AN"]), 4)
            self.assertAlmostEqual(float(all_al.loc["*1", "AF"]), 0.75)
            self.assertAlmostEqual(float(all_al.loc["*2", "AF"]), 0.25)

            pt_m_gt = gt_out[gt_out["Group"] == "PT_M"]
            self.assertEqual(len(pt_m_gt), 1)
            self.assertEqual(pt_m_gt.iloc[0]["Genotype"], "*1/*2")
            self.assertAlmostEqual(float(pt_m_gt.iloc[0]["Frequency"]), 1.0)

            all_ph = ph_out[ph_out["Group"] == "ALL"].set_index("Phenotype")
            self.assertAlmostEqual(
                float(all_ph.loc["Normal Metabolizer", "Frequency"]), 0.5
            )
        finally:
            for p in (grp_p, al_p, gt_p, ph_p):
                if os.path.exists(p):
                    os.remove(p)


class TestTagVariantQcHelpers(unittest.TestCase):
    """Test helper functions in tag_variant_qc."""

    def test_extract_scalar(self):
        """Test extraction of scalar values from sequences or raw values."""
        self.assertEqual(_extract_scalar([1.5, 2.5]), 1.5)
        self.assertEqual(_extract_scalar((3.0, 4.0)), 3.0)
        self.assertEqual(_extract_scalar(42.0), 42.0)
        self.assertIsNone(_extract_scalar([]))
        self.assertIsNone(_extract_scalar(None))

    def test_streaming_cli(self):
        """Verify tag_variant_qc CLI accepts stdin and streams BCF to stdout."""
        import subprocess

        from cyvcf2 import VCF

        vcf_content = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=10000>\n"
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t100\t.\tA\tG\t50\tPASS\tDP=30\n"
        )
        script = os.path.join(REPO_ROOT, "scripts", "tag_variant_qc.py")
        proc = subprocess.run(
            [sys.executable, script, "-", "-Ou"],
            input=vcf_content.encode("utf-8"),
            capture_output=True,
            check=True,
        )
        with tempfile.NamedTemporaryFile("wb", suffix=".bcf", delete=False) as f_bcf:
            f_bcf.write(proc.stdout)
            bcf_path = f_bcf.name

        try:
            vcf_obj = VCF(bcf_path)
            self.assertIn("QC_STATUS", vcf_obj)
            rec = next(vcf_obj)
            self.assertEqual(rec.INFO.get("QC_STATUS"), "PASS")
            vcf_obj.close()
        finally:
            if os.path.exists(bcf_path):
                os.remove(bcf_path)

    def test_chry_male_missingness_and_no_site_dp_or_ac_fail(self):
        """Verify chrY uses F_MISSING_M, INFO/DP is ignored, and AC=0 remains PASS."""
        from cyvcf2 import VCF

        vcf_content = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=10000>\n"
            "##contig=<ID=chrY,length=10000>\n"
            '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">\n'
            '##INFO=<ID=F_MISSING,Number=1,Type=Float,Description="Missing">\n'
            '##INFO=<ID=F_MISSING_M,Number=1,Type=Float,Description="Male missing">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chrY\t100\t.\tA\tG\t50\t.\tAC=1;F_MISSING=0.65;F_MISSING_M=0.0\n"
            "chrY\t200\t.\tA\tG\t50\t.\tAC=1;F_MISSING=0.65;F_MISSING_M=0.25\n"
            "chr1\t300\t.\tA\tG\t50\t.\tAC=0;DP=2;F_MISSING=0.05\n"
        )
        thresholds = {
            "qual": 30.0,
            "qd": 2.0,
            "mq": 40.0,
            "fs": 60.0,
            "readpos": -8.0,
            "hwe": 1e-6,
            "max_missing": 0.1,
        }
        with (
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_in,
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_out,
        ):
            f_in.write(vcf_content)
            f_in_path = f_in.name
            f_out_path = f_out.name

        try:
            tag_variant_qc(f_in_path, f_out_path, thresholds)
            vcf_obj = VCF(f_out_path)
            statuses = {rec.POS: rec.INFO.get("QC_STATUS") for rec in vcf_obj}
            vcf_obj.close()
            self.assertEqual(
                statuses,
                {
                    100: "PASS",
                    200: "FAIL_MISSING",
                    300: "PASS",
                },
            )
        finally:
            os.remove(f_in_path)
            os.remove(f_out_path)

    def test_nullable_thresholds(self):
        """Verify setting thresholds to None disables those QC checks."""
        from cyvcf2 import VCF

        vcf_content = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=10000>\n"
            '##INFO=<ID=QD,Number=1,Type=Float,Description="QD">\n'
            '##INFO=<ID=MQ,Number=1,Type=Float,Description="MQ">\n'
            '##INFO=<ID=FS,Number=1,Type=Float,Description="FS">\n'
            '##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description="ReadPos">\n'
            '##INFO=<ID=F_MISSING,Number=1,Type=Float,Description="Missing">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t100\t.\tA\tG\t10\t.\tQD=0.5;MQ=20.0;FS=100.0;ReadPosRankSum=-12.0;F_MISSING=0.05\n"
        )
        thresholds = {
            "qual": None,
            "qd": None,
            "mq": None,
            "fs": None,
            "readpos": None,
            "hwe": 1e-6,
            "max_missing": 0.1,
        }
        with (
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_in,
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_out,
        ):
            f_in.write(vcf_content)
            f_in_path = f_in.name
            f_out_path = f_out.name

        try:
            tag_variant_qc(f_in_path, f_out_path, thresholds)
            vcf_obj = VCF(f_out_path)
            rec = next(vcf_obj)
            self.assertEqual(rec.INFO.get("QC_STATUS"), "PASS")
            vcf_obj.close()
        finally:
            os.remove(f_in_path)
            os.remove(f_out_path)


class TestPreprocessVcf(unittest.TestCase):
    """Test VCF preprocessing for PyPGX."""

    def test_vcf_without_ad_header(self):
        """Ensure VCF files without FORMAT/AD in header are handled gracefully."""
        vcf_content = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=10000>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
            "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
        )
        with (
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_in,
            tempfile.NamedTemporaryFile("w", suffix=".vcf.gz", delete=False) as f_out,
        ):
            f_in.write(vcf_content)
            f_in_path = f_in.name
            f_out_path = f_out.name

        try:
            preprocess_vcf_for_pypgx(f_in_path, f_out_path)
            self.assertTrue(os.path.exists(f_out_path))
            self.assertGreater(os.path.getsize(f_out_path), 0)
        finally:
            if os.path.exists(f_in_path):
                os.remove(f_in_path)
            if os.path.exists(f_out_path):
                os.remove(f_out_path)

    def test_bcftools_norm_and_preprocess_pipeline(self):
        """Verify bcftools normalization pipe + preprocess_vcf_for_pypgx."""
        import shutil
        import subprocess

        from cyvcf2 import VCF

        if shutil.which("bcftools") is None:
            self.skipTest("bcftools not available on PATH")

        vcf_content = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr2,length=250000000>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n"
            "chr2\t233760233\t.\tcat\tc,catat,*\t.\t.\t.\tGT:AD\t"
            "0/1:10,12,0,0\t0/2:11,0,13,0\t.:.,.,.,.\t./1:5,6,0,0\n"
        )
        with (
            tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as f_in,
            tempfile.NamedTemporaryFile("w", suffix=".vcf.gz", delete=False) as f_norm,
            tempfile.NamedTemporaryFile("w", suffix=".vcf.gz", delete=False) as f_out,
        ):
            f_in.write(vcf_content)
            in_path = f_in.name
            norm_path = f_norm.name
            out_path = f_out.name

        try:
            cmd = (
                f"bcftools norm --force -m -any -a --check-ref C -Ou {in_path} | "
                "bcftools view -e 'ALT=\"*\"' -Ou | "
                "bcftools norm --rm-dup exact -Ou | "
                f"bcftools +setGT -O z -o {norm_path} -- -t . -n c:'./.'"
            )
            subprocess.run(cmd, shell=True, check=True, capture_output=True)
            preprocess_vcf_for_pypgx(norm_path, out_path)

            vcf_out = VCF(out_path)
            records = list(vcf_out)
            vcf_out.close()

            self.assertEqual(len(records), 2)
            # First split record: CAT -> C
            self.assertEqual((records[0].REF, records[0].ALT), ("CAT", ["C"]))
            # Second split record: right-trimmed from CAT -> CATAT to C -> CAT
            self.assertEqual((records[1].REF, records[1].ALT), ("C", ["CAT"]))
            # S3 ('.') and S4 ('./1') normalized to diploid missing [-1, -1, False]
            for rec in records:
                self.assertEqual(rec.genotypes[2], [-1, -1, False])
                self.assertEqual(rec.genotypes[3], [-1, -1, False])
        finally:
            for path in (in_path, norm_path, out_path):
                if os.path.exists(path):
                    os.remove(path)


if __name__ == "__main__":
    unittest.main()
