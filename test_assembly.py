import contextlib
import csv
import gzip
import io
import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "enhanced_v1"))
sys.path.insert(0, str(ROOT))

import assemble
import unified_pipeline


class AssemblyUtilityTests(unittest.TestCase):
    def test_fasta_stats_plain_and_gzip(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fa = tmp / "sample.fa"
            fa.write_text(
                ">c1 extra desc\n" + ("GC" * 200) + "\n"
                ">c2\n" + ("AT" * 100) + "\n"
                ">c3\n" + ("A" * 100) + "\n",
                encoding="utf-8",
            )
            st = assemble.fasta_stats(fa)
            self.assertEqual(st["contigs"], 3)
            self.assertEqual(st["total_bp"], 700)
            self.assertEqual(st["n50"], 400)
            self.assertEqual(st["max_len"], 400)
            self.assertAlmostEqual(st["gc_pct"], round(100.0 * 400 / 700, 2))

            gz = tmp / "sample.fa.gz"
            with gzip.open(str(gz), "wt", encoding="utf-8") as h:
                h.write(fa.read_text(encoding="utf-8"))
            self.assertEqual(assemble.fasta_stats(gz), st)

            empty = tmp / "empty.fa"
            empty.write_text("", encoding="utf-8")
            self.assertEqual(assemble.fasta_stats(empty)["contigs"], 0)

    def test_filter_and_prefix_isoform_collapse_and_dedup_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            src = tmp / "transcripts.fasta"
            src.write_text(
                ">NODE_1_length_500_cov_10_g1_i0\n" + ("A" * 500) + "\n"
                ">NODE_2_length_800_cov_12_g1_i1\n" + ("C" * 800) + "\n"
                ">NODE_3_length_200_cov_5_g2_i0\n" + ("G" * 200) + "\n"
                ">NODE_4_length_600_cov_9\n" + ("T" * 600) + "\n"
                ">NODE_4_length_600_cov_9\n" + ("G" * 600) + "\n",
                encoding="utf-8",
            )
            out_keep = tmp / "keep.fa"
            with out_keep.open("w", encoding="utf-8") as h:
                written, total_in, collapsed = assemble.filter_and_prefix_fasta(
                    src, h, prefix="spades_", min_len=300, collapse_spades_isoforms=False
                )
            self.assertEqual((written, total_in, collapsed), (4, 5, 0))
            ids_keep = [hdr for hdr, _ in assemble.iter_fasta(out_keep)]
            self.assertEqual(
                ids_keep,
                [
                    "spades_NODE_1_length_500_cov_10_g1_i0",
                    "spades_NODE_2_length_800_cov_12_g1_i1",
                    "spades_NODE_4_length_600_cov_9",
                    "spades_NODE_4_length_600_cov_9_2",
                ],
            )

            out_col = tmp / "collapsed.fa"
            with out_col.open("w", encoding="utf-8") as h:
                written, total_in, collapsed = assemble.filter_and_prefix_fasta(
                    src, h, prefix="spades_", min_len=300, collapse_spades_isoforms=True
                )
            self.assertEqual((written, total_in, collapsed), (3, 5, 1))
            ids_col = [hdr for hdr, _ in assemble.iter_fasta(out_col)]
            self.assertIn("spades_NODE_2_length_800_cov_12_g1_i1", ids_col)
            self.assertNotIn("spades_NODE_1_length_500_cov_10_g1_i0", ids_col)
            self.assertIn("spades_NODE_4_length_600_cov_9", ids_col)

    def test_required_tools_and_rrna_auto_selection(self):
        parser = assemble.build_arg_parser()
        a_default = parser.parse_args(["--reads1", "r1.fq", "--reads2", "r2.fq", "--out", "o"])
        self.assertEqual(assemble.effective_rrna_filter(a_default), "none")
        self.assertEqual(assemble.required_tools_for_args(a_default), ["fastp", "spades", "mmseqs"])

        a_auto = parser.parse_args(["--reads1", "r1.fq", "--reads2", "r2.fq", "--out", "o", "--rrna-db", "silva.fa"])
        self.assertEqual(assemble.effective_rrna_filter(a_auto), "bbduk")
        self.assertEqual(assemble.required_tools_for_args(a_auto), ["fastp", "bbduk", "spades", "mmseqs"])

        a_smr = parser.parse_args(
            [
                "--reads1",
                "r1.fq",
                "--reads2",
                "r2.fq",
                "--out",
                "o",
                "--skip-qc",
                "--rrna-filter",
                "sortmerna",
                "--rrna-db",
                "silva.fa",
                "--normalize",
                "--dedup-tool",
                "cdhit",
            ]
        )
        self.assertEqual(assemble.required_tools_for_args(a_smr), ["sortmerna", "bbnorm", "spades", "cdhit"])

        a_nodedup = parser.parse_args(["--reads1", "r1.fq", "--reads2", "r2.fq", "--out", "o", "--dedup-tool", "none"])
        self.assertEqual(assemble.required_tools_for_args(a_nodedup), ["fastp", "spades"])


class AssemblyExecutionTests(unittest.TestCase):
    def _make_fake_tools(self, root):
        tool_dir = root / "bin"
        tool_dir.mkdir()
        env_map = {}
        for logical, env_var in assemble.TOOL_ENV_VARS.items():
            suffix = ".py" if logical == "spades" else ""
            path = tool_dir / (logical + suffix)
            path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            path.chmod(0o755)
            env_map[env_var] = str(path)
        return env_map

    def test_validation_and_preflight(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            r1 = tmp / "r1.fq.gz"
            r2 = tmp / "r2.fq.gz"
            rrna = tmp / "rrna.fa"
            r1.write_bytes(b"r1")
            r2.write_bytes(b"r2")
            rrna.write_text(">r\nACGT\n", encoding="utf-8")
            env_map = self._make_fake_tools(tmp)
            parser = assemble.build_arg_parser()

            with mock.patch.dict(os.environ, env_map, clear=False):
                bad_rrna = parser.parse_args(
                    ["--reads1", str(r1), "--reads2", str(r2), "--out", str(tmp / "o1"), "--rrna-filter", "bbduk"]
                )
                with self.assertRaisesRegex(ValueError, "--rrna-db is required"):
                    assemble.run_assembly(bad_rrna)

                bad_id = parser.parse_args(
                    ["--reads1", str(r1), "--reads2", str(r2), "--out", str(tmp / "o2"), "--dedup-id", "0.3"]
                )
                with self.assertRaisesRegex(ValueError, "dedup-id"):
                    assemble.run_assembly(bad_id)

                ok = parser.parse_args(
                    [
                        "--reads1",
                        str(r1),
                        "--reads2",
                        str(r2),
                        "--out",
                        str(tmp / "o_pre"),
                        "--rrna-db",
                        str(rrna),
                        "--normalize",
                        "--preflight",
                    ]
                )
                with contextlib.redirect_stdout(io.StringIO()):
                    payload = assemble.run_assembly(ok)
                self.assertEqual(payload["status"], "preflight_passed")
                self.assertEqual(payload["rrna_filter"], "bbduk")
                self.assertFalse((tmp / "o_pre").exists())

    def test_dual_bbduk_bbnorm_mmseqs_preserves_unnormalized_mapping_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            r1 = tmp / "raw_1.fq.gz"
            r2 = tmp / "raw_2.fq.gz"
            rrna = tmp / "silva.fa"
            r1.write_bytes(b"r1")
            r2.write_bytes(b"r2")
            rrna.write_text(">r\nACGT\n", encoding="utf-8")
            env_map = self._make_fake_tools(tmp)
            out_dir = tmp / "asm_out"
            recorded = []

            def fake_run(cmd, check=True, stdout=None, stderr=None):
                recorded.append(list(cmd))
                exe = Path(cmd[0]).name
                if exe == "fastp":
                    Path(cmd[cmd.index("-o") + 1]).write_bytes(b"clean1")
                    Path(cmd[cmd.index("-O") + 1]).write_bytes(b"clean2")
                elif exe == "bbduk":
                    for tok in cmd:
                        if tok.startswith("out1=") or tok.startswith("out2="):
                            Path(tok.split("=", 1)[1]).write_bytes(b"nonrrna")
                elif exe == "bbnorm":
                    for tok in cmd:
                        if tok.startswith("out1=") or tok.startswith("out2="):
                            Path(tok.split("=", 1)[1]).write_bytes(b"norm")
                elif len(cmd) > 1 and Path(cmd[1]).name == "spades.py":
                    sp_out = Path(cmd[cmd.index("-o") + 1])
                    sp_out.mkdir(parents=True, exist_ok=True)
                    if "--rnaviral" in cmd:
                        (sp_out / "contigs.fasta").write_text(
                            ">NODE_1_length_500\n" + ("A" * 500) + "\n>NODE_2_short\n" + ("A" * 100) + "\n",
                            encoding="utf-8",
                        )
                    else:
                        (sp_out / "hard_filtered_transcripts.fasta").write_text(
                            ">NODE_1_length_900_g1_i0\n" + ("G" * 900) + "\n",
                            encoding="utf-8",
                        )
                elif exe == "mmseqs":
                    if cmd[1] == "convert2fasta":
                        shutil.copyfile(str(out_dir / "combined_filtered.fasta"), str(cmd[3]))

            parser = assemble.build_arg_parser()
            args = parser.parse_args(
                [
                    "--reads1",
                    str(r1),
                    "--reads2",
                    str(r2),
                    "--out",
                    str(out_dir),
                    "--threads",
                    "24",
                    "--rrna-db",
                    str(rrna),
                    "--normalize",
                    "--assembler",
                    "dual",
                    "--dedup-tool",
                    "mmseqs",
                ]
            )
            with mock.patch.dict(os.environ, env_map, clear=False), mock.patch.object(
                assemble.subprocess, "run", side_effect=fake_run
            ), contextlib.redirect_stdout(io.StringIO()):
                manifest = assemble.run_assembly(args)

            self.assertEqual(manifest["status"], "completed")
            # Mapping reads MUST remain un-normalized non-rRNA reads, while SPAdes got norm reads!
            self.assertEqual(Path(manifest["mapping_reads1"]).name, "non_rrna_1.fq.gz")
            self.assertEqual(Path(manifest["mapping_reads2"]).name, "non_rrna_2.fq.gz")
            self.assertEqual(Path(manifest["assembly_reads1"]).name, "norm_1.fq.gz")
            self.assertEqual(Path(manifest["assembly_reads2"]).name, "norm_2.fq.gz")
            spades_cmds = [c for c in recorded if len(c) > 1 and Path(c[1]).name == "spades.py"]
            self.assertEqual(len(spades_cmds), 2)
            for sc in spades_cmds:
                self.assertTrue(sc[sc.index("-1") + 1].endswith("norm_1.fq.gz"))
                self.assertTrue(sc[sc.index("-2") + 1].endswith("norm_2.fq.gz"))
            # fastp threads capped at 16; bbduk omits outm1/outm2 by default and caps default JVM heap at 31g
            fastp_cmd = [c for c in recorded if Path(c[0]).name == "fastp"][0]
            self.assertEqual(fastp_cmd[fastp_cmd.index("-w") + 1], "16")
            bbduk_cmd = [c for c in recorded if Path(c[0]).name == "bbduk"][0]
            self.assertIn("-Xmx31g", bbduk_cmd)
            self.assertIn("hdist=0", bbduk_cmd)
            self.assertIn("qhdist=0", bbduk_cmd)
            self.assertFalse(any(tok.startswith("outm1=") for tok in bbduk_cmd))
            bbnorm_cmd = [c for c in recorded if Path(c[0]).name == "bbnorm"][0]
            self.assertIn("-Xmx31g", bbnorm_cmd)
            # Intermediates cleaned up
            self.assertFalse((out_dir / "mmseqs_work").exists())
            self.assertFalse((out_dir / "combined_filtered.fasta").exists())
            # Summary TSV written
            with (out_dir / "assembly_summary.tsv").open(encoding="utf-8") as h:
                stages = [r["stage"] for r in csv.DictReader(h, delimiter="\t")]
            self.assertEqual(stages, ["rnaviral_raw", "rnaspades_raw", "combined_filtered", "final_assembly"])
            self.assertEqual(manifest["stats"]["final_assembly"]["contigs"], 2)

    def test_sortmerna_uncompressed_outputs_and_cdhit(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            r1 = tmp / "clean_1.fq.gz"
            r2 = tmp / "clean_2.fq.gz"
            rrna = tmp / "silva.fa"
            r1.write_bytes(b"r1")
            r2.write_bytes(b"r2")
            rrna.write_text(">r\nACGT\n", encoding="utf-8")
            env_map = self._make_fake_tools(tmp)
            out_dir = tmp / "asm_smr"

            def fake_run(cmd, check=True, stdout=None, stderr=None):
                exe = Path(cmd[0]).name
                if exe == "sortmerna":
                    wd = Path(cmd[cmd.index("--workdir") + 1])
                    wd.mkdir(parents=True, exist_ok=True)
                    (out_dir / "non_rrna_fwd.fq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
                    (out_dir / "non_rrna_rev.fq").write_text("@r2\nTGCA\n+\nIIII\n", encoding="utf-8")
                    (out_dir / "rrna_aligned_fwd.fq").write_text("@rr\nAAAA\n+\nIIII\n", encoding="utf-8")
                elif len(cmd) > 1 and Path(cmd[1]).name == "spades.py":
                    sp_out = Path(cmd[cmd.index("-o") + 1])
                    sp_out.mkdir(parents=True, exist_ok=True)
                    (sp_out / "scaffolds.fasta").write_text(">NODE_9\n" + ("T" * 400) + "\n", encoding="utf-8")
                elif exe == "cdhit":
                    shutil.copyfile(cmd[cmd.index("-i") + 1], cmd[cmd.index("-o") + 1])

            parser = assemble.build_arg_parser()
            args = parser.parse_args(
                [
                    "--reads1",
                    str(r1),
                    "--reads2",
                    str(r2),
                    "--out",
                    str(out_dir),
                    "--skip-qc",
                    "--rrna-filter",
                    "sortmerna",
                    "--rrna-db",
                    str(rrna),
                    "--assembler",
                    "rnaviral",
                    "--dedup-tool",
                    "cdhit",
                ]
            )
            with mock.patch.dict(os.environ, env_map, clear=False), mock.patch.object(
                assemble.subprocess, "run", side_effect=fake_run
            ), contextlib.redirect_stdout(io.StringIO()):
                manifest = assemble.run_assembly(args)

            self.assertEqual(manifest["status"], "completed")
            self.assertTrue((out_dir / "non_rrna_1.fq.gz").is_file())
            self.assertTrue((out_dir / "non_rrna_2.fq.gz").is_file())
            with gzip.open(str(out_dir / "non_rrna_1.fq.gz"), "rt", encoding="utf-8") as h:
                self.assertIn("@r1", h.read())
            self.assertFalse((out_dir / "sortmerna_work").exists())
            self.assertFalse((out_dir / "rrna_aligned_fwd.fq").exists())
            self.assertEqual(manifest["stats"]["final_assembly"]["contigs"], 1)


class UnifiedPipelineAssemblyIntegrationTests(unittest.TestCase):
    def _dummy_refs(self, tmp):
        vmr = tmp / "vmr.xlsx"
        ntf = tmp / "nt.fa"
        aaf = tmp / "aa.fa"
        r1 = tmp / "r1.fq.gz"
        r2 = tmp / "r2.fq.gz"
        q = tmp / "asm.fa"
        for p in (vmr, ntf, aaf, r1, r2, q):
            p.write_text(">x\nACGT\n", encoding="utf-8")
        return vmr, ntf, aaf, r1, r2, q

    def test_rejects_assembly_flags_with_query_or_existing_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            vmr, ntf, aaf, r1, r2, q = self._dummy_refs(tmp)
            base = ["--vmr", str(vmr), "--nt-fasta", str(ntf), "--protein-fasta", str(aaf), "--out", str(tmp / "out")]

            with mock.patch("sys.argv", ["unified_pipeline.py"] + base + ["--query", str(q), "--normalize"]), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    unified_pipeline.main()

            with mock.patch("sys.argv", ["unified_pipeline.py"] + base + ["--query", str(q), "--norm-target", "50"]), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    unified_pipeline.main()

            with mock.patch(
                "sys.argv", ["unified_pipeline.py"] + base + ["--existing-results", str(tmp), "--rrna-filter", "bbduk"]
            ), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    unified_pipeline.main()

            with mock.patch("sys.argv", ["unified_pipeline.py"] + base), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    unified_pipeline.main()

    def test_preflight_in_assembly_mode_checks_both_stages(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            vmr, ntf, aaf, r1, r2, _ = self._dummy_refs(tmp)
            rrna = tmp / "rrna.fa"
            rrna.write_text(">r\nACGT\n", encoding="utf-8")
            calls = []

            def fake_run(cmd, check=True):
                calls.append(list(cmd))

            argv = [
                "unified_pipeline.py",
                "--reads1",
                str(r1),
                "--reads2",
                str(r2),
                "--rrna-db",
                str(rrna),
                "--rrna-hdist",
                "1",
                "--normalize",
                "--vmr",
                str(vmr),
                "--nt-fasta",
                str(ntf),
                "--protein-fasta",
                str(aaf),
                "--out",
                str(tmp / "res"),
                "--preflight",
            ]
            with mock.patch("sys.argv", argv), mock.patch.object(unified_pipeline.subprocess, "run", side_effect=fake_run):
                unified_pipeline.main()

            self.assertEqual(len(calls), 2)
            self.assertTrue(calls[0][1].endswith("assemble.py"))
            self.assertIn("--preflight", calls[0])
            self.assertIn("--normalize", calls[0])
            self.assertEqual(calls[0][calls[0].index("--rrna-hdist") + 1], "1")
            self.assertTrue(calls[1][1].endswith("pipeline.py"))
            self.assertIn("--allow-missing-query", calls[1])
            self.assertIn("--preflight", calls[1])

    def test_end_to_end_forwards_unnormalized_reads_to_discovery(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            vmr, ntf, aaf, r1, r2, _ = self._dummy_refs(tmp)
            out_dir = tmp / "e2e_res"
            calls = []

            def fake_run(cmd, check=True):
                calls.append(list(cmd))
                if cmd[1].endswith("assemble.py"):
                    asm_dir = Path(cmd[cmd.index("--out") + 1])
                    asm_dir.mkdir(parents=True, exist_ok=True)
                    final_fa = asm_dir / "merged_representatives.fasta"
                    final_fa.write_text(">c1\n" + ("A" * 500) + "\n", encoding="utf-8")
                    map_r1 = asm_dir / "non_rrna_1.fq.gz"
                    map_r2 = asm_dir / "non_rrna_2.fq.gz"
                    map_r1.write_bytes(b"m1")
                    map_r2.write_bytes(b"m2")
                    (asm_dir / "assembly_manifest.json").write_text(
                        json.dumps(
                            {
                                "status": "completed",
                                "final_assembly": str(final_fa),
                                "mapping_reads1": str(map_r1),
                                "mapping_reads2": str(map_r2),
                                "stats": {"final_assembly": {"contigs": 1, "total_bp": 500}},
                            }
                        ),
                        encoding="utf-8",
                    )

            argv = [
                "unified_pipeline.py",
                "--reads1",
                str(r1),
                "--reads2",
                str(r2),
                "--normalize",
                "--vmr",
                str(vmr),
                "--nt-fasta",
                str(ntf),
                "--protein-fasta",
                str(aaf),
                "--out",
                str(out_dir),
            ]
            with mock.patch("sys.argv", argv), mock.patch.object(
                unified_pipeline.subprocess, "run", side_effect=fake_run
            ), mock.patch("report.build", return_value={"status": "passed"}) as mock_build:
                unified_pipeline.main()

            self.assertEqual(len(calls), 2)
            disc_cmd = calls[1]
            self.assertTrue(disc_cmd[1].endswith("pipeline.py"))
            self.assertTrue(disc_cmd[disc_cmd.index("--query") + 1].endswith("merged_representatives.fasta"))
            self.assertTrue(disc_cmd[disc_cmd.index("--reads1") + 1].endswith("non_rrna_1.fq.gz"))
            self.assertTrue(disc_cmd[disc_cmd.index("--reads2") + 1].endswith("non_rrna_2.fq.gz"))
            mock_build.assert_called_once()
            manifest = json.loads((out_dir / "run_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["status"], "completed")
            self.assertEqual(manifest["mode"], "assemble_and_discover")
            self.assertIn("assembly", manifest)


if __name__ == "__main__":
    unittest.main()
