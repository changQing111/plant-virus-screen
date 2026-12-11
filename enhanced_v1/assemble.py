#!/usr/bin/env python3
"""De novo transcriptome/viral assembly pipeline for reference-free plant leaves.

Stages (all auditable via assembly_manifest.json and commands.log):
1. Quality trimming with fastp (optional via --skip-qc).
2. Host-reference-free rRNA depletion with BBDuk or SortMeRNA (optional via
   --rrna-filter and --rrna-db).
3. Assembly-only k-mer depth normalization with BBNorm (optional via
   --normalize). Un-normalized clean/non-rRNA reads are always preserved as
   mapping_reads1/mapping_reads2 for unbiased downstream coverage estimation.
4. De novo assembly with SPAdes (--rnaviral, --rna, or dual complementary
   mode). Uses hard_filtered_transcripts.fasta by default for rnaSPAdes to
   suppress noisy splice isoforms while retaining long viral genomes.
5. Minimum-length filtering, optional rnaSPAdes graph-component isoform
   collapsing, and high-identity deduplication (MMseqs2 linclust or CD-HIT-EST,
   default 98% identity / 85% shorter-sequence coverage to preserve close
   co-infecting viral strains while collapsing duplicate contigs).
"""

import argparse
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

BASE = "/data/changq/miniforge3/"
DEFAULT_TOOL_PATHS = {
    "fastp": [BASE + "bin/fastp"],
    "bbduk": [BASE + "envs/kofamscan/bin/bbduk.sh", BASE + "bin/bbduk.sh"],
    "sortmerna": [BASE + "bin/sortmerna"],
    "bbnorm": [BASE + "envs/kofamscan/bin/bbnorm.sh", BASE + "bin/bbnorm.sh"],
    "spades": [BASE + "bin/spades.py"],
    "mmseqs": [
        BASE + "envs/gemoma/bin/mmseqs",
        str(Path.home() / "my_data/bio_soft/mmseqs/bin/mmseqs"),
        BASE + "bin/mmseqs",
    ],
    "cdhit": [BASE + "envs/HiTE/bin/cd-hit-est", BASE + "bin/cd-hit-est"],
}
TOOL_ENV_VARS = {
    "fastp": "FASTP_BIN",
    "bbduk": "BBDUK_BIN",
    "sortmerna": "SORTMERNA_BIN",
    "bbnorm": "BBNORM_BIN",
    "spades": "SPADES_BIN",
    "mmseqs": "MMSEQS_BIN",
    "cdhit": "CDHIT_BIN",
}
TOOL_WHICH_NAMES = {
    "fastp": "fastp",
    "bbduk": "bbduk.sh",
    "sortmerna": "sortmerna",
    "bbnorm": "bbnorm.sh",
    "spades": "spades.py",
    "mmseqs": "mmseqs",
    "cdhit": "cd-hit-est",
}
RNASPADES_OUTPUT_FILES = {
    "hard_filtered": "hard_filtered_transcripts.fasta",
    "transcripts": "transcripts.fasta",
    "soft_filtered": "soft_filtered_transcripts.fasta",
}
SPADES_GROUP_RE = re.compile(r"_(g\d+)_i\d+$")


def resolve_tool(name):
    """Resolve an executable path: ENV override -> PATH -> known fallback paths."""
    env_var = TOOL_ENV_VARS[name]
    override = os.environ.get(env_var, "").strip()
    if override:
        return override
    found = shutil.which(TOOL_WHICH_NAMES[name])
    if found:
        return found
    for candidate in DEFAULT_TOOL_PATHS.get(name, []):
        if os.access(candidate, os.X_OK):
            return candidate
    return DEFAULT_TOOL_PATHS[name][0]


def iter_fasta(path):
    """Yield (header_id, sequence) pairs from plain or gzipped FASTA."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(str(path), "rt", encoding="utf-8") as handle:
        header = None
        chunks = []
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            yield header, "".join(chunks)


def fasta_stats(path):
    """Compute basic assembly metrics: contigs, total_bp, n50, max_len, gc_pct."""
    lengths = []
    gc = 0
    total = 0
    for _, seq in iter_fasta(path):
        seq_len = len(seq)
        if seq_len <= 0:
            continue
        lengths.append(seq_len)
        total += seq_len
        upper = seq.upper()
        gc += upper.count("G") + upper.count("C")
    if not lengths:
        return {"contigs": 0, "total_bp": 0, "n50": 0, "max_len": 0, "gc_pct": 0.0}
    lengths.sort(reverse=True)
    half = total / 2.0
    acc = 0
    n50 = lengths[-1]
    for length in lengths:
        acc += length
        if acc >= half:
            n50 = length
            break
    return {
        "contigs": len(lengths),
        "total_bp": total,
        "n50": n50,
        "max_len": lengths[0],
        "gc_pct": round(100.0 * gc / float(total), 2),
    }


def filter_and_prefix_fasta(src_path, dst_handle, prefix, min_len=300, collapse_spades_isoforms=False):
    """Filter contigs by length, optionally collapse rnaSPAdes _gN_ isoforms, and write prefixed FASTA.

    Returns (written_count, total_input_count, collapsed_isoforms_count).
    """
    records = []
    total_in = 0
    for header, seq in iter_fasta(src_path):
        total_in += 1
        if len(seq) < min_len:
            continue
        records.append((header, seq))

    collapsed = 0
    if collapse_spades_isoforms:
        best_by_group = {}
        ungrouped = []
        for header, seq in records:
            match = SPADES_GROUP_RE.search(header)
            if not match:
                ungrouped.append((header, seq))
                continue
            grp = match.group(1)
            prev = best_by_group.get(grp)
            if prev is None or len(seq) > len(prev[1]):
                if prev is not None:
                    collapsed += 1
                best_by_group[grp] = (header, seq)
            else:
                collapsed += 1
        kept = list(best_by_group.values()) + ungrouped
    else:
        kept = records

    seen = set()
    written = 0
    for header, seq in kept:
        new_id = "{}{}".format(prefix, header)
        if new_id in seen:
            idx = 2
            while "{}_{}".format(new_id, idx) in seen:
                idx += 1
            new_id = "{}_{}".format(new_id, idx)
        seen.add(new_id)
        dst_handle.write(">{}\n".format(new_id))
        for pos in range(0, len(seq), 80):
            dst_handle.write(seq[pos : pos + 80] + "\n")
        written += 1
    return written, total_in, collapsed


def required_tools_for_args(args):
    """Return ordered list of logical tool names required for the chosen flags."""
    needed = []
    if not args.skip_qc:
        needed.append("fastp")
    rrna_mode = effective_rrna_filter(args)
    if rrna_mode == "bbduk":
        needed.append("bbduk")
    elif rrna_mode == "sortmerna":
        needed.append("sortmerna")
    if args.normalize:
        needed.append("bbnorm")
    needed.append("spades")
    if args.dedup_tool == "mmseqs":
        needed.append("mmseqs")
    elif args.dedup_tool == "cdhit":
        needed.append("cdhit")
    return needed


def effective_rrna_filter(args):
    """Resolve effective rRNA filter mode ('none', 'bbduk', or 'sortmerna')."""
    if args.rrna_filter == "none" and args.rrna_db:
        return "bbduk"
    return args.rrna_filter


def build_arg_parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reads1", required=True, help="Forward paired-end FASTQ (.fq/.fastq/.gz)")
    p.add_argument("--reads2", required=True, help="Reverse paired-end FASTQ (.fq/.fastq/.gz)")
    p.add_argument("--out", required=True, help="New output directory for assembly artifacts")
    p.add_argument("--threads", type=int, default=8, help="CPU threads (default: 8)")
    p.add_argument("--memory-gb", type=int, default=64, help="Memory limit in GB for SPAdes (default: 64)")
    p.add_argument(
        "--bbtools-memory-gb",
        type=int,
        default=None,
        help="Java heap limit in GB for BBDuk/BBNorm (default: min(memory-gb, 31) to keep JVM CompressedOops and avoid upfront over-allocation)",
    )

    p.add_argument("--skip-qc", action="store_true", help="Skip fastp QC (assume input reads are already clean)")
    p.add_argument("--qc-min-qual", type=int, default=20, help="fastp minimum Phred quality (default: 20)")
    p.add_argument("--qc-min-len", type=int, default=75, help="fastp minimum read length (default: 75)")

    p.add_argument(
        "--rrna-filter",
        choices=["none", "bbduk", "sortmerna"],
        default="none",
        help="Host-reference-free rRNA removal method (default: none; auto-selects bbduk if --rrna-db is given)",
    )
    p.add_argument("--rrna-db", help="rRNA reference FASTA (e.g., SILVA SSU/LSU FASTA) for BBDuk or SortMeRNA")
    p.add_argument("--rrna-k", type=int, default=31, help="BBDuk k-mer length for rRNA matching (default: 31)")
    p.add_argument(
        "--rrna-hdist",
        type=int,
        default=0,
        help="BBDuk query Hamming distance (qhdist) for rRNA matching (default: 0 for fast exact k-mer matching; set 1 for higher sensitivity at extra runtime)",
    )

    p.add_argument(
        "--normalize",
        action="store_true",
        help="Run BBNorm k-mer depth normalization before assembly (recommended for high-depth viral leaves; mapping still uses un-normalized reads)",
    )
    p.add_argument("--norm-target", type=int, default=100, help="BBNorm target k-mer depth (default: 100)")
    p.add_argument("--norm-min", type=int, default=2, help="BBNorm minimum k-mer depth (default: 2)")

    p.add_argument(
        "--assembler",
        choices=["dual", "rnaviral", "rnaspades"],
        default="dual",
        help="Assembly mode: dual (rnaviralSPAdes + rnaSPAdes), rnaviral only, or rnaspades only (default: dual)",
    )
    p.add_argument(
        "--rnaspades-output",
        choices=["hard_filtered", "transcripts", "soft_filtered"],
        default="hard_filtered",
        help="Which rnaSPAdes FASTA output to include (default: hard_filtered)",
    )
    p.add_argument("--min-contig-len", type=int, default=300, help="Drop assembled contigs shorter than this bp threshold (default: 300)")
    p.add_argument(
        "--collapse-spades-isoforms",
        action="store_true",
        help="Keep only the longest contig per rnaSPAdes _g<N>_ graph component before deduplication",
    )

    p.add_argument(
        "--dedup-tool",
        choices=["mmseqs", "cdhit", "none"],
        default="mmseqs",
        help="Deduplication tool for assembled contigs (default: mmseqs)",
    )
    p.add_argument("--dedup-id", type=float, default=0.98, help="Deduplication sequence identity threshold (default: 0.98)")
    p.add_argument("--dedup-cov", type=float, default=0.85, help="Deduplication shorter-sequence coverage threshold (default: 0.85)")

    p.add_argument("--keep-intermediates", action="store_true", help="Retain large temporary MMseqs2/SortMeRNA working directories")
    p.add_argument("--preflight", action="store_true", help="Validate tools and inputs without running assembly")
    return p


def _gzip_file(src_path, dst_gz_path):
    with open(str(src_path), "rb") as src, gzip.open(str(dst_gz_path), "wb") as dst:
        shutil.copyfileobj(src, dst)


def run_assembly(args):
    if args.threads < 1:
        raise ValueError("threads must be positive")
    if args.memory_gb < 2:
        raise ValueError("memory-gb must be at least 2")
    bbtools_mem_gb = args.bbtools_memory_gb if args.bbtools_memory_gb is not None else min(args.memory_gb, 31)
    if bbtools_mem_gb < 2:
        raise ValueError("bbtools-memory-gb must be at least 2")
    if args.qc_min_qual < 0 or args.qc_min_len < 1:
        raise ValueError("Invalid fastp QC thresholds")
    if args.rrna_k < 1 or args.rrna_hdist < 0:
        raise ValueError("Invalid rRNA filter parameters")
    if args.norm_target < 1 or args.norm_min < 0:
        raise ValueError("Invalid BBNorm depth thresholds")
    if args.min_contig_len < 1:
        raise ValueError("min-contig-len must be positive")
    if not (0.5 <= args.dedup_id <= 1.0):
        raise ValueError("dedup-id must be in [0.5, 1.0]")
    if not (0.1 <= args.dedup_cov <= 1.0):
        raise ValueError("dedup-cov must be in [0.1, 1.0]")

    rrna_mode = effective_rrna_filter(args)
    if rrna_mode != "none" and not args.rrna_db:
        raise ValueError("--rrna-db is required when --rrna-filter is " + rrna_mode)

    for f in (args.reads1, args.reads2, args.rrna_db):
        if f and not Path(f).is_file():
            raise FileNotFoundError(f)

    needed = required_tools_for_args(args)
    tools = {name: resolve_tool(name) for name in needed}
    for name, path in tools.items():
        if not os.access(path, os.X_OK):
            raise FileNotFoundError(
                "Executable not found or not executable for {}: {} (override with {})".format(
                    name, path, TOOL_ENV_VARS[name]
                )
            )

    if args.preflight:
        payload = {
            "status": "preflight_passed",
            "stage": "assembly",
            "rrna_filter": rrna_mode,
            "tools": tools,
            "arguments": vars(args),
        }
        print(json.dumps(payload, indent=2))
        return payload

    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=False)
    manifest = {
        "status": "running",
        "arguments": vars(args),
        "effective_rrna_filter": rrna_mode,
        "tools": tools,
        "started": time.time(),
        "commands": [],
        "stats": {},
    }

    def save():
        (out / "assembly_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    def run_cmd(cmd):
        cmd = [str(x) for x in cmd]
        manifest["commands"].append(cmd)
        save()
        with (out / "commands.log").open("a", encoding="utf-8") as log:
            log.write(repr(cmd) + "\n")
            log.flush()
            subprocess.run(cmd, check=True, stdout=log, stderr=log)

    save()
    try:
        # 1. QC with fastp (or pass through clean reads)
        if args.skip_qc:
            clean_r1 = Path(args.reads1).resolve()
            clean_r2 = Path(args.reads2).resolve()
        else:
            clean_r1 = out / "clean_1.fq.gz"
            clean_r2 = out / "clean_2.fq.gz"
            fastp_cmd = [
                tools["fastp"],
                "-i",
                args.reads1,
                "-I",
                args.reads2,
                "-o",
                clean_r1,
                "-O",
                clean_r2,
                "-q",
                args.qc_min_qual,
                "-l",
                args.qc_min_len,
                "-5",
                "-3",
                "-w",
                min(args.threads, 16),
                "-j",
                out / "fastp.json",
                "-h",
                out / "fastp.html",
            ]
            if args.keep_intermediates:
                fastp_cmd += [
                    "--unpaired1",
                    out / "unpaired_1.fq.gz",
                    "--unpaired2",
                    out / "unpaired_2.fq.gz",
                ]
            run_cmd(fastp_cmd)

        # 2. Optional rRNA depletion (host-reference-free)
        if rrna_mode == "bbduk":
            non_rrna_r1 = out / "non_rrna_1.fq.gz"
            non_rrna_r2 = out / "non_rrna_2.fq.gz"
            bbduk_cmd = [
                tools["bbduk"],
                "-Xmx{}g".format(bbtools_mem_gb),
                "in1={}".format(clean_r1),
                "in2={}".format(clean_r2),
                "out1={}".format(non_rrna_r1),
                "out2={}".format(non_rrna_r2),
                "ref={}".format(args.rrna_db),
                "k={}".format(args.rrna_k),
                "hdist=0",
                "qhdist={}".format(args.rrna_hdist),
                "threads={}".format(args.threads),
                "stats={}".format(out / "rrna_stats.txt"),
            ]
            if args.keep_intermediates:
                bbduk_cmd += [
                    "outm1={}".format(out / "rrna_1.fq.gz"),
                    "outm2={}".format(out / "rrna_2.fq.gz"),
                ]
            run_cmd(bbduk_cmd)
            map_r1, map_r2 = non_rrna_r1, non_rrna_r2
        elif rrna_mode == "sortmerna":
            smr_work = out / "sortmerna_work"
            other_prefix = out / "non_rrna"
            aligned_prefix = out / "rrna_aligned"
            run_cmd(
                [
                    tools["sortmerna"],
                    "--ref",
                    args.rrna_db,
                    "--reads",
                    clean_r1,
                    "--reads",
                    clean_r2,
                    "--workdir",
                    smr_work,
                    "--fastx",
                    "--aligned",
                    aligned_prefix,
                    "--other",
                    other_prefix,
                    "--paired_in",
                    "--out2",
                    "--threads",
                    args.threads,
                ]
            )
            # SortMeRNA writes non_rrna_fwd.fq(.gz) and non_rrna_rev.fq(.gz)
            non_rrna_r1 = out / "non_rrna_1.fq.gz"
            non_rrna_r2 = out / "non_rrna_2.fq.gz"
            fwd_candidates = [out / "non_rrna_fwd.fq.gz", out / "non_rrna_fwd.fastq.gz", out / "non_rrna_fwd.fq", out / "non_rrna_fwd.fastq"]
            rev_candidates = [out / "non_rrna_rev.fq.gz", out / "non_rrna_rev.fastq.gz", out / "non_rrna_rev.fq", out / "non_rrna_rev.fastq"]
            fwd_src = next((p for p in fwd_candidates if p.is_file()), None)
            rev_src = next((p for p in rev_candidates if p.is_file()), None)
            if fwd_src is None or rev_src is None:
                raise FileNotFoundError("Expected SortMeRNA paired non-rRNA outputs under {}".format(out))
            if str(fwd_src).endswith(".gz"):
                shutil.move(str(fwd_src), str(non_rrna_r1))
            else:
                _gzip_file(fwd_src, non_rrna_r1)
                fwd_src.unlink()
            if str(rev_src).endswith(".gz"):
                shutil.move(str(rev_src), str(non_rrna_r2))
            else:
                _gzip_file(rev_src, non_rrna_r2)
                rev_src.unlink()
            if not args.keep_intermediates:
                if smr_work.is_dir():
                    shutil.rmtree(smr_work)
                for aligned_fq in out.glob("rrna_aligned*.f*q*"):
                    aligned_fq.unlink()
            map_r1, map_r2 = non_rrna_r1, non_rrna_r2
        else:
            map_r1, map_r2 = clean_r1, clean_r2

        # 3. Optional BBNorm depth normalization (assembly ONLY; mapping uses map_r1/map_r2)
        if args.normalize:
            asm_r1 = out / "norm_1.fq.gz"
            asm_r2 = out / "norm_2.fq.gz"
            run_cmd(
                [
                    tools["bbnorm"],
                    "-Xmx{}g".format(bbtools_mem_gb),
                    "in1={}".format(map_r1),
                    "in2={}".format(map_r2),
                    "out1={}".format(asm_r1),
                    "out2={}".format(asm_r2),
                    "target={}".format(args.norm_target),
                    "min={}".format(args.norm_min),
                    "hist={}".format(out / "bbnorm_kmer_hist.txt"),
                    "threads={}".format(args.threads),
                ]
            )
        else:
            asm_r1, asm_r2 = map_r1, map_r2

        # 4. De novo assembly with SPAdes (rnaviral / rnaspades / dual)
        spades_prefix = [sys.executable, tools["spades"]] if str(tools["spades"]).endswith(".py") else [tools["spades"]]
        assembled_sources = []
        if args.assembler in ("dual", "rnaviral"):
            rv_dir = out / "rnaviral_spades"
            run_cmd(
                spades_prefix
                + [
                    "--rnaviral",
                    "-1",
                    asm_r1,
                    "-2",
                    asm_r2,
                    "-t",
                    args.threads,
                    "-m",
                    args.memory_gb,
                    "-o",
                    rv_dir,
                ]
            )
            rv_fasta = rv_dir / "contigs.fasta"
            if not rv_fasta.is_file():
                rv_fasta = rv_dir / "scaffolds.fasta"
            if not rv_fasta.is_file():
                raise FileNotFoundError("No contigs.fasta or scaffolds.fasta in {}".format(rv_dir))
            manifest["stats"]["rnaviral_raw"] = fasta_stats(rv_fasta)
            assembled_sources.append(("rnaviral_", rv_fasta, False))

        if args.assembler in ("dual", "rnaspades"):
            rs_dir = out / "rna_spades"
            run_cmd(
                spades_prefix
                + [
                    "--rna",
                    "-1",
                    asm_r1,
                    "-2",
                    asm_r2,
                    "-t",
                    args.threads,
                    "-m",
                    args.memory_gb,
                    "-o",
                    rs_dir,
                ]
            )
            preferred_name = RNASPADES_OUTPUT_FILES[args.rnaspades_output]
            rs_fasta = rs_dir / preferred_name
            if not rs_fasta.is_file():
                rs_fasta = rs_dir / "transcripts.fasta"
            if not rs_fasta.is_file():
                raise FileNotFoundError("No rnaSPAdes transcript FASTA in {}".format(rs_dir))
            manifest["stats"]["rnaspades_raw"] = fasta_stats(rs_fasta)
            assembled_sources.append(("spades_", rs_fasta, args.collapse_spades_isoforms))

        # 5. Merge, length-filter, optional isoform collapse, and deduplicate
        combined_filtered = out / "combined_filtered.fasta"
        filter_summary = {}
        with combined_filtered.open("w", encoding="utf-8") as dst:
            for prefix, src_fasta, collapse in assembled_sources:
                written, total_in, collapsed = filter_and_prefix_fasta(
                    src_fasta,
                    dst,
                    prefix=prefix,
                    min_len=args.min_contig_len,
                    collapse_spades_isoforms=collapse,
                )
                filter_summary[prefix.rstrip("_")] = {
                    "input_contigs": total_in,
                    "retained_after_filter": written,
                    "collapsed_isoforms": collapsed,
                }
        manifest["stats"]["prefilter_summary"] = filter_summary
        manifest["stats"]["combined_filtered"] = fasta_stats(combined_filtered)

        final_fasta = out / "merged_representatives.fasta"
        if manifest["stats"]["combined_filtered"]["contigs"] == 0:
            raise ValueError("Assembly produced zero contigs >= {} bp".format(args.min_contig_len))

        if args.dedup_tool == "none":
            shutil.copyfile(str(combined_filtered), str(final_fasta))
        elif args.dedup_tool == "mmseqs":
            mm_dir = out / "mmseqs_work"
            mm_tmp = mm_dir / "tmp"
            mm_tmp.mkdir(parents=True, exist_ok=True)
            seq_db = mm_dir / "seqDB"
            clu_db = mm_dir / "clusterDB"
            rep_db = mm_dir / "repSeqDB"
            run_cmd([tools["mmseqs"], "createdb", combined_filtered, seq_db])
            run_cmd(
                [
                    tools["mmseqs"],
                    "linclust",
                    seq_db,
                    clu_db,
                    mm_tmp,
                    "--min-seq-id",
                    "{:.4f}".format(args.dedup_id),
                    "--cov-mode",
                    "1",
                    "-c",
                    "{:.4f}".format(args.dedup_cov),
                    "--cluster-mode",
                    "0",
                    "--threads",
                    args.threads,
                ]
            )
            run_cmd([tools["mmseqs"], "result2repseq", seq_db, clu_db, rep_db])
            run_cmd([tools["mmseqs"], "convert2fasta", rep_db, final_fasta])
            if not args.keep_intermediates and mm_dir.is_dir():
                shutil.rmtree(mm_dir)
        elif args.dedup_tool == "cdhit":
            run_cmd(
                [
                    tools["cdhit"],
                    "-i",
                    combined_filtered,
                    "-o",
                    final_fasta,
                    "-c",
                    "{:.4f}".format(args.dedup_id),
                    "-aS",
                    "{:.4f}".format(args.dedup_cov),
                    "-M",
                    "0",
                    "-T",
                    args.threads,
                ]
            )
        if not args.keep_intermediates and combined_filtered.is_file():
            combined_filtered.unlink()

        manifest["stats"]["final_assembly"] = fasta_stats(final_fasta)
        summary_rows = []
        for stage_name in ("rnaviral_raw", "rnaspades_raw", "combined_filtered", "final_assembly"):
            st = manifest["stats"].get(stage_name)
            if st is not None:
                summary_rows.append(
                    {
                        "stage": stage_name,
                        "contigs": st["contigs"],
                        "total_bp": st["total_bp"],
                        "n50": st["n50"],
                        "max_len": st["max_len"],
                        "gc_pct": st["gc_pct"],
                    }
                )
        with (out / "assembly_summary.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=["stage", "contigs", "total_bp", "n50", "max_len", "gc_pct"],
                delimiter="\t",
            )
            writer.writeheader()
            writer.writerows(summary_rows)

        manifest.update(
            status="completed",
            final_assembly=str(final_fasta),
            mapping_reads1=str(map_r1),
            mapping_reads2=str(map_r2),
            assembly_reads1=str(asm_r1),
            assembly_reads2=str(asm_r2),
            finished=time.time(),
        )
        save()
        print(json.dumps(manifest, indent=2))
        return manifest
    except BaseException as exc:
        manifest.update(status="failed", error=repr(exc))
        save()
        raise


def main():
    args = build_arg_parser().parse_args()
    run_assembly(args)


if __name__ == "__main__":
    main()
