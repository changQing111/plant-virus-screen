#!/usr/bin/env python3
"""End-to-end assembly (optional), enhanced discovery, and auditable reporting."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def _has_flag(argv, flag):
    return any(tok == flag or tok.startswith(flag + "=") for tok in argv)


def _assembly_flags_used(args):
    used = []
    if args.skip_qc:
        used.append("--skip-qc")
    if args.qc_min_qual is not None:
        used.append("--qc-min-qual")
    if args.qc_min_len is not None:
        used.append("--qc-min-len")
    if args.rrna_filter != "none":
        used.append("--rrna-filter")
    if args.rrna_db is not None:
        used.append("--rrna-db")
    if args.rrna_k is not None:
        used.append("--rrna-k")
    if args.rrna_hdist is not None:
        used.append("--rrna-hdist")
    if args.normalize:
        used.append("--normalize")
    if args.norm_target is not None:
        used.append("--norm-target")
    if args.norm_min is not None:
        used.append("--norm-min")
    if args.assembler is not None:
        used.append("--assembler")
    if args.rnaspades_output is not None:
        used.append("--rnaspades-output")
    if args.min_contig_len is not None:
        used.append("--min-contig-len")
    if args.collapse_spades_isoforms:
        used.append("--collapse-spades-isoforms")
    if args.dedup_tool is not None:
        used.append("--dedup-tool")
    if args.dedup_id is not None:
        used.append("--dedup-id")
    if args.dedup_cov is not None:
        used.append("--dedup-cov")
    if args.memory_gb is not None:
        used.append("--memory-gb")
    if args.bbtools_memory_gb is not None:
        used.append("--bbtools-memory-gb")
    if args.keep_intermediates:
        used.append("--keep-intermediates")
    return used


def build_assembly_cmd(args, out_dir, preflight=False):
    cmd = [
        sys.executable,
        str(ROOT / "enhanced_v1/assemble.py"),
        "--reads1",
        str(args.reads1),
        "--reads2",
        str(args.reads2),
        "--out",
        str(out_dir),
        "--threads",
        str(args.threads),
    ]
    if args.memory_gb is not None:
        cmd += ["--memory-gb", str(args.memory_gb)]
    if args.bbtools_memory_gb is not None:
        cmd += ["--bbtools-memory-gb", str(args.bbtools_memory_gb)]
    if args.skip_qc:
        cmd.append("--skip-qc")
    if args.qc_min_qual is not None:
        cmd += ["--qc-min-qual", str(args.qc_min_qual)]
    if args.qc_min_len is not None:
        cmd += ["--qc-min-len", str(args.qc_min_len)]
    if args.rrna_filter != "none":
        cmd += ["--rrna-filter", args.rrna_filter]
    if args.rrna_db is not None:
        cmd += ["--rrna-db", str(args.rrna_db)]
    if args.rrna_k is not None:
        cmd += ["--rrna-k", str(args.rrna_k)]
    if args.rrna_hdist is not None:
        cmd += ["--rrna-hdist", str(args.rrna_hdist)]
    if args.normalize:
        cmd.append("--normalize")
    if args.norm_target is not None:
        cmd += ["--norm-target", str(args.norm_target)]
    if args.norm_min is not None:
        cmd += ["--norm-min", str(args.norm_min)]
    if args.assembler is not None:
        cmd += ["--assembler", args.assembler]
    if args.rnaspades_output is not None:
        cmd += ["--rnaspades-output", args.rnaspades_output]
    if args.min_contig_len is not None:
        cmd += ["--min-contig-len", str(args.min_contig_len)]
    if args.collapse_spades_isoforms:
        cmd.append("--collapse-spades-isoforms")
    if args.dedup_tool is not None:
        cmd += ["--dedup-tool", args.dedup_tool]
    if args.dedup_id is not None:
        cmd += ["--dedup-id", str(args.dedup_id)]
    if args.dedup_cov is not None:
        cmd += ["--dedup-cov", str(args.dedup_cov)]
    if args.keep_intermediates:
        cmd.append("--keep-intermediates")
    if preflight:
        cmd.append("--preflight")
    return cmd


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "Provide --query for discovery from an existing assembly, omit --query with --reads1/--reads2 "
            "to run integrated de novo assembly (fastp -> optional rRNA depletion -> optional BBNorm -> "
            "SPAdes -> dedup) before discovery, or use --existing-results for reporting only. "
            "Unrecognized options are forwarded to enhanced_v1/pipeline.py."
        ),
    )
    p.add_argument("--enhanced", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--existing-results", type=Path)
    p.add_argument("--query", type=Path, help="Existing assembly FASTA (omit to assemble from --reads1/--reads2)")
    p.add_argument("--reads1", type=Path, help="Forward paired-end FASTQ (used for assembly and/or read mapping)")
    p.add_argument("--reads2", type=Path, help="Reverse paired-end FASTQ (used for assembly and/or read mapping)")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--vmr", required=True, type=Path)
    p.add_argument("--nt-fasta", required=True, type=Path)
    p.add_argument("--protein-fasta", required=True, type=Path)
    p.add_argument("--plots", choices=["all", "supported", "none"], default="supported")
    p.add_argument("--pdf", action="store_true")
    p.add_argument("--mapping-breadth", type=float, default=0.8)
    p.add_argument("--mapping-depth", type=float, default=5.0)

    # Integrated upstream assembly options (used when --query is omitted)
    asm = p.add_argument_group("De novo assembly options (when --query is omitted)")
    asm.add_argument("--memory-gb", type=int, default=None, help="Memory limit in GB for SPAdes (default: 64)")
    asm.add_argument("--bbtools-memory-gb", type=int, default=None, help="Java heap limit in GB for BBDuk/BBNorm (default: min(memory-gb, 31))")
    asm.add_argument("--skip-qc", action="store_true", help="Skip fastp QC before assembly")
    asm.add_argument("--qc-min-qual", type=int, default=None)
    asm.add_argument("--qc-min-len", type=int, default=None)
    asm.add_argument("--rrna-filter", choices=["none", "bbduk", "sortmerna"], default="none")
    asm.add_argument("--rrna-db", type=Path, default=None, help="rRNA FASTA for BBDuk/SortMeRNA depletion")
    asm.add_argument("--rrna-k", type=int, default=None)
    asm.add_argument("--rrna-hdist", type=int, default=None)
    asm.add_argument("--normalize", action="store_true", help="Enable BBNorm k-mer depth normalization for assembly only")
    asm.add_argument("--norm-target", type=int, default=None)
    asm.add_argument("--norm-min", type=int, default=None)
    asm.add_argument("--assembler", choices=["dual", "rnaviral", "rnaspades"], default=None)
    asm.add_argument("--rnaspades-output", choices=["hard_filtered", "transcripts", "soft_filtered"], default=None)
    asm.add_argument("--min-contig-len", type=int, default=None)
    asm.add_argument("--collapse-spades-isoforms", action="store_true")
    asm.add_argument("--dedup-tool", choices=["mmseqs", "cdhit", "none"], default=None)
    asm.add_argument("--dedup-id", type=float, default=None)
    asm.add_argument("--dedup-cov", type=float, default=None)
    asm.add_argument("--keep-intermediates", action="store_true")

    a, extra = p.parse_known_args()
    for f in [a.vmr, a.nt_fasta, a.protein_fasta]:
        if not f.is_file():
            p.error("Missing file: " + str(f))
    if not 0 <= a.mapping_breadth <= 1 or a.mapping_depth < 0:
        p.error("Invalid coverage thresholds")
    if a.threads < 1:
        p.error("threads must be positive")

    asm_used = _assembly_flags_used(a)
    if a.existing_results:
        if extra or a.query or a.reads1 or a.reads2 or asm_used:
            p.error("Discovery/assembly options cannot be used with --existing-results")

    run_assembly_stage = a.existing_results is None and a.query is None
    if not run_assembly_stage and asm_used:
        p.error("Assembly options ({}) cannot be used with --query".format(", ".join(asm_used)))
    if run_assembly_stage and not (a.reads1 and a.reads2):
        p.error("Provide --query for an existing assembly, or --reads1 and --reads2 to assemble from reads")

    no_mapping = _has_flag(extra, "--no-mapping")

    def discovery_cmd(query_path, map_r1, map_r2, preflight_missing_query=False):
        cmd = [
            sys.executable,
            str(ROOT / "enhanced_v1/pipeline.py"),
            "--query",
            str(query_path),
            "--out",
            str(a.out / "discovery"),
            "--threads",
            str(a.threads),
        ]
        if not no_mapping and map_r1 and map_r2:
            cmd += ["--reads1", str(map_r1), "--reads2", str(map_r2)]
        if preflight_missing_query:
            cmd.append("--allow-missing-query")
        cmd += extra
        return cmd

    if _has_flag(extra, "--preflight"):
        if a.existing_results:
            p.error("--preflight applies to discovery/assembly only")
        if run_assembly_stage:
            subprocess.run(build_assembly_cmd(a, a.out / "assembly", preflight=True), check=True)
            subprocess.run(
                discovery_cmd(a.out / "assembly/merged_representatives.fasta", a.reads1, a.reads2, preflight_missing_query=True),
                check=True,
            )
        else:
            subprocess.run(discovery_cmd(a.query, a.reads1, a.reads2), check=True)
        return

    a.out.mkdir(parents=True, exist_ok=False)
    manifest = {
        "status": "running",
        "mode": "existing_results" if a.existing_results else ("assemble_and_discover" if run_assembly_stage else "discover_from_assembly"),
        "arguments": {k: str(v) if isinstance(v, Path) else v for k, v in vars(a).items()},
        "discovery_arguments": extra,
    }

    def save():
        (a.out / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    save()
    try:
        source = a.existing_results
        if source is None:
            query_path = a.query
            map_r1 = a.reads1
            map_r2 = a.reads2
            if run_assembly_stage:
                asm_dir = a.out / "assembly"
                subprocess.run(build_assembly_cmd(a, asm_dir, preflight=False), check=True)
                asm_manifest = json.loads((asm_dir / "assembly_manifest.json").read_text(encoding="utf-8"))
                query_path = Path(asm_manifest["final_assembly"])
                map_r1 = Path(asm_manifest["mapping_reads1"])
                map_r2 = Path(asm_manifest["mapping_reads2"])
                manifest["assembly"] = {
                    "manifest": str(asm_dir / "assembly_manifest.json"),
                    "final_assembly": str(query_path),
                    "mapping_reads1": str(map_r1),
                    "mapping_reads2": str(map_r2),
                    "stats": asm_manifest.get("stats", {}),
                }
                save()
            source = a.out / "discovery"
            subprocess.run(discovery_cmd(query_path, map_r1, map_r2), check=True)
        from report import build

        result = build(
            source,
            a.out / "report",
            a.vmr,
            a.nt_fasta,
            a.protein_fasta,
            a.plots,
            a.pdf,
            a.mapping_breadth,
            a.mapping_depth,
        )
        manifest.update(status="completed", validation=result)
        save()
    except BaseException as exc:
        manifest.update(status="failed", error=repr(exc))
        save()
        raise


if __name__ == "__main__":
    main()
