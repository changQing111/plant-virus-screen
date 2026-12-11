# Workflow diagram

![plant-virus-screen workflow](workflow_figure.png)

Editable vector files: [workflow_figure.svg](workflow_figure.svg) · [workflow_figure.pdf](workflow_figure.pdf).

Read cleaning, optional host-reference-free rRNA depletion (`BBDuk`/`SortMeRNA`),
optional assembly-only depth normalization (`BBNorm`), complementary SPAdes assembly
(`--rnaviral` / `--rna`) and high-identity deduplication (`MMseqs2`/`CD-HIT-EST`)
can now be run either upstream or directly via `screen_virus_res.sh` (by omitting
`--query` and supplying `--reads1`/`--reads2`). Arrows show data dependencies, not
concurrent execution. All candidates remain retained, including source conflicts.

```mermaid
flowchart TD
    S["Optional integrated assembly: fastp -> rRNA filter -> BBNorm -> SPAdes -> dedup"]
    A["Full assembly + optional un-normalized paired reads"]
    B["Candidate union: BLASTN / DIAMOND / curated RdRp HMM"]
    C["Regional competition + optional full-assembly read mapping"]
    D["VMR annotation + A-D grades + discovery priority + mapping_flag"]
    E["Validated report + plots"]
    R["Completed existing results: preserve source policy"]
    F["Optional assembly diagnostics: mapping BAM"]
    G["Optional gene tree: curated homologs + MAFFT + IQ-TREE"]
    S -.-> A
    A --> B --> C --> D --> E
    R -.-> D
    C -.-> F
    E -.-> G
```

Fresh discovery uses accession/name-matched `curated_core_v1` HMM profiles and
same-strand interval competition (`regional_v1`), not global best-hit assignment.
The six-model panel is incomplete. See [English README](../README.md) or
[中文说明](../README.zh-CN.md) for exact models, overlap/score rules and limitations.

A–D grades and `discovery_priority` are distinct. Grade D applies to a cellular
summary; `review_conflict` additionally covers mixed/ambiguous regional evidence.
Novelty-review candidates need no nt hit, but priority does not establish novelty
or resolve unclassified competition. The evidence types are not independent.

Existing-result mode skips discovery and mapping and preserves the source
competition policy; it does not apply the new HMM panel retrospectively.
Default supported plotting includes A/B and novelty-review candidates.
Plot selection never changes candidate retention.

Assembly diagnostics and homolog-specific gene trees are optional separate
outputs, not automatic report-grade upgrades. Gene trees require manually curated
homologs and references; they do not confirm species or plant infection.
