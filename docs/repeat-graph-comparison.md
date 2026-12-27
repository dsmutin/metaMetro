# `graph_before_rr.gfa` versus `assembly_graph.gfa` (#319)

Research note. It compares the Flye repeat graph before repeat resolution
(`20-repeat/graph_before_rr.gfa`, the default base graph of
`phage_species_5_hybrid`) with the final `assembly_graph.gfa` of the same Flye
run, and records a recommendation.

## Runs and inputs

No NanoSim/CAMISIM ONT library could be generated on this box (the Samovar
install cannot run CAMISIM), so the ONT reads are simulated by uniform sampling from the genomes, which is **not** the
NanoSim model of the recorded run in [repeat-graph-run.md](repeat-graph-run.md).
The inputs used for the tables are committed under
[benchmarks/repeat-graph/](benchmarks/repeat-graph/), so the tables can be
recomputed without the simulators:

| Input | Command |
| --- | --- |
| ONT reads, 400 and 4000 reads, seed 1 | long reads sampled uniformly from the five pinned T-phage genomes (T1, T3, T4, T5, T7), log-normal length (median about 4 kb), 8% substitution/indel error |
| Flye 2.9.6-b1802 | `flye --nano-raw ont<N>.fastq --meta --out-dir flye<N> -t 4` |
| Illumina reads, 400 and 4000 pairs, seed 42 | `iss generate --seed 42 --genomes phages.fa --abundance uniform --n_reads <N> --model hiseq -o ill<N>` (InSilicoSeq) |
| MEGAHIT 1.2.9 | `megahit -1 ill<N>_R1.fastq -2 ill<N>_R2.fastq -t 4 -o mh<N> --k-list 21` |
| Evidence graph | `megahit_toolkit contig2fastg 21 mh4000/final.contigs.fa > mh4000/final.contigs.fastg` |
| Alignment | minimap2 2.31 (`asm20` for Illumina contigs on ONT nodes through `align_evidence`, `asm5` for segments on genomes and between the two graphs) |

Reproduce from the repository root with minimap2 on `PATH`:

    python scripts/repeat_graph_comparison.py
    python scripts/repeat_graph_comparison.py --output /tmp/repeat-graph-comparison.tsv

The script rewrites [benchmarks/repeat-graph-comparison.tsv](benchmarks/repeat-graph-comparison.tsv)
and [benchmarks/repeat-graph-segment-mapping.tsv](benchmarks/repeat-graph-segment-mapping.tsv).

## Numbers

Structure and compaction (independent of the Illumina budget):

| ONT reads | Graph | Segments | Links | Length min / median / max | Segments < 10 kb | Branch / join nodes | Bubble sources | CDBG unitigs / links | dp min / median / max |
| ---: | --- | ---: | ---: | --- | ---: | --- | ---: | --- | --- |
| 400 | `graph_before_rr` | 18 | 7 | 5,264 / 13,570 / 70,308 | 5 | 0 / 1 | 0 | 16 / 5 (`chain`) | 3 / 3.5 / 9 |
| 400 | `assembly_graph` | 16 | 3 | 9,140 / 14,389 / 79,682 | 3 | 0 / 0 | 0 | 16 / 3 (`chain`) | 3 / 4 / 11 |
| 4000 | `graph_before_rr` | 11 | 14 | 4,045 / 15,122 / 168,762 | 4 | 3 / 1 | 2 | 11 / 14 (`chain`) | 34 / 45 / 98 |
| 4000 | `assembly_graph` | 5 | 8 | 38,143 / 48,836 / 168,903 | 0 | 0 / 0 | 0 | 5 / 8 (`chain`) | 42 / 54 / 58 |

Flye writes links with overlap `0M`, so chain compaction merges only unbranched
pairs: at 400 ONT reads `graph_before_rr` goes from 18 segments to 16 unitigs,
and every other graph keeps one unitig per segment.

Illumina matching and subtask-4 signals:

| ONT reads | Illumina reads | Graph | Illumina contigs aligned | Nodes contained in one contig | Secondary alignments (on multi-genome nodes) | `evidence_cov_frac` min / median / max | Nodes ≥ 0.5 | `evidence_group` | Confirmed edges | Bridge candidates |
| ---: | ---: | --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: |
| 400 | 400 | `graph_before_rr` | 0 / 2 (0.00) | 0 | 0 (0) | 0.000 / 0.000 / 0.000 | 0 | 0 | 0 | 0 |
| 400 | 400 | `assembly_graph` | 2 / 2 (1.00) | 0 | 0 (0) | 0.000 / 0.000 / 0.009 | 0 | 0 | 0 | 0 |
| 400 | 4000 | `graph_before_rr` | 136 / 180 (0.76) | 0 | 1 (1) | 0.000 / 0.048 / 0.648 | 1 | 1 | 1 | 0 |
| 400 | 4000 | `assembly_graph` | 151 / 180 (0.84) | 0 | 3 (0) | 0.000 / 0.034 / 0.670 | 1 | 0 | 0 | 0 |
| 4000 | 400 | `graph_before_rr` | 2 / 2 (1.00) | 0 | 0 (0) | 0.000 / 0.000 / 0.014 | 0 | 0 | 0 | 0 |
| 4000 | 400 | `assembly_graph` | 2 / 2 (1.00) | 0 | 0 (0) | 0.000 / 0.000 / 0.006 | 0 | 0 | 0 | 0 |
| 4000 | 4000 | `graph_before_rr` | 165 / 180 (0.92) | 0 | 0 (0) | 0.019 / 0.443 / 0.743 | 4 | 1 | 1 | 0 |
| 4000 | 4000 | `assembly_graph` | 171 / 180 (0.95) | 0 | 6 (0) | 0.019 / 0.436 / 0.505 | 1 | 0 | 0 | 0 |

No ONT node lies wholly inside one Illumina contig, because the MEGAHIT contigs
are short (median 337 bp at 4000 reads) and the ONT segments are kilobases long.
The 400-read Illumina budget gives 2 contigs, so its rows carry almost no signal.

Genome correspondence (minimap2 `asm5` against the pinned genomes; a segment is
multi-genome when two or more genomes each carry at least 10% of its aligned bases):

| ONT reads | Graph | Single-genome segments | Multi-genome segments | Unmapped | Genome coverage T1, T3, T4, T5, T7 |
| ---: | --- | ---: | ---: | ---: | --- |
| 400 | `graph_before_rr` | 17 | 1 | 0 | 0.873, 0.812, 0.717, 0.757, 0.839 |
| 400 | `assembly_graph` | 16 | 0 | 0 | 0.892, 0.903, 0.767, 0.769, 0.652 |
| 4000 | `graph_before_rr` | 11 | 0 | 0 | 1.000, 0.645, 0.995, 1.000, 1.000 |
| 4000 | `assembly_graph` | 5 | 0 | 0 | 1.000, 0.998, 1.000, 0.916, 1.000 |

At 4000 ONT reads the T3 coverage of `graph_before_rr` (0.645) is lower than that
of `assembly_graph` (0.998): parts of T3 are collapsed into segments that align
best to T7 (`edge_10`, `edge_15`), which is what an unresolved repeat graph does
with shared sequence. The multi-genome segment at 400 ONT reads is `edge_19`
(T3 and T7).

## Refine options for `graph_before_rr`

| Option | What it does | Cost | Contract 2 |
| --- | --- | --- | --- |
| Chain compaction (`cfa_to_cdbg`) | Already applied on the way to CDBG. Merges unbranched `++` chains; with `0M` links it merged 2 of 18 segments at 400 ONT reads and none at 4000. | None, already in the pipeline. | Not affected: compaction is Contract 5 and keeps every sequence. |
| Drop very short segments | Removes segments below a length cut and their links. Below 10 kb: 5 of 18 segments and 4 links at 400 reads, 4 of 11 segments and 8 links at 4000 reads (`graph_before_rr`); 0 segments at 4000 reads for `assembly_graph`. The filtered GFA still loads. | Loses sequence and breaks paths through the removed segments; the cut is arbitrary. | **Breaks Contract 2** ("losing sequences, connectivity"). Not recommended. |
| Read the `dp` tag as ONT depth | `gfa_to_cfa` already reads `dp` (and `KC`) into node `coverage` with `coverage_unit: depth` (since `dac237d`, #242), so both graphs already carry ONT depth. | None. | Adding coverage is explicitly non-breaking. Already done. |
| Switch to `assembly_graph.gfa` | Uses the graph after repeat resolution: fewer, longer segments, no branches or bubbles on these runs, different Flye ids. | Loses the repeat/branch structure that bubbles and bridges describe. | Not a Contract 2 change: both files are assembly graphs loaded by the same loader. |

## Mapping node ids between the two graphs

Flye renumbers edges, so ids do not match. Aligning `graph_before_rr` segments
to `assembly_graph` segments (minimap2 `asm5`) maps every segment:

* 400 ONT reads: 18 segments map to 16 `assembly_graph` segments, aligned
  fraction 0.62–1.00, identity 0.973–0.994. `edge_18` and `edge_19` both map to
  `edge_11`; `edge_26` and `edge_27` both map to `edge_16`.
* 4000 ONT reads: 11 segments map to 5, aligned fraction ≥ 0.995, identity
  ≥ 0.998. `edge_4`, `edge_17`, `edge_18` map to `edge_1`; `edge_10`, `edge_13`,
  `edge_15`, `edge_21` map to `edge_2`; `edge_14`, `edge_22` map to `edge_3`.

So a colouring can be transferred by alignment, many-to-one, from
`graph_before_rr` segments to the `assembly_graph` segment that contains them.
The full table is in
[benchmarks/repeat-graph-segment-mapping.tsv](benchmarks/repeat-graph-segment-mapping.tsv).

## BenchSpec and metadata

The base graph file is chosen by `select_flye_base_gfa` and is not recorded in
`manifest.yaml`. A fallback to `assembly_graph.gfa` (when `graph_before_rr.gfa`
is missing or empty) would therefore be invisible to consumers. A metadata field
such as `base_graph: 20-repeat/graph_before_rr.gfa` in `manifest.yaml`, included
in the identity, would make the choice explicit. No new `BenchSpec` field is
needed while the choice is fixed per benchmark.

## Recommendation

Keep `20-repeat/graph_before_rr.gfa` as the default base graph, unrefined:

* it keeps the branches and bubbles (3 branch nodes and 2 bubble sources at 4000
  ONT reads, versus none in `assembly_graph`), which is the structure that the
  cross-assembly merge and bridge signals describe;
* chain compaction already happens in `cfa_to_cdbg`, `dp` is already read, and
  dropping short segments would break Contract 2;
* the default does not change, so subtasks 2 and 3 need no change. Recording the
  chosen file in `manifest.yaml` is a small optional follow-up.

Limits: the graphs are tiny (5–18 segments), the ONT reads are not NanoSim
reads, and the 400-read Illumina budget is uninformative. The T3 coverage gap in
`graph_before_rr` at 4000 ONT reads is the one result that favours
`assembly_graph`. The comparison should be repeated on a larger community, and
with NanoSim reads, before the default is treated as settled.
