# Alternative cross-assembly gradients (#322)

Research note. The default gradient is `evidence_cov_frac`, the fraction of an
ONT node covered by Illumina contigs. This note compares it with
`evidence_identity`, Illumina depth, and two combinations, on the recorded runs
described in [repeat-graph-comparison.md](repeat-graph-comparison.md) (Flye
2.9.6-b1802 on simulated ONT reads, MEGAHIT 1.2.9 on InSilicoSeq Illumina reads,
minimap2 2.31).

Reproduce from the repository root with minimap2 on `PATH`:

    python scripts/cross_assembly_gradients.py

Outputs: [benchmarks/cross-assembly-gradients.tsv](benchmarks/cross-assembly-gradients.tsv)
(one row per ONT budget, Illumina budget, and graph) and
[benchmarks/cross-assembly-gradient-nodes.tsv](benchmarks/cross-assembly-gradient-nodes.tsv)
(one row per node).

## Candidates

| Gradient | What it measures | When it misleads |
| --- | --- | --- |
| `cov_frac` (`evidence_cov_frac`) | Share of the node supported by Illumina contigs. | Low Illumina budget leaves real nodes uncovered; repeats can be covered by contigs of another genome. |
| `identity` (`evidence_identity`) | Alignment-length-weighted identity of the primary Illumina alignments. It reflects the ONT consensus quality where Illumina agrees. | It is 0 when nothing aligns, and otherwise close to 1 on every aligned node, so it separates "aligned" from "not aligned" more than it grades support. Repeats align at high identity to the wrong copy. |
| `hit_count` (`evidence_depth` as written today) | Number of primary alignment records on the node. | It counts fragments, not read depth, and grows with contig fragmentation. |
| `illumina_depth` (`evidence_depth` as the task defines it) | Alignment-length-weighted MEGAHIT `multi=` depth of the aligned contigs. It reflects abundance. | It scales with the Illumina read budget and with genome abundance; a rare genome looks unsupported. |
| `cov_x_identity` | Coverage fraction weighted by identity. | Almost equal to `cov_frac`, because identity is near 1 wherever anything aligns. |
| `cov_rank_plus_depth_rank` | Sum of within-graph ranks of `cov_frac` and `illumina_depth`, a two-dimensional gradient reduced to one score. | Mixes support and abundance; ranks are relative to the graph. |

Note: the column written as `evidence_depth` by
`colour_by_evidence_assembly_with_bridges` is the number of primary alignment
records, not the MEGAHIT depth named in the task. Both are reported.

Truth is taken from the pinned genomes only (never from colouring): minimap2
`asm5` of each node against the genomes. `node_error` is `1 - identity` over the
node's alignments. `misplaced` is 1 when the node is unmapped or at least two
genomes each carry 10% or more of its aligned bases.

## Numbers

Spearman correlation of each gradient with `node_error` (negative means higher
gradient, lower error):

| ONT reads | Illumina reads | Graph | Nodes | Misplaced | Node error range | `cov_frac` | `identity` | `hit_count` | `illumina_depth` | `cov_x_identity` | rank sum |
| ---: | ---: | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 400 | 400 | `graph_before_rr` | 18 | 1 | 0.006–0.022 | NA | NA | NA | NA | NA | NA |
| 400 | 4000 | `graph_before_rr` | 18 | 1 | 0.006–0.022 | −0.303 | −0.400 | −0.201 | −0.148 | −0.303 | −0.228 |
| 400 | 400 | `assembly_graph` | 16 | 0 | 0.000–0.015 | −0.373 | −0.373 | −0.369 | −0.373 | −0.373 | −0.373 |
| 400 | 4000 | `assembly_graph` | 16 | 0 | 0.000–0.015 | −0.265 | −0.682 | −0.032 | −0.112 | −0.265 | −0.178 |
| 4000 | 400 | `graph_before_rr` | 11 | 0 | 0.000–0.002 | −0.121 | −0.027 | −0.074 | −0.027 | −0.121 | −0.074 |
| 4000 | 4000 | `graph_before_rr` | 11 | 0 | 0.000–0.002 | −0.482 | −0.009 | 0.114 | −0.764 | −0.482 | −0.662 |
| 4000 | 400 | `assembly_graph` | 5 | 0 | 0.000–0.000 | NA | NA | NA | NA | NA | NA |
| 4000 | 4000 | `assembly_graph` | 5 | 0 | 0.000–0.000 | NA | NA | NA | NA | NA | NA |

NA means the gradient or the error is constant, so the correlation is undefined.

AUC for ranking misplaced nodes above the others can be computed only for
`graph_before_rr` at 400 ONT reads, which has one misplaced node (`edge_19`,
T3/T7). At 400 Illumina reads every gradient is 0 on every node (AUC 0.5). At
4000 Illumina reads: `cov_frac` 0.824, `identity` 0.235, `hit_count` 1.000,
`illumina_depth` 0.882, `cov_x_identity` 0.824, rank sum 0.853. One positive node
is not evidence of a difference between gradients.

## Survival through compaction and CGT

All gradients are numeric CFA node columns. `cfa_to_cdbg` keeps per-node values
in the CFA node mapping, and `transfer_annotations` copies CFA columns onto the
CDBG as `internal_node` rows, where `aggregate_annotations` can collapse them per
unitig (for example with a length-weighted mean). The CGT feature layer
(`bench/features.py`) writes k-mer composition and `coverage` only, so a gradient
reaches CGT features only through an annotation sidecar or a colour channel. This
is the same for every candidate, so it does not favour one gradient.

Consumer usefulness (metaMalevich, ParaGVAE, BubbleBlower) was not measured: no
consumer reads these columns today, and ParaGVAE is not checked out on this box.
It is left as further work.

## Recommendation

Keep `evidence_cov_frac` as the main gradient and do not add a second namespace
now. On these runs no alternative separates node error better in a consistent
way: `identity` is near 1 wherever anything aligns, `illumina_depth` tracks the
read budget and abundance, and `cov_x_identity` follows `cov_frac`. The default
does not change, so subtasks 1 and 4 need no change.

Limits: 5–18 nodes per graph, at most one misplaced node, and node error below
2.2%. The comparison should be repeated on a larger community with more errors
before another gradient is added.
