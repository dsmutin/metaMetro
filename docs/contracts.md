# Pipeline contracts

Each stage is a contract. The implementation underneath it is not. Contract versions are independent of the package `VERSION` file and are pinned in `metametro.contracts.CONTRACTS`.

| Contract | `CONTRACTS` key | Version | Responsibility |
| --- | --- | --- | --- |
| 1 genome → metagenome | `genome_to_metagenome` | 1.0 | Biological simulation |
| 2 metagenome → graph | `metagenome_to_graph` | 1.0 | Graph construction |
| 3 graph → CFA | `graph_to_cfa` | 1.0 | Canonical representation |
| 3a CFA augmentation (assembly-on-assembly) | `augment_cfa` | 1.0 | Augment a base CFA with additional assemblies/alignments |
| 4 CFA colouring | `colour_cfa` | 1.0 | Colour layers on CFA |
| 4a Edge colouring (sub-contract of 4) | `edge_colouring` | 1.0 | Derive CFA edge colours from vertex colours |
| 5 CFA → CDBG | `cfa_to_cdbg` | 1.0 | Compaction |
| 6 CDBG → CGT | `cdbg_to_cgt` | 1.0 | Tensorization |
| 7 DS on CGT | `ds_on_cgt` | 1.0 | Graph analysis |
| Colour filter (not a stage) | `filter_colours` | 1.0 | Colour subset on a CFA, CDBG, or CGT; see "Colour filter" below |

Colouring is a CFA operation. Other measurements may be copied onto the CDBG annotation sidecar after compaction; that copy is not part of Contract 5 and does not change topology. CDBG owns compacted topology. CGT owns the dense numeric arrays used at runtime. The sidecar is not a fourth graph format and it is not a CGT matrix. Downstream analysis still sees the CGT API. For downstream tools (#1360), the bench directory is the exchange unit: CDBG (ToCUMG) is the primary graph output (Contract 5), CGT is the primary ML/GNN output (Contracts 6–7), and CFA remains the semantic source of truth. Only non-gold colour layers (and their optional weights, classes, and relations) enter downstream solvers; `gold_namespaces` in `manifest.yaml` live in `ground_truth/` for scoring only (see [manifest.md](manifest.md) §6).

Identity that must survive:

```text
genome → read → CFA node → CDBG unitig → CGT dense id → DS result
CFA edge → CDBG link or internal edge id → CGT CSR slot (links only)
```

`metametro.identity` reads those ids from the objects above. It does not add a fourth graph format. A CDBG link id is the CFA edge id. A CGT CSR slot is that link id after the same sort used for edge features. Edges absorbed into a unitig stay on the unitig and are not CSR edges.

## Contract 1 — genome → metagenome

Input: a directory of nucleotide FASTA files. The FASTA record id is `genome_id` and must be unique. Taxonomy and strain metadata are optional.

Output:

```text
reads.fastq
metadata.tsv          # read_id, sample_id, library_id, technology, genome_id, ambiguous
ground_truth/read_to_genome.tsv
```

`sample_id` identifies the biological sample; `library_id` and `technology` (e.g. `illumina`, `ont`, `synthetic`) distinguish libraries from the same sample such as hybrid ONT + Illumina benches (#1361). `load_read_metadata` reads both the 6-column table and legacy 4-column `metadata.tsv` files (defaulting missing `library_id`/`technology` to empty strings). `ground_truth/read_to_genome.tsv` keeps the 4-column scoring schema (`read_id`, `sample_id`, `genome_id`, `ambiguous`). `ambiguous=yes` is required when a read cannot be tied to one genome. The in-process mock never emits ambiguous reads: each read is sliced from one genome. `read_id` values in `metadata.tsv` must be non-empty and unique (`load_read_metadata` rejects empty or duplicate ids, #1367). Interleaved paired-end FASTQ files are rejected by `read_fastq` by default; normalize them to separate R1/R2 files with `deinterleave_fastq` before downstream contracts (#1367). The external baseline is `samovar generate` (InSilicoSeq). See `samovar_generate_command`.

The mock uses two genomes that share `ACGTACGTACGTACGT` and differ in both flanks, with more than one read count per sample.

Breaking: a read format that drops `genome_id`, or ground truth that cannot be recovered. Adding metadata columns is non-breaking.

## Contract 2 — metagenome → graph

Input: FASTQ, or an existing assembly the backend can read. Output is a directed graph whose vertices have `node_id` and `sequence`, and whose edges have `edge_id`, `source`, and `target`. De Bruijn graphs publish `k`. Coverage is optional; when present its unit must be stated.

The in-process builder `dbg_from_sequences` emits one node per observed k-mer and one edge per successive pair inside a sequence. Node ids are assigned in sorted k-mer order, so the same sequences produce the same ids.

The external baseline runs MEGAHIT. `contigs_to_dbg` turns `final.contigs.fa` into a k-mer de Bruijn graph. `contig_overlap_graph` keeps each contig as one node and adds an edge only when the sequences overlap by exactly `k - 1`. The T-phage script does not use those two builders for the baseline graph. It reads `intermediate_contigs/k{k}.contigs.fa` through `megahit_toolkit contig2fastg`. That FASTG still has bubbles and branch/join edges; `final.contigs.fa` is the linear result after those are resolved. `fastg_to_cfa` stores each contig once. A trailing `'` is the reverse strand and is stored as edge orientation `++`, `+-`, `-+`, or `--`. MEGAHIT edges overlap by the assembly `k`, so the CFA de Bruijn parameter is `k + 1` and compaction checks that same overlap. `megahit_command` passes `--keep-tmp-files`.

Breaking: losing sequences, connectivity, or unique ids. Adding coverage or swapping the assembler while preserving those semantics is non-breaking.

## Contract 3 — graph → CFA

Input: any graph that already satisfies Contract 2. Output: the minimal CFA directory (`metadata.yaml`, `nodes.fna`, `nodes.tsv`, `edges.tsv`). CFA ids are the semantic ids. A backend id that differs from the CFA id must be stored beside it; the minimal de Bruijn builder uses the CFA id as the only id, so no extra map is written.

Breaking: changing what `node_id` means, dropping sequence, or making the topology unrecoverable. New optional columns are non-breaking.

### Contract 3a — CFA augmentation / assembly-on-assembly (`augment_cfa` 1.0)

`augment_cfa` (#304) augments a base CFA (e.g. a short-read de Bruijn assembly) with one or more additional assemblies or alignment artifacts (e.g. long-read metaFlye/metaMDBG contigs, OLC graphs, or read-to-graph alignments) without introducing a fourth graph format.

- **Input:** a valid base CFA + one or more additional assembly graphs/FASTA contigs or alignment tables (GFA/FASTA/PAF/GAF).
- **Output:** a new valid CFA (schema `1.0`) whose `metadata.json` records `contract: "augment_cfa"`, `contract_version: "1.0"`, `parent_graph_id` (pointing at the base CFA's `graph_id`), and `added_assemblies` (source name, assembler/aligner, version/parameters). Base nodes and edges keep stable ids; added nodes, bridging edges, and source colour layers use non-gold namespaces (such as `assembly_source` or `long_read_bridge`).
- **Non-leakage invariant:** `augment_cfa` never reads `ground_truth/` and never writes into `GOLD_NAMESPACES` (`taxon`, `genome`, `ground_truth`, `gold`). Every output CFA must pass both `validate_cfa` and `assert_no_target_leak`.
- **Breaking:** mutating the base CFA in place, dropping `parent_graph_id` or assembly provenance, or writing gold/target labels into the augmented CFA. Adding new alignment/bridging methods or non-gold colour namespaces is non-breaking.

## Contract 4 — colouring

Colouring is an operation on a CFA, not a new graph type. It does not change node ids, edge ids, sequences, or endpoints.

A colour is a set of integer ids. Nodes and edges are coloured separately. The call states the operation: `replace`, `merge`, `intersect`, or `subtract`. There is no implicit overwrite.

Minimal read-colouring rule used here:

- Vertex: sample `S` colours node `V` when the number of reads from `S` that cover `V` is at least `min_vertex_depth` (default 1). Covering means the node sequence occurs in the read, or, when the read is shorter than the node, the read occurs in the node. The reverse complement of the read counts as the same read, once.
- Edge: sample `S` colours edge `E` when the junction `(k+1)`-mer `source[-k:] + target[k-1]`, or that junction's reverse complement, occurs at least `min_edge_kmer_density` times in reads from `S` (default 2). Occurrences are counted with overlap. A palindromic junction is not counted twice. When the edge has an orientation, a `-` endpoint is reverse-complemented before that slice. A missing orientation is `++`. A sample with zero observations stays uncoloured; depth is not imputed.

The colour dictionary namespace for the read-depth rule is `sample`. Taxonomic labels stay in `labels.tsv` under namespace `genome` and are not stored as sample colours.

Other registered colourings write other namespaces and are not a breaking change:

| Colouring | Namespace | Rule |
| --- | --- | --- |
| `as_built` | none (keeps existing namespaces) | Keeps the colours already on the graph and paints nothing. |
| `composition_kmeans` | `composition` | k-means of the CGT node features of each unitig: canonical k-mer columns and `coverage` (default `composition_k=4`, `composition_n_clusters=8`, seed 0; configurable via `build()` and `--composition-k` / `--composition-n-clusters`; a unitig shorter than `k` gets a zero k-mer vector). The `composition` columns of `node_colors` equal `kmeans_onehot(node_features, 8, 0)`. `colour_by_composition` is still public and clusters CFA node sequences. |
| `kraken2` | `kraken2` | Contig taxids from Kraken2. Classifier evidence, not simulation truth. |
| `kaiju` | `kaiju` | Contig taxids from Kaiju. |
| `metax` | `metax` | Contig taxids from Metax (`classify.txt.gz`, `classify.txt`, or 2-column `seq_id\ttaxid` TSV). |
| `decaying` | `decaying` | Neighbour leakage of one allowed source layer (decay 0.5, 4 iterations): the first of `sample`, `kraken2`, `kaiju`, `metax`, `composition` on the graph, or every non-gold namespace when none of those is there (`decay_sources`). `taxon`, `decaying`, and `accession` are never read; `colour_decaying(source="taxon")` raises `ContractError`. A colour is kept when its mass is at least the threshold 0.5 (`decay_threshold` in `BuildContext`); otherwise the largest mass is kept when it is positive. |
| `read_accession` | `accession` | Read-id accession prefix. Explicit only. |
| `coverage` | `coverage` | Contiguous quantile bins (`bin_0 .. bin_{m-1}`, default `n_bins=4`) of numeric node `coverage` (from FASTG or GFA `dp`/`KC` tags; `colour_by_coverage`). Explicit only (`--colouring coverage`). |
| `entropy` | `entropy` | Contiguous quantile bins (`bin_0 .. bin_{m-1}`, default `k=1`, `n_bins=4`) of node sequence Shannon entropy in bits over `A,C,G,T,N` (`colour_by_entropy`). Registered and run before `decaying`; explicit only (`--colouring entropy`). |
| `edge_average` | `edge_average` | Edge colouring from incident vertex distributions (`colour_edges_by_averaging`, values formatted `<namespace>:<value>`): `mode="average"` (`>= threshold`, default `0.5`, no argmax; two distinct single-label endpoints each have mass `0.5` and both are kept at `0.5`) or `mode="intersection"` (via `--edge-colouring-mode` / `--edge-colouring-threshold`), reading non-gold layers only and writing `target=("edge",)`. Registered and run after all vertex colourings; explicit only (`--colouring edge_average`). |
| `edge_decaying` | `edge_decaying` | Edge colouring by averaging vertex distributions leaked through `decaying_distributions` (`colour_edges_by_decaying_averaging`, values formatted `<namespace>:<value>`): directed `source -> target` neighbours with `weight=1.0`, `mode="average"` or `mode="intersection"` with `threshold` (`>= threshold`, default `0.5`), reading non-gold layers only and writing `target=("edge",)`. Explicit only (`--colouring edge_decaying`). |

Gold labels are not training colours. Each bench declares its gold namespaces in `BenchSpec.gold_namespaces`: `taxon` by default (`GOLD_NAMESPACES` in `metametro.contracts.colouring`, used for a graph of no known bench), `transport_type` and `route` on `spb_ground_transit`, `type` and `name` on `roxel`, `genome` as well on the mock benches, and `genome` and `accession` as well on the read benches. A bench build moves colours, columns, and `label` cells in those namespaces to `ground_truth/<namespace>_nodes.tsv`, `_edges.tsv`, and `_values.tsv` before any colouring runs and records the set as `gold_namespaces` in `manifest.yaml`. The leakage guard (`assert_no_target_leak(graph, gold_namespaces=...)`) rejects a built CFA that still has such a colour namespace, column, or label namespace. Asking `load_bench_cfa`, `load_bench_cdbg` or `load_bench_cgt` for a gold namespace raises `ContractError` instead of returning an uncoloured graph; so does `filter_colours` when that namespace has no rows in the colour dictionary. Evaluation reads gold with `metametro.bench.load_bench_gold(bench_dir, namespace)`, `load_bench_gold_all`, or `load_bench_gold_cgt`, and geometric targets with `load_bench_states` ([benchmarks](benchmarks.md#gold-namespaces)). Every build also writes `gold.sha256` (a `sha256sum` line per file under `ground_truth/`) and `gold_sha256` in `manifest.yaml`, before `identity.sha256`; files under `ground_truth/` other than the gold labels in `<namespace>_nodes.tsv` and `_edges.tsv` (such as `taxon_membership.tsv`, `taxon_values.tsv`, `bubbles.tsv`) are covered by `gold.sha256` only, not by `identity.sha256` ([gold digest](benchmarks.md#gold-digest)). On the phage benches `ground_truth/taxon_membership.tsv` is the node × genome origin matrix (0/1 and k-mer fraction per genome, over the k-mers outside the node's overlaps with its neighbours).

Gold bubbles are in `ground_truth/bubbles.tsv`: one row per bubble with `bubble_id`, `type`, `strain_ids`, `source_id`, `sink_id`, `branch_ids` (CFA node ids, one comma-separated token per branch, `;` between the nodes of one branch), and `expected_action`. An assembled bench (the phage benches) adds `class` (`inter_species`, `intra_species`, `error`, or `unresolved`; in an `error` row, as in the hand-built `error` rows, the error branch is the last one), `branch_genomes`, and `branch_species`, in branch order. `metametro.bench.load_bench_gold_bubbles(bench_dir)` returns `GoldBubble` rows for both layouts and raises `ContractError` when the file is missing. Like the taxon labels, the file is for scoring only and is never a colour ([benchmarks](benchmarks.md#phage-gold-labels)).

`paint_namespace` allocates fresh colour ids so stacked namespaces do not collide. `filter_colours` keeps a subset of ids or namespaces.

The bubble mock has two nodes coloured `{0}`, a node coloured `{0,1}`, and a node coloured `{1}`, plus two edges coloured `{0,1}`.

Breaking: changing colour-set semantics, or a colouring pass that edits topology. New namespaces are non-breaking.

### Colouring policies (split and merge)

Every colouring namespace declares a `ColouringPolicy(value_kind, split, merge_parallel, merge_adjacent)` in `metametro.contracts.colouring` (attached to each `Colouring` entry in `metametro.bench.colourings` and looked up via `namespace_policy(namespace)`):

- `value_kind`: `categorical` (`taxon`, `sample`, `kraken2`, `kaiju`, `metax`, `decaying`, `accession`, `edge_average`, `edge_decaying`), `discrete` (`composition`, `coverage`, `entropy`), or `weighted` (`WEIGHTED_POLICY`, for continuous numeric layers).
- `split`: `copy` (categorical/discrete) or `proportional` (weighted only, via `apply_split`).
- `merge_parallel` / `merge_adjacent`: pluggable merge strategy names resolved through `register_merge_strategy` / `get_merge_strategy` / `apply_merge` (built-in strategies cannot be overwritten or removed). Built-in defaults are `union` for categorical and discrete namespaces, and `sum` (parallel repeat instances) / `length_weighted_mean` (adjacent unitigs) for weighted namespaces; callers can register and pass custom strategies (for example Bayesian combiners).

### Sub-contract 4b — colouring by another assembly (assembly-on-assembly evidence, #304)

Colouring a base CFA by alignments from a second assembly (for example, mapping long-read metaFlye/metaMDBG contigs onto a short-read MEGAHIT CFA) is a sub-kind of Contract 4: **topology, node ids, edge ids, and sequences do not change** (contrast with Contract 3a `augment_cfa`, which may add bridging edges/nodes and emit a new CFA graph).

- **Evidence namespaces & defaults:**
  - Default continuous gradient: `evidence_cov_frac` (fraction of the base node covered by evidence alignments, in `[0, 1]`).
  - Default discretization into `evidence_support`: `0.0` → `none`, `(0.0, 0.25)` → `low`, `[0.25, 0.75)` → `mid`, `[0.75, 1.0]` → `high`.
  - `assembly_source` labels each base node/edge with the base label, evidence label, or `both`; `both` is assigned whenever a base element has non-zero evidence support (`evidence_cov_frac > 0` or confirmed edge alignment).
  - `evidence_group` records the evidence contig/component group id; `evidence_edge` records direct edge alignment status (`confirmed` or `bridged`).
- **Alignment with `#253` (`edge_colouring`, sub-contract 4a):** `evidence_edge` records direct alignment evidence on edges in its own namespace and is never overwritten by `edge_colouring` (`edge_average` / `edge_decaying`), which runs last in the colouring registry and derives `<source_namespace>:<value>` edge colours from non-gold vertex colour layers (including `evidence_support` / `assembly_source`).
- **Transfer to CDBG and CGT:** continuous CFA node columns (`evidence_cov_frac`, `evidence_identity`, `evidence_depth`) transfer into the CDBG columnar annotation sidecar via `transfer_annotations` and `aggregate_annotations` using length-weighted `weighted_mean`. Into CGT, continuous gradients travel as `node_annotation` sidecar channels (preserving float32 precision), while discretized `evidence_support` / `evidence_edge` / `assembly_source` travel in `node_colors` / `edge_colors` (and optional `node_color_weights` / `edge_color_weights` in `[0, 1]` when a downstream model explicitly requests weighted colour channels).
- **Non-leakage:** never reads `ground_truth/` or writes `GOLD_NAMESPACES`; passes `validate_cfa` and `assert_no_target_leak`.

### Sub-contract 4a — edge colouring from vertex colours (`edge_colouring` 1.0)

`edge_colouring` is a sub-contract of Contract 4 (`metametro.contracts.edge_colouring`, #253): it derives CFA edge colour sets from incident non-gold vertex colour layers without changing node ids, edge ids, sequences, or topology.

- **Input:** a valid CFA whose vertices carry one or more non-gold colour namespaces (gold namespaces declared in `GOLD_NAMESPACES` / `BenchSpec.gold_namespaces` are never read).
- **Output:** a CFA with edge `color_set` written via `colour_cfa(..., target=("edge",))` / `paint_namespace` under the method's own namespace (`edge_average` or `edge_decaying`); vertex colour sets are untouched. Values are formatted `<source_namespace>:<value>` so colours from different vertex namespaces never collide.
- **Binarization rule:** each endpoint contributes a normalized per-namespace probability distribution over its vertex colours (uniform across the endpoint's colours, or weighted when `color_weights` are present). `mode="average"` averages the `source` and `target` distributions and keeps every colour with mass `>= threshold` (default `0.5`, no argmax fallback — two distinct single-label endpoints each have mass `0.5` and both are kept at `0.5`). `mode="intersection"` keeps colours present on both endpoints.
- **Registry order:** edge colouring methods (`edge_average`, then `edge_decaying`) are registered and executed **last** in `metametro.bench.colourings`, after all vertex colourings and `decaying`, so they see the final non-gold vertex colour layers.
- **Breaking:** mutating vertex colours or graph topology, reading gold namespaces, or writing into an existing vertex namespace. Adding new edge-derivation methods under fresh namespaces is non-breaking.

## Contract 5 — CFA → CDBG

Input: CFA sequences, topology, and colours when they exist. An uncoloured CFA may produce an uncoloured CDBG. `graph_type` may be `de_bruijn` or any other declared type (`repeat`, `lca`, and so on).

Output: a ToCUMG (totally coloured universal metagenomic graph), stored as CDBG: unitigs, links, colours, and `cfa_node_id → unitig_id` with path order. Compaction does not change `graph_type` and does not add `k` unless the CFA already had it. The compaction rule and the chain mock (6 nodes, 7 edges, 3 unitigs, 4 links) are specified in [formats.md](formats.md).

Preserved: nucleotide content (under the overlap rule), connectivity (internal edge or link), colours (per node on the mapping; union on the unitig), provenance through CFA ids. Changed: number of nodes, unitig ids, and the topology encoding.

Since #1359, `cfa_to_cdbg` carries declared numeric CFA columns into the sidecar under namespace `cfa`, without aggregation, and `cdbg_to_cfa` writes them back. After compaction, `transfer_annotations` may store selected columns on the optional sidecar: a CFA node value stays an `internal_node` row keyed by that CFA id, and a CFA edge value stays an `internal_edge` row or an `edge` row (a CDBG link). `aggregate_annotations` writes a unitig-level row only for an explicit policy (`mean`, `sum`, `min`, `max`, `median`, `weighted_mean`, `union`, `majority`, `keep_per_member`). `weighted_mean` uses member sequence lengths unless the caller passes weights. A missing value raises `ContractError` and is not imputed. Every layer records source, method, version, parameters, parent graph id, and parent schema and contract versions. The sidecar is optional files, so schema 1.0 and this contract stay 1.0.

Breaking: dropping the mapping, sequences, or colours, or changing the compaction rule without a schema bump. Another backend is non-breaking. Optional annotation files are non-breaking.

### Repeat unrolling and parallel collapse (`duplicate_unitig`, `merge_parallel`, #1108)

CDBG edit proposals (`metametro.edits`) support reversible repeat unrolling and parallel collapse without altering CFA schema invariants:

- `duplicate_unitig(target, parameters={copies, shares?, new_unitig_ids?, policies?})`: replaces `target` with `copies >= 2` parallel unitig instances with fresh CFA member ids, internal edge ids, and duplicated incident links, recording `unitig_parents` and `link_parents` in `edit_provenance`. Colour sets and `color_weights` follow each namespace's `ColouringPolicy.split` (`copy` for categorical/discrete, `proportional` for weighted).
- `merge_parallel(target, secondary_target, parameters={extra_targets?, merged_id?, policies?})`: collapses 2+ parallel unitigs with identical sequences, CFA member lengths, and internal overlaps back into one unitig, taking the union of `color_ids`, merging `color_weights` via `ColouringPolicy.merge_parallel` (`sum` for weighted, `union` for categorical/discrete), and deduplicating **only** links incident to the merged unitigs (unrelated parallel links elsewhere in the graph remain untouched).

## Contract 6 — CDBG → CGT

Input: a CDBG plus optional feature and label arrays. Arrays follow unitig-id order for nodes and `cdbg.links` order for edges; conversion then permutes edges into CSR order. A dict keyed by unitig id or link id is also accepted. `F_v = 0` and `F_e = 0` are valid. `node_annotation` and `edge_annotation` are optional `(namespace, feature)` pairs. Node pairs must already be unitig-level sidecar rows. Edge pairs must already be link-level sidecar rows. Those columns are appended after the explicit feature columns, in dense-id order and in CSR order. An internal-edge layer is not written into `X_edge`. A per-CFA-node layer is not silently aggregated into `X_node`; join it with `node_lineage`. A missing selected target raises `ContractError`.

Output: the CGT in [formats.md](formats.md). Construction is one pass over unitigs, links, and feature rows. It does not look up a graph object per feature assignment. The CGT is still not a semantic graph format.

Labels are a separate integer layer. They are not concatenated into `X_node` or `X_edge`. Colours stay on `C_node` / `C_edge`. The feature registry records each `X` column's name, type `feature`, namespace, source annotation, normalization, and dtype. `node_feature_names` and `edge_feature_names` remain. A missing registry on an older directory is valid and does not change the arrays. Normalization is stored as `none` unless a caller recorded another string; the converter does not rescale values. An unnamed ndarray is marked positional with an empty namespace. A sidecar column keeps its `namespace:feature` name and records that layer as the source annotation.

CSR remains the canonical topology. `csc_from_cgt` may derive incoming adjacency for predecessor walks. That index is not stored, is not required on load, and does not reorder `edge_features`. `resolve_sequence` reads a unitig sequence from the source CDBG. The CGT row does not gain a DNA column. `cgt_from_csr` is a separate entry for an external CSR graph. It is not Contract 6: it does not read a CDBG, and it does not place colours in `X`. Optional colour weights are float32 scores on the existing colour columns. Schema 1.0 directories without those files still load.

Breaking: changing dense-id order, CSR meaning, feature order, or dtypes. A different physical container (Arrow, memmap, torch) is non-breaking if the logical arrays match. Optional registry metadata and a derived CSC index are non-breaking.

## Contract 7 — analysis on CGT

Input: a CGT, plus training settings. This implementation trains a minimal graph convolution whose target is the integer genome label on each node (`0` = unclassified or shared).

The NumPy model aggregates each node with itself and its outgoing neighbors, then applies a linear classifier with softmax cross-entropy. The seed fixes the initial weights. `backend="pyg"` trains a two-layer `GCNConv` network when PyTorch Geometric is installed. The PyG object is an adapter; training still reads and returns CGT ids.

Output:

```text
result[]: dense_id, source_id, cfa_node_ids, predicted_label, probability,
          predicted_class, confidence, model_id, model_version
mapping
metadata: contract, contract_version, backend, model_id, model_version,
          confidence, seed, epochs, num_predictions, graph_id
```

`run_ds` writes `contract: ds_on_cgt` and `contract_version: "1.0"`. `num_predictions` is the number of result rows, which equals the node count. `graph_id` is copied from the CGT `source.graph_id` metadata and is `None` when the CGT has none.

`predicted_label` and `probability` stay. `predicted_class` is the same integer as `predicted_label`. `confidence` is that class probability. The current models return only a softmax distribution, so confidence is not a separate uncertainty estimate and not an accuracy. `predictions_from_ds` builds one node `GraphPrediction` per result row. Those objects are joinable by `dense_id`, `source_id`, and CFA node ids. They are not written into the CGT. `run_ds` does not emit edge predictions. `edge_prediction` can represent one edge when the caller supplies the class, the probability, the confidence, and a CDBG. It stores the CSR slot and the CFA edge id and does not modify the CGT.

The function copies arrays before training and raises if the input CGT changed. A model that appends embeddings must return a new CGT or a result table. It must not write into the caller's arrays.

The mock check is: prediction count equals node count, and each prediction still carries the original CFA ids. Accuracy on the four-node bubble is not a performance claim.

Breaking: results that cannot be joined back to `dense_id` or CFA id, or removing `predicted_label` or `probability`. Adding prediction fields is non-breaking. A different model is non-breaking.

## Colour filter

`filter_colours` is not a stage between formats. It applies to a CFA, a CDBG (ToCUMG), or a CGT and returns a new graph of that same kind. Sequences, topology, features, and labels stay. Colour ids that are not selected are removed. On a CDBG the unitig colour is rebuilt as the union of the remaining member colours, including internal-edge colours. On a CGT the `uint8` mask columns and the optional float32 colour weights for the dropped ids are removed together. Surviving columns follow increasing `color_id`. A requested `namespace` or name in `namespaces` that has no rows in the graph's colour dictionary raises `ContractError`. If that name is in `GOLD_NAMESPACES` (`taxon`), the message points to `load_bench_gold`. A raw CFA or CDBG that does carry `taxon` is filtered as usual. A CGT has no colour namespace, so it is filtered by `color_ids` only. The input object is not modified.

Breaking: a filter that changes topology, feature columns, or which CSR slot a colour column belongs to. Selecting fewer colour ids is the operation itself, not a schema change. Schema versions stay 1.0.

## Edit proposals

An edit proposal is not one of the seven contracts and not a graph format. `validate_edit_proposal` checks a proposal and returns nothing. `apply_edit_proposal` returns a new CDBG when the proposal is valid. The input is not modified. A check that would make apply fail is also a validation error. New unitig ids record their parent unitig ids and are not biological names. CFA node ids on the surviving members stay the original ids. Schema 1.0 and the contract versions stay 1.0 because `edit_provenance` is optional metadata. A directory that lacks it still loads.

## End-to-end CLI (`metametro` / `run_pipeline`)

Running `metametro` without a subcommand (or calling `metametro.baseline.run_pipeline(input_path=None, k=8, read_length=16, epochs=5, seed=1)`) executes Contracts 1–7 in order — simulating or reading metagenome reads, building and colouring the CFA, compacting to CDBG, tensorizing to CGT with identity verification, and running Contract 7 NumPy DS — and writes a JSON summary with the following top-level keys:

```text
status:      "ok"
ok:          true
input_path:  null or the supplied path string
contracts:   copy of metametro.contracts.CONTRACTS
stages:      reads, cfa_nodes, cfa_edges, cfa_colors, cdbg_unitigs,
             cdbg_links, cgt_nodes, cgt_edges, ds_predictions
ds_backend:  "numpy"
```

Pass `--input <path>` (a FASTA genome directory, a reads directory, or a FASTQ file) to run on custom input, or omit it to run the canonical two-genome in-process mock.

## Breaking-change rule

Non-breaking additions: optional metadata, optional features, annotation namespaces, and new backends that honour the same contract version.

Breaking changes bump that contract's schema to `2.0` and ship a conversion. Package `VERSION` still moves on its own (feature → minor, fix → patch, release → major) and is not a substitute for `schema_version`.

### Functional annotation colouring (`functional`, #303)

`metametro.contracts.functional.colour_by_functional_annotation` compacts a CFA graph to CDBG unitigs, runs DIAMOND `blastx` (`--outfmt 6`) against a user-supplied protein database (e.g. UniRef90/Swiss-Prot) or reads a precomputed 12-column TSV (`BuildContext.functional_hits_tsv`), projects categorical hit labels back to CFA nodes via `cdbg.mapping` in the non-gold `functional` namespace, and stores numeric `functional_bitscore` and `functional_pident` in `nodes.tsv` (declared in `metadata.features`). Registered in `metametro.bench.colourings` strictly before `decaying`; `diamond` is discovered on `PATH` (not bundled in `environment.yml`) and marks the colouring unavailable when absent.
