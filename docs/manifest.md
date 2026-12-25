# MetaMetro manifest (draft)

> **Draft, not approved.** This draft was prepared for tracker task #1353 from the requirements of #1278 and the call of 14 December 2026 between Artem Shilkin and Daniil Smutin. It does not replace the constitution document that Artem (ashilkin) was asked to write for #1278. It becomes binding only after the review in #1279 and a decision by dsmutin. Items marked **open** wait for a decision and are not settled here.

It describes the architecture and the expected behaviour of MetaMetro as of `main` 0.32.0, and states where the current code differs from #1278. File layouts are in [formats.md](formats.md), the seven contracts in [contracts.md](contracts.md), and implementation notes in [implementation.md](implementation.md).

## 1. Purpose

MetaMetro keeps one identity from genome and read, through an assembly graph, to a tensor a graph model can train on. Downstream tools (BubbleBlower, metaMalevich, ParaGVAE) read MetaMetro graphs and colourings. They do not implement their own colourings or keep a second benchmark tree ([CONTRIBUTING.md](../CONTRIBUTING.md)).

## 2. Architecture

One assembly graph is stored in three representations:

| Format | Role |
| --- | --- |
| CFA | Canonical exchange format and semantic source of truth: nodes, sequences, edges, colours, labels. |
| CDBG | ToCUMG, a totally coloured universal metagenomic graph. Non-branching paths are compacted into unitigs; every CFA node and edge stays recoverable through `mapping.tsv`. An optional annotation sidecar holds measurements that are not topology. |
| CGT | Coloured graph tensor: CSR adjacency and aligned numeric arrays. DNA stays on the CDBG. Features, labels, and colours are separate arrays. |

The identity chain every stage must preserve:

```text
genome → read → CFA node → CDBG unitig → CGT dense id → analysis result
CFA edge → CDBG link or internal edge → CGT CSR slot (links only)
```

The seven contracts are: genome → metagenome; metagenome → graph; graph → CFA; colouring; CFA → CDBG; CDBG → CGT; analysis on CGT.

Ground truth is stored in `ground_truth/` and checked by `gold.sha256`. Gold labels moved off the graph are also part of `identity.sha256`, so two builds with different gold labels differ in identity. `taxon_membership.tsv`, `taxon_values.tsv`, and `bubbles.tsv` change only `gold.sha256` and leave the identity as it is. A bench target (taxon; `transport_type`/`route` on transit benches) never becomes a colour.

## 3. Colourings today

A colour is a set of integer ids defined in `colors.tsv` (`color_id`, `namespace`, `value`). Nodes and edges are coloured separately, and each colouring writes one namespace. Combination is always named: `replace`, `merge`, `intersect`, `subtract`.

`ColouringPolicy` declares the value kind of a namespace (`categorical`, `discrete`, `weighted`) and its split and merge rules. It does not describe the adapter classes in section 4.

Registered colourings: `as_built`, `read_depth`, `composition_kmeans`, `kraken2`, `kaiju`, `metax`, `decaying`, `read_accession`, `coverage`, `entropy`, `edge_average`, `edge_decaying`.

## 4. Adapter and colouring classes (#1278)

#1278 asks for universal classes of adapters and node colourings. They are declared in the optional file `colouring_classes.tsv` (#1354, see `docs/formats.md`, "Colouring classes"). The mapping below records how current namespaces relate to the classes. It is a proposal for review, not a decision.

| Class | Meaning | Current namespaces (proposed mapping) | State |
| --- | --- | --- | --- |
| One colouring per node | Each node gets at most one colour in the namespace | `composition_kmeans`, `coverage`, `entropy` give one bin or cluster per node; `single` enforces "at most one" once declared | declared as `single` when the file says so |
| Set of unrelated categorical colourings | A node gets any number of categories with no relation between them | `sample`, `accession`, and the set model used by every namespace today | declared as `unrelated_set` when the file says so |
| Set of categorical colourings linked as a graph | Categories are related, for example a taxonomy | `kraken2`, `kaiju`, `metax`, `taxon` values are taxids; parent/child links go in `color_relations.tsv` | relations stored when the file is written |
| Dictionary | A node carries key → value entries | namespaces whose colour values are `key=value` | declared as `dictionary` when the file says so |
| Other classes | Only if the biology needs them | — | **open** |

For the graph-linked class, #1354 adds a representation of relations between colours (parent/child).

## 5. Persistent data structure for colourings

#1278 asks for one persistent structure that can hold any colouring variant.

- Colour sets exist in all three formats: `color_set` cells in CFA and CDBG, and membership masks `node_colors.npy` / `edge_colors.npy` in CGT.
- A weight channel exists in CGT: optional `node_color_weights.npy` and `edge_color_weights.npy`, float32 scores on the same colour columns. CFA and CDBG store weights in the optional file `color_weights.tsv` (#1355), and `cdbg_to_cgt` copies them into the CGT channel.
- `parse_kraken2_hits` keeps the hitlist k-mer counts, and `colour_from_kraken2_file_weighted` stores each taxid's share of the hitlist as its weight (#1355). The plain `colour_from_kraken2_file` still stores colours only. `parse_metax_hits` and `colour_from_metax_file_weighted` do the same for Metax per-read `shares` (#1380), while plain `colour_from_metax_file` stores colours only. Kaiju stores no weight.

Where weights live in CFA and CDBG so they reach CGT and downstream tools is #1355. #1355 stores them in the optional file `color_weights.tsv` (see `docs/formats.md`, "Colour weights") and carries them into the CGT weight arrays.

## 6. Output format for downstream tools

The exchange unit produced by MetaMetro is a **bench directory** (`manifest.yaml`, `cfa/`, `cdbg/`, `cgt/`, `ground_truth/`). Within it, each format has a fixed downstream role (#1360):

- **CDBG (ToCUMG)** is the primary graph output for downstream tools that inspect or edit topology, unitig sequences, and colour layers.
- **CGT** is the primary numeric output for ML and GNN models (Contracts 6–7).
- **CFA** stays alongside them in the bench directory as the semantic source of truth (for example when an adapter needs original CFA columns or ids).

**Colour layers and leakage boundary:**

- Downstream solvers read only **non-gold** colour namespaces (`sample`, `composition`, `kraken2`, `kaiju`, `metax`, `coverage`, `entropy`, `decaying`, `edge_average`, `edge_decaying`, and any other non-gold layer present in `colors.tsv`), together with optional colour weights (`color_weights.tsv` → `node_color_weights.npy` / `edge_color_weights.npy`), colouring classes (`colouring_classes.tsv`), and colour relations (`color_relations.tsv`).
- Select layers through `load_bench_cdbg(bench_dir, namespaces=...)` or `load_bench_cgt(bench_dir, ...)`, or filter `load_cdbg` / `load_cgt` against `manifest.yaml` → `gold_namespaces` (`bench_gold_namespaces`).
- **Gold namespaces** listed in `manifest.yaml` (`gold_namespaces`, such as `taxon`, `genome`, `accession`) are stripped from the graph into `ground_truth/` and are reserved for scoring (`benchscore` / evaluation), never solver input.

| Downstream tool | Formats read | Colour layers | Notes |
| --- | --- | --- | --- |
| BubbleBlower | CDBG (ToCUMG) + CFA; CGT via `cdbg_to_cgt` for ML criteria | Non-gold namespaces on CDBG; no gold or target columns in CGT (`assert_cgt_no_target_leak`) | Topological edits operate on CDBG/CFA; ML launch criteria run on CGT. |
| metaMalevich | CDBG (ToCUMG) via `load_bench_cdbg(bench_dir, namespaces=...)` | Selected non-gold namespaces (with weights when present) | `solve` and `--metametro-bench` follow this contract; `bench`/`pipeline` on `samovar10` still uses its own Kraken palette until metaMalevich #325 is resolved. |
| ParaGVAE | CDBG and CGT (`load_cdbg`, `load_cgt`, `cdbg_to_cgt`) | Non-gold namespaces and their weights (`color_weights.tsv` / `node_color_weights.npy`) | Must not read `ground_truth/`. |

Verification that every downstream tool conforms to this contract runs after the manifest is approved (#1279).

## 7. Decisions of the 14 December 2026 call

### 7.1 Kraken colouring

The call agreed that Kraken colouring takes every taxon from the hitlist, that an empty hitlist gives 0, and that a weight for each colour can be added. Other schemes are allowed; which scheme a downstream tool uses is its choice.

Current behaviour:

- All hitlist taxa are taken. Done.
- An empty hitlist leaves the node without a colour; taxid 0 is dropped. On `phage_species_5_x10` this affects 89 of 983 sequences. `tests/test_colour_methods.py` pins the empty list. **Open:** colour 0 or no colour is decision #1356, implemented afterwards in #1357.
- Weights are stored in `color_weights.tsv` by the weighted Kraken2 colouring (#1355).

### 7.2 Edge orientation

On the call, edge orientation was judged biologically meaningless for a DNA metagenome graph, because the complementary strand runs the other way; it would matter for a metatranscriptome graph.

Current behaviour: CFA `edges.tsv` and CDBG links store `orientation` (`++`, `+-`, `-+`, `--`), compaction uses it, and CDBG → CGT drops it. BubbleBlower reads link orientation, so removing it is a breaking change for a downstream tool. **Open:** remove it, with a migration plan for BubbleBlower, or keep it as metadata. Decision #1358.

### 7.3 Transformation discrepancies

The call asked to bring transformation discrepancies to one consistent form.

Current behaviour: `CFA → CDBG → CFA` restores sequences, endpoints, edge ids, colours, and — since #1359 — declared numeric CFA columns (`coverage`, `gc`, `entropy`, etc.), which `cfa_to_cdbg` carries in the `cfa` sidecar namespace and `cdbg_to_cfa` writes back (see [formats.md](formats.md)). The full list of discrepancies found by Artem is unknown until his #1278 document is available.

## 8. Open decisions

| Item | Task | Owner |
| --- | --- | --- |
| Empty Kraken hitlist: colour 0 or no colour | #1356, then #1357 | dsmutin |
| Edge orientation: remove or keep as metadata | #1358 | dsmutin |
| Numeric CFA columns across compaction | #1359 | done in 0.35.0 |
| Output format for downstream tools | #1360 | documented in 0.35.1; downstream check in #1279 |
| `library_id` and library technology metadata | #1361 | done in 0.36.0 |
| Taxonomic read-binning scoring (Kraken 2 contract) | #1362 | done in 0.37.0 |
| Profiling Jaccard and unified profiling metrics | #1363 | done in 0.38.0 |
| Profiling truth source (`requested` vs `realized`) | #1364 | done in 0.39.0 |
| Degenerate profiling metrics (`None` + `unavailable_reasons`, S5.8) | #1365 | done in 0.40.0 |
| Adapter and colouring classes, including any further class | #1354 | — |
| Approval of this manifest | #1279 | dsmutin |
