# Augmented graph: separate output or replacement (#331)

Research note. `benchbuild phage_species_5_hybrid` writes the coloured base ONT
graph in `cfa/`, `cdbg/`, `cgt/` and the augmented graph under `augmented/`
(`augmented/cfa`, `augmented/cdbg`, `augmented/cgt`, with its own
`identity.sha256` and `manifest.yaml`). This note compares that layout with
replacing the ONT graph and with a separate BenchSpec that has a `parent`.

## Options

| Point | Separate output `augmented/` (current default) | Replacement of `cfa/`, `cdbg/`, `cgt/` | Separate BenchSpec with `parent` |
| --- | --- | --- | --- |
| Directory layout | Top level keeps the base graph; `augmented/` holds a second set of the three graphs. | Same paths as every other bench; the clean ONT graph is not written. | `data/bench/<name>_augmented/<assembler>/<properties>/` with the usual layout; `BenchSpec.parent` already exists. |
| `check_bench_directory` | Checks the top level only; `augmented/` is not checked unless it is passed explicitly. | Checks the augmented graph as the bench. | Checks the child directory like any bench. |
| `load_bench_cfa` / `load_bench_cdbg` / `load_bench_cgt` | Read the base graph unchanged; the augmented graph needs `<bench>/augmented`. | Return the augmented graph, so every consumer silently gets Illumina nodes. | Read the child through its own path. |
| Identity | Base `identity.sha256` unchanged; `augmented/identity.sha256` is the augmented graph's own identity. | The bench identity becomes the augmented identity, so existing pins change. | Two identities, one per bench. |
| `manifest.yaml` | Two manifests; the top-level one does not list `augmented/`. | One manifest, no record that the graph was augmented except node columns. | Child manifest can name the parent. |
| Recovering the ONT graph | Not needed: it is still there. | Only by filtering (below). | Not needed. |
| Disk and build time | About twice the graph files (see numbers). | One set. | Two builds. |
| Consumers | Unchanged. | Breaks consumers that expect the ONT graph. | Consumers must learn a new bench name. |

Consumers were read from their repositories, not asked: BubbleBlower
`daadc9b` (`src/bubbleblower/bench_input.py` loads `root / "cfa"` and
`root / "cdbg"`) and metaMalevich `2f79bfc` (`solve.py`, `community_solve.py`,
`cli.py` call `load_bench_cdbg(bench_dir)` on the bench directory). Both read the
top-level graphs, and neither reads `augmented/`. ParaGVAE is not checked out on
this box, so it was not inspected.

## Can the ONT graph be recovered from the augmented graph?

Reproduce with minimap2 on `PATH`:

    python scripts/augmented_layout_check.py

Output: [benchmarks/augmented-layout-check.tsv](benchmarks/augmented-layout-check.tsv).
The committed `examples/cross_assembly/data` graphs and the 4000-read Flye graphs
with the 4000-read MEGAHIT contigs and FASTG evidence graph were checked.

| Case | Base nodes / edges | Augmented nodes / edges | Evidence nodes | Bridged edges | `origin` filter recovers base | `assembly_source != illumina` filter recovers base | Unitigs mixing ONT and Illumina |
| --- | --- | --- | ---: | ---: | --- | --- | ---: |
| `examples/cross_assembly` (committed) | 4 / 2 | 5 / 3 | 1 | 1 | yes (4 / 2) | **no** (4 nodes, 3 edges: the bridge `n2 → n3` stays) | 0 |
| ont4000 `graph_before_rr` | 11 / 14 | 27 / 14 | 16 | 0 | yes (11 / 14) | yes (11 / 14) | 0 |
| ont4000 `assembly_graph` | 5 / 8 | 14 / 8 | 9 | 0 | yes (5 / 8) | yes (5 / 8) | 0 |

* Filtering nodes by `assembly_source != illumina` (or `origin != evidence`) and
  keeping edges whose two ends survive recovers the node set, but keeps bridge
  edges added between two ONT nodes. Those edges carry `origin: bridged` and
  `assembly_source: illumina`.
* Filtering edges by `origin == base` recovers the base graph exactly in all
  three cases.
* `filter_colours` filters colour layers, not nodes or edges, so it cannot do
  this recovery.
* No unitig mixed ONT and Illumina nodes, because compaction did not merge any
  node on these graphs (Flye links have overlap `0M`, and evidence nodes were not
  linked to base nodes here). A mixed unitig would make recovery lose the ONT
  part of that unitig.
* On the Flye graphs, whose nodes carry `coverage` from the `dp` tag,
  `augment_cfa` leaves `coverage` empty on new evidence nodes, and CFA validation
  rejects the augmented graph (`wrong dtype at node ev_....coverage: expected
  float, found ''`). The script filled those values with `0` (16 and 9 nodes) to
  continue. This is a bug outside this research task and should be fixed
  separately.

Disk: the base build is 826,614 bytes and `augmented/` 849,481 bytes for
`graph_before_rr`; 849,036 and 862,072 bytes for `assembly_graph`.

## Recommendation

Keep the augmented graph as a separate output under `augmented/`, which is the
current default. It leaves the base graph, its identity, and every current
consumer unchanged, and it does not depend on recovery, which needs the `origin`
column and fails for a colour-only filter when bridges exist. Replacement would
change the bench identity and hand Illumina nodes to BubbleBlower and
metaMalevich without notice. A separate BenchSpec with `parent` adds a registry
entry and a new name for consumers without a benefit over `augmented/`.

The default does not change, so subtasks 5 and 6 need no change. Optional
follow-ups: make `check_bench_directory` also check `augmented/` when present,
and record `augmented/` in the top-level `manifest.yaml`.
