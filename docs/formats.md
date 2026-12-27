# Graph formats

Pinned schema for every format is **1.0**. Draft snippets that used `schema_version: "0.1"` are not accepted. A consumer must reject any other schema version.

Pipeline position:

```text
Initial data → CFA → CDBG → Coloured Graph Tensor → analysis
```

| Format | Role | Human-readable | ML-ready | Mutable |
| --- | --- | --- | --- | --- |
| CFA | Canonical exchange format | Yes | No | Yes |
| CDBG | ToCUMG: totally coloured universal metagenomic graph | Partially | Indirectly | Limited |
| CGT | Computation / ML representation | No | Yes | Yes |

**Downstream output format (#1360):** MetaMetro hands downstream tools a bench directory (`manifest.yaml`, `cfa/`, `cdbg/`, `cgt/`, `ground_truth/`). **CDBG (ToCUMG)** is the primary graph output for topology, sequences, and edits (BubbleBlower, metaMalevich, ParaGVAE); **CGT** is the primary numeric output for ML/GNN models (ParaGVAE, BubbleBlower ML criteria); **CFA** stays alongside them as the semantic source of truth. Solvers read only non-gold colour namespaces (via `load_bench_cdbg(..., namespaces=...)` or `load_bench_cgt(...)`, including optional `color_weights.tsv` / `colouring_classes.tsv` / `color_relations.tsv`); namespaces listed in `manifest.yaml` → `gold_namespaces` live in `ground_truth/` and are for scoring only. See [manifest.md](manifest.md) §6 for the per-tool table.

Physical files may gain optional columns and optional metadata. The changes in [contracts.md](contracts.md) that alter identifier, sequence, edge, colour, feature-order, dtype, topology, or mandatory-field semantics are breaking and require `schema_version: "2.0"` plus a migration.

## CFA

CFA is the semantic source of truth. It does not depend on Bifrost, PyTorch, or any graph engine, and it does not store an ML memory layout.

Directory:

```text
cfa/
├── metadata.yaml    # required
├── nodes.fna        # required
├── nodes.tsv        # required
├── edges.tsv        # required
├── colors.tsv       # optional
├── labels.tsv       # optional
├── colouring_classes.tsv  # optional
├── color_relations.tsv    # optional
└── color_weights.tsv      # optional
```

`metadata.yaml` requires `schema_version`, `graph_id`, and `graph_type`. A `de_bruijn` graph also requires integer `k > 0`.

```yaml
schema_version: "1.0"
graph_id: "mock_bubble"
graph_type: "de_bruijn"
k: 3
features:
  node:
    coverage: float
    gc: float
    color_set: color_set
    label: int
  edge:
    orientation: orientation
    coverage: float
    color_set: color_set
```

Declared feature types are `float`, `int`, `str`, `color_set`, and `orientation` (`++`, `+-`, `-+`, `--`). Extra columns without a declared type are invalid. `length` and `sequence_length` are rejected: the sequence length is `len(sequence)`.

`nodes.fna` holds one unique `node_id` per record. The alphabet is `ACGTN` after ASCII uppercasing. `nodes.tsv` starts with `node_id`. `edges.tsv` starts with `edge_id`, `source`, `target`. Sources and targets must name existing nodes.

`colors.tsv` uses integer `color_id` plus `namespace` and `value` (`name` is accepted as an alias of `value`). A `color_set` cell is a comma-separated list of those ids, for example `0,1`. `labels.tsv` is `label_id`, `namespace`, `value`. Taxonomy, functional annotation, and sample colour stay in different namespaces. Sample colour is not a taxonomic label. `filter_colours` keeps a namespace or an explicit list of colour ids on a CFA, a CDBG, or a CGT. It does not change topology or features.

### Colour weights

A CFA or CDBG directory may store colour weights in the optional file `color_weights.tsv` (`target_type`, `target_id`, `color_id`, `weight`). `target_type` is `node` or `edge`. In a CDBG, `node` targets are CFA node ids from `mapping.tsv`, and `edge` targets are CFA edge ids (internal edges and links), so the file is the same in both formats. A weight is a number in [0, 1]. The colour must be on that node or edge, and a target/colour pair may appear only once. A graph without the file loads unchanged.

`colour_from_kraken2_file_weighted` paints the same `kraken2` colours as `colour_from_kraken2_file` and writes each taxid's share of the sequence's hitlist k-mers, with unclassified k-mers (taxid 0) counted in the total. An edge gets the smaller of the two endpoint shares for each taxid both endpoints carry. Which colour an unclassified node gets is still open (#1356).

`cfa_to_cdbg`, `cdbg_to_cfa`, and `colour_cfa` keep the weights. `filter_colours` and gold stripping drop weights whose colour left the target. `cdbg_to_cgt` writes `node_color_weights.npy` and `edge_color_weights.npy` when the file is present: a unitig weight is the mean of the weights of its CFA members that carry that colour, and a link weight is the stored edge weight, or 0 when none is stored. Weights of internal unitig edges are kept in the file but have no row in CGT, because CGT edges are links.

### Colouring classes

A CFA or CDBG directory may declare the class of a colour namespace in the optional file `colouring_classes.tsv` (`namespace`, `colouring_class`). There are four classes:

| Class | Rule checked by the validator |
| --- | --- |
| `single` | A node or edge carries at most one colour of the namespace. |
| `unrelated_set` | Any number of colours; no relation between them. |
| `graph_linked` | Any number of colours whose parent/child relations are listed in the optional file `color_relations.tsv` (`namespace`, `child_color_id`, `parent_color_id`). |
| `dictionary` | Every colour value of the namespace is `key=value`, and a node or edge carries at most one value per key. |

A namespace without a declaration has no class and is not checked, so existing graphs load unchanged. `color_relations.tsv` is allowed only for namespaces declared `graph_linked`. Each relation must name two colours of that namespace, a colour cannot be its own parent, a child has at most one parent, and the relations must not form a cycle. An unknown class or a namespace declared twice is an error.

In a CDBG the node check uses the CFA node rows of `mapping.tsv`, because compaction joins the colour sets of the nodes in a unitig. Edges are checked on internal edges and links. `cfa_to_cdbg`, `cdbg_to_cfa`, and `colour_cfa` keep both files. `filter_colours` and gold stripping drop relations whose colours were removed. CGT has no place for these files, so `cdbg_to_cgt` does not carry them.

`DEFAULT_NAMESPACE_CLASSES` in `src/metametro/contracts/colouring_classes.py` records the proposed mapping from the draft manifest (`docs/manifest.md`): `composition`, `coverage`, `entropy` → `single`; `sample`, `accession`, `decaying`, `edge_average`, `edge_decaying` → `unrelated_set`; `kraken2`, `kaiju`, `taxon` → `graph_linked`. Nothing writes these declarations automatically.

Invariants checked by `validate_cfa`: unique node and edge ids, no dangling edges, every colour and label id defined, sequences in the alphabet, schema version `1.0`.

## CDBG

CDBG is the stored form of a ToCUMG (totally coloured universal metagenomic graph). It stores compacted topology, unitig sequences, sample colours, the CFA mapping, and an optional columnar annotation sidecar. The graph before and after compaction has the same `graph_type`. That type may be `de_bruijn`, `repeat`, `lca`, or any other declared type. A de Bruijn `k` is stored only when the source graph declared it. The sidecar is not a dense feature matrix and it is not the CGT. CFA remains the semantic source of truth. A unitig id is not a biological name.

```text
cdbg/
├── metadata.yaml
├── unitigs.fna
├── unitigs.tsv
├── links.tsv
├── mapping.tsv
├── colors.tsv       # optional, copied from CFA
├── labels.tsv       # optional dictionary only
├── colouring_classes.tsv  # optional, copied from CFA
├── color_relations.tsv    # optional, copied from CFA
├── color_weights.tsv      # optional, copied from CFA
└── annotations/     # optional; omitted when the graph has no layers
    ├── layers.yaml
    ├── <namespace>__<feature>__<target_type>.tsv       # categories
    ├── <namespace>__<feature>__<target_type>.ids.tsv   # numeric target ids
    └── <namespace>__<feature>__<target_type>.npy       # numeric values
```

Every unitig has `unitig_id`, `sequence`, and `color_set`. For `graph_type: de_bruijn` the sequence is at least `k`. `unitigs.tsv` may carry `internal_overlaps`, and `links.tsv` may carry `overlap`; both are the integer overlap used at that junction. `mapping.tsv` is mandatory:

```text
cfa_node_id    unitig_id    ordinal    length    color_set
```

`length` here is transfer metadata for splitting a unitig back into CFA nodes. It is not a CFA sequence column. Each CFA node belongs to exactly one unitig. `validate_cdbg` requires mapping ordinal `i` to be member `i` of that unitig, and exactly one internal CFA edge id per junction in that order. A unitig that drops those ids does not load.

A Bifrost `graph.gfa` / `graph.color.bfg` / `graph.bfi` bundle is an allowed backend for a later implementation. This repository's minimal backend is the pure-Python compactor in `converters/cfa_to_cdbg.py`. It does not call Bifrost.

### Compaction rule (schema 1.0)

Repeatedly merge the lexicographically first edge `u → v` such that `u` has out-degree 1, `v` has in-degree 1, `u` is not `v`, and the orientation is `++` or omitted. The surviving sequence is `seq(u) + seq(v)[overlap:]`. For `graph_type: de_bruijn` the overlap is `k - 1`. For any other type it is the edge `overlap` column when that column is set, otherwise metadata `overlap`. Every forward edge with a defined overlap must match; a mismatch raises and no CDBG is written. Non-forward orientations are not fused and their overlap is not checked. A graph with no overlap contract keeps identity unitigs (one CFA node each) and keeps its `graph_type`. `gfa_to_cfa` loads a Flye-style repeat graph (`S` segments and `L` links) with `graph_type: repeat` and the CIGAR overlap, and does not invent `k`.

Unitig colour is the union of member node colours. Per-node colours remain on the mapping, so annotation transfer does not depend on that union. Every original edge is either an internal edge of one unitig or a link. Nothing is dropped.

The chain fixture compacts as:

```text
u000001 → n000001, n000002
u000002 → n000003, n000004, n000005
u000003 → n000006
```

with 7 CFA edges and 4 links. The bubble fixture does not merge, because every junction has degree other than 1.

`CFA → CDBG → CFA` restores sequences, edge endpoints, edge ids, and colours. An omitted orientation is written back as `++`. If some restored edges have an overlap and others do not, conversion raises instead of dropping the column. Since #1359, `cfa_to_cdbg` carries every declared numeric CFA column (`float` and `int`, nodes and edges) into the sidecar under the namespace `cfa`, one row per CFA node or CFA edge and with no aggregation. `cdbg_to_cfa` writes those rows back into CFA columns, so `coverage`, `gc`, and `entropy` survive the round trip. A numeric column is carried only when every row has a finite value, its name matches `[A-Za-z_][A-Za-z0-9_]*`, and it is not `overlap`. Rows of carried layers whose CFA element was removed by a consumer are ignored by validation. Values are restored as numbers, so float text and column order may differ. Other sidecar layers are not written back into CFA columns. A CDBG without `cfa` layers restores as before.

### Annotation sidecar

The sidecar is optional. A schema-1.0 directory with no `annotations/` directory loads as a CDBG with an empty layer list. Adding the sidecar does not change schema 1.0: unitig ids, links, sequences, colours, and the mapping mean what they meant before.

Each layer is one table, not a Python object per graph node and not an `N × F` matrix on the core graph. A record has:

```text
target_type = node | edge | internal_node | internal_edge
target_id
namespace
feature
value
dtype
source
```

`node` annotates a whole unitig. `internal_node` annotates one CFA member of that unitig. `internal_edge` annotates one CFA edge absorbed into the unitig. `edge` annotates one external CDBG link. Those four are not interchangeable, and a unitig id is not a stand-in for the CFA node id.

`layers.yaml` records, for every layer, `source`, `method`, `version`, `parameters`, the parent CDBG `graph_id`, and the parent schema and contract versions. A missing field is an error. Numeric values live in a NumPy array aligned to an id table. Categories live in a TSV. Scalar and vector values share this layout; a vector is a 2-d array `(n, width)`, still one array for the layer.

Numeric sidecar values are `float64` or `int64`. Categories are strings. A category must not contain `|`, because `union` joins sorted unique tokens with that character. An integer that does not fit in int64 raises `ContractError`. Python integers may be stored as `float64`; that widening is intentional.

`transfer_annotations` copies selected CFA columns after compaction. Node columns stay keyed by the CFA node id (`internal_node`). An edge column is `internal_edge` when that edge was absorbed, and `edge` when it is still a link. The copy does not average, sum, or otherwise mix member values.

`aggregate_annotations` writes one unitig-level (`node`) value only when the caller names a policy: `mean`, `sum`, `min`, `max`, `median`, `weighted_mean`, `union`, `majority`, or `keep_per_member`. `weighted_mean` uses member sequence lengths from the mapping unless the caller passes weights. `median` of an even count is the mean of the two central values. `union` writes a category whose tokens are sorted and joined with `|`. `majority` raises `ContractError` on a tie. A missing member value raises `ContractError`. It is not filled in. `keep_per_member` records the policy and leaves one row per member. The source layer stays in place when a policy writes a new unitig layer.

The same feature may exist in more than one namespace. Writing the same namespace, feature, and target type twice raises `ContractError` unless the caller passes `replace=True`.

This sidecar is not a CGT feature matrix. A CGT matrix has one float32 row for every dense id and one float32 row for every CSR edge, with no gaps. The sidecar may omit targets, may keep one row per original CFA node, and may store categories. Internal unitig edges are sidecar rows and are not CSR edges, so they are not copied into `X_edge`. `cdbg_to_cgt(..., node_annotation=[(namespace, feature)], edge_annotation=[...])` appends only unitig-level and link-level numeric layers, in dense-id order and CSR order. Per-CFA-node rows stay on the CDBG and are joined through `node_lineage` after tensorization. The existing `node_features`, `edge_features`, and label arguments still build those arrays on their own.

## Coloured Graph Tensor

CGT is the runtime ML object. It has no DNA sequence requirement, no dense `N×N` adjacency, and no per-node Python objects. It is a computational representation, not the biological source of truth and not a fourth semantic graph format. Topology stored on disk is CSR (`indptr`, `indices`). `metadata.topology` stays `csr`.

Nodes are renumbered `0 .. N-1` in unitig-id order. `mapping.tsv` stores `dense_id`, `source_id` (CDBG unitig id), and `cfa_node_ids`. `metametro.identity` reads that row, and it reads each CSR edge slot back to the CDBG link id. The link id is the CFA edge id. Internal unitig edges are not CSR edges. A unitig id is not a biological name. DNA stays on the CDBG unitig. `resolve_sequence(cgt, source_cdbg, dense_id)` reads it through that mapping. A missing unitig, a dense id outside range, or a CGT/CDBG mismatch raises `ContractError`.

```text
X_node  float32  (N, F_v)     features. F_v = 0 is allowed
X_edge  float32  (E, F_e)     features. F_e = 0 is allowed
y_node  int64    (N,)         training labels, optional
y_edge  int64    (E,)         training labels, optional
C_node  uint8    (N, S)       colours
C_edge  uint8    (E, S)       colours
```

Features, training labels, colours, predictions, and confidence are different objects:

| Object | Role |
| --- | --- |
| `X_node` / `X_edge` | Numeric features used by a model. Described by the feature registry. |
| `y_node` / `y_edge` | Integer training labels. They are not columns of `X` and are not concatenated into `X`. |
| `C_node` / `C_edge` | Colours: one column per CFA `color_id`, from every colour namespace on the graph (`sample`, `composition`, `kraken2`, `kaiju`, `decaying`, and others), not only samples. A colour is not a feature and not a label. A bench CGT never has gold `taxon` columns; those live in `ground_truth/` (`load_bench_gold_cgt`). |
| prediction | A separate object joined by `dense_id`, `source_id`, and CFA ids. It is not written into the CGT arrays. |
| confidence | A field on that prediction. The NumPy and PyG softmax models set it equal to the predicted class probability. That is not a second uncertainty estimator and not an accuracy. |

`indices[j]`, `edge_features[j]`, `edge_labels[j]`, and `edge_colors[j]` are the same directed adjacency entry. Node row `i` matches dense id `i`. Feature names and dtypes are in `metadata.yaml`. Colour columns follow sorted `color_id`. For this minimal schema the colour matrix is dense; a bitset or a sparse matrix is a non-breaking physical choice as long as the node-to-colour-set semantics stay the same.

`C` is a `uint8` membership mask with values 0 and 1. Node and edge masks have the same width. An optional float32 channel, `node_color_weights.npy` and `edge_color_weights.npy`, stores a score in `[0, 1]` on those same columns. A directory that omits both files has no probability channel and still loads. A positive weight requires mask value 1. The weights are not features and are not concatenated into `X`. A hard Kraken taxid stays a mask bit. `cgt_from_csr` fills the weight channel directly. `cdbg_to_cgt` fills it from `color_weights.tsv` when the CDBG has that file (#1355); otherwise it writes mask bits only. The Kaiju colouring stores no score. Contig colouring from Kraken2 or Kaiju is `colour_from_kraken2_file` / `colour_from_kaiju_file`, registered as auto colourings on `benchbuild`.

`cgt_from_csr` builds a CGT from an external CSR adjacency, the layout used by a VAEGbin bundle. It does not compact a CFA and it does not allocate a dense `N×N` matrix. The caller supplies node ids. When CFA ids are omitted, each node id is stored as its own single CFA id; that id is the caller's, not a biological name assigned here. Edge features are optional. A 1-d vector is the column `weight`. Missing edge features stay width 0; the converter does not fill them with ones. Within each CSR row, targets are sorted and edge features, edge colours, and edge colour weights move with that slot. A repeated target in one row is an error. If node colours are passed and edge colours are not, every edge is uncoloured at the same colour width. Colours are not copied into `X`.

`node_feature_names` and `edge_feature_names` remain the column order. `node_feature_registry` and `edge_feature_registry` are optional extra metadata for the same columns. A schema-1.0 directory written without those keys still loads. Loading does not invent a registry and does not change array values. Each registry entry records:

```text
name                  # the column name; f0, f1 only when the caller passed an unnamed ndarray
feature_type          # feature
namespace             # sidecar namespace, or empty when the column is not from an annotation layer
source_annotation     # empty, or namespace:feature for the sidecar layer (vector columns share that source)
normalization         # recorded, not applied; none means the values were copied unchanged
dtype                 # float32
positional            # true only for an unnamed ndarray; namespace is then empty
```

An unnamed ndarray is marked positional. Those names are not a biological namespace. A caller-supplied name list as wide as the explicit array names that block, and sidecar names are appended after it. A list as wide as the full matrix, including sidecar columns, is stored as given. Either way the explicit block has an empty namespace. A sidecar column uses `namespace:feature` or `namespace:feature:i` unless the full name list replaced that string, and the registry still records the layer as `source_annotation`.

CSR stays canonical because every feature, label, and colour row is defined on a source-major slot. `csc_from_cgt` derives an incoming-neighbor index (`indptr`, `indices`, and the CSR slot of each incoming edge) from those arrays. It does not write the CGT, does not reorder `edge_features`, and is not required to load a directory. CSC is a view for predecessor walks. It is not a stored topology and not a dense adjacency.

On-disk arrays are NumPy `.npy` files. That choice is not part of the logical contract. Predictions are not files in the CGT directory.

`dump_cgt` writes and `load_cgt` reads this directory:

```text
cgt/
  metadata.yaml             required  feature names, registries, topology: csr
  indptr.npy                required  CSR row pointer, length N+1
  indices.npy               required  CSR targets, length E
  node_features.npy         required  X_node, float32 (N, F_v)
  edge_features.npy         required  X_edge, float32 (E, F_e)
  node_colors.npy           required  C_node, uint8 (N, S)
  edge_colors.npy           required  C_edge, uint8 (E, S)
  mapping.tsv               required  dense_id, source_id, cfa_node_ids (comma-separated)
  color_ids.tsv             written   column, color_id: colour column i is color_id
  node_labels.npy           optional  y_node, int64 (N,)
  edge_labels.npy           optional  y_edge, int64 (E,)
  node_color_weights.npy    optional  float32 (N, S), same columns as C_node
  edge_color_weights.npy    optional  float32 (E, S), same columns as C_edge
```

A missing required file raises `ContractError`. `dump_cgt` removes a stale weights file when the graph has no weight channel.

## Edit proposals

An edit proposal is not a fourth graph format. Supported structural operations include `split_unitig`, `merge_unitigs`, `duplicate_unitig`, `merge_parallel` (reversible repeat unrolling and parallel collapse following `ColouringPolicy` split/merge rules, #1108), `remove_node`, `remove_edge`, and `add_edge`. A model that reads a CGT builds an `EditProposal` and does not write the CDBG or the CFA. `apply_edit_proposal` returns a new CDBG. The input object stays as it was. An invalid proposal raises `ContractError` and returns nothing.

Each edit names a CDBG unitig id or link id. A split is allowed only between CFA members. The two new unitig ids record the parent unitig id; they are not biological ids, and the CFA node ids on each side stay the original ids. The boundary CFA edge becomes a link and keeps that edge id. A merge is allowed only when one forward link joins the two unitigs, that link is the upstream unitig's only outgoing link and the downstream unitig's only incoming link, and the overlap bases match. The merged unitig records both parent unitig ids. The absorbed link becomes an internal edge and keeps its CFA edge id.

`add_edge` creates a link id that has no CFA parent. A non-forward orientation is refused when an overlap is set, because the overlap check only compares the stored sequences in forward order. `remove_node` is rejected unless the same proposal removes every link that touched that unitig. A merge is judged on the input graph, not after other edits in the same proposal remove links. Annotation edits use the sidecar. They do not change unitigs, links, sequences, or the mapping. `reassign_label` changes an existing category layer. `mark_suspicious` writes an int64 `1` on the named target only, because the sidecar has no boolean dtype.

The new graph's `graph_id` differs from the parent. `metadata.edit_provenance` stores the parent graph id, the proposal id, the edit ids, `unitig_parents`, and `link_parents`. Schema version stays 1.0. A CDBG directory without `edit_provenance` still loads.

## PyG adapter

`cgt_to_pyg.to_pyg` builds `torch_geometric.data.Data(x, edge_index, edge_attr, y)` from the CGT. `edge_index` has shape `(2, E)` and the same column order as CSR. The CGT remains the canonical object. `edge_index_array` exposes that layout without importing PyTorch Geometric.

## Shared fixtures

`mock_cfa()` is the bubble: 4 nodes, 5 edges, 2 samples, labels `genome_001`, `genome_002`, and `unclassified`, one multi-colour node (`n000002`), and two multi-colour edges (`e000002`, `e000005`). `chain_cfa()` is the compaction mock. `synthetic_genomes()` is the two-genome metagenome mock with a shared 16-mer and private flanks.

## Assembly-on-assembly evidence columns and metadata (`augment_cfa` / #304)

Both Contract 3a (`augment_cfa`, topology-extending) and Contract 4b (colouring by another assembly, topology-preserving) stay within CFA schema `1.0` and declare any continuous evidence columns in `metadata.features`:

| Table | Column | Dtype | Unit / range | Meaning |
| --- | --- | --- | --- | --- |
| `nodes.tsv` | `evidence_cov_frac` | `float32` | `[0, 1]` fraction | Default continuous gradient: fraction of base node covered by evidence alignments |
| `nodes.tsv` | `evidence_identity` | `float32` | `[0, 1]` fraction | Alignment sequence identity across covering evidence hits |
| `nodes.tsv` | `evidence_depth` | `float32` | count `>= 0` | Number / depth of supporting evidence alignments |
| `nodes.tsv` | `evidence_contigs` | `string` | comma-separated ids | Evidence contig/unitig ids aligned to the node |
| `nodes.tsv` / `edges.tsv` | `origin` | `string` | `base` / `evidence` / `both` / `bridged` | Origin of the node or edge in an augmented CFA |

Colour namespaces used for assembly-on-assembly evidence (non-gold; never collide with `GOLD_NAMESPACES`):

- `evidence_support`: discretized from `evidence_cov_frac` (`0.0` → `none`, `(0.0, 0.25)` → `low`, `[0.25, 0.75)` → `mid`, `[0.75, 1.0]` → `high`).
- `evidence_group`: evidence contig or connected-component group id.
- `evidence_edge`: direct edge alignment status (`confirmed`, `bridged`), orthogonal to `#253` `edge_colouring` (`edge_average`, `edge_decaying`).
- `assembly_source`: source assembly label (`base` label, `evidence` label, or `both` when a base element has non-zero evidence support).

Provenance in `metadata.json` (`metadata.source` / top-level provenance): records `parent_graph_id` for both assemblies (`base_graph_id` and `evidence_graph_id` / `added_assemblies`), alignment `method`, `tool_versions`, and `parameters` (bin thresholds and aligner flags). Continuous node columns propagate to CDBG via `transfer_annotations` / `aggregate_annotations(..., method="weighted_mean")` and enter CGT via the `node_annotation` sidecar (with optional `[0, 1]` `node_color_weights` / `edge_color_weights` when requested).
