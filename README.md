# metaMetro <img src="data/metaMetro.png" align="right" width="180" alt="metaMetro logo">
### Totally coloured graphs for metagenomic assembly and graph learning

[![version](https://img.shields.io/badge/dynamic/regex?url=https%3A%2F%2Fraw.githubusercontent.com%2Fdsmutin%2FMetaMetro%2Fmain%2FVERSION&search=%5B0-9%5D%2B%5C.%5B0-9%5D%2B%5C.%5B0-9%5D%2B&label=version&color=blue)](VERSION)
[![required tests](https://img.shields.io/github/actions/workflow/status/dsmutin/MetaMetro/required-tests.yml?branch=main&label=required%20tests)](https://github.com/dsmutin/MetaMetro/actions/workflows/required-tests.yml)
[![full tests](https://img.shields.io/github/actions/workflow/status/dsmutin/MetaMetro/full-tests.yml?branch=main&label=full%20tests)](https://github.com/dsmutin/MetaMetro/actions/workflows/full-tests.yml)
[![license](https://img.shields.io/github/license/dsmutin/MetaMetro)](LICENSE)

Assembly graphs are built to spell contigs. Sample membership, genome labels, and the original nodes disappear as soon as the graph is compacted, so a later model cannot point a prediction back at the read or the genome that produced it. **metaMetro** keeps that chain. One identity runs from genome and read, through a canonical graph, a compacted coloured graph, and a tensor a graph model can train on. Each step is a contract: the contract states what must survive, and the code under it can be replaced without renegotiating the contract.

Concepts and recorded runs are on the [wiki](https://github.com/dsmutin/MetaMetro/wiki). File layouts and the seven contracts in full are in [docs/formats.md](docs/formats.md), [docs/contracts.md](docs/contracts.md), and [docs/implementation.md](docs/implementation.md).

## What it does

metaMetro stores one metagenomic assembly graph in three representations:

| Format | Role |
| --- | --- |
| **CFA** | Canonical exchange format. Nodes, sequences, edges, sample colours, and labels. This is the semantic source of truth. |
| **CDBG** | ToCUMG: a totally coloured universal metagenomic graph. Non-branching paths are compacted into unitigs. Every CFA node and edge is still recoverable, as a unitig member, an internal edge, or a link. An optional annotation sidecar holds measurements that are not topology. |
| **CGT** | Coloured graph tensor. CSR adjacency and aligned numeric arrays for graph learning. DNA stays on the CDBG. Predictions are a separate table joined by the same ids. |

Identity that every stage must preserve:

```text
genome → read → CFA node → CDBG unitig → CGT dense id → analysis result
CFA edge → CDBG link or internal edge → CGT CSR slot (links only)
```

## How it works

Seven contracts, in order:

1. **Genome → metagenome.** Slice reads in-process, or call Samovar `generate` (InSilicoSeq). Each read keeps a genome id.
2. **Metagenome → graph.** Build a de Bruijn graph, or load an assembler graph (MEGAHIT intermediate FASTG, Flye GFA).
3. **Graph → CFA.** Write the canonical directory (`metadata.yaml`, `nodes.fna`, `nodes.tsv`, `edges.tsv`). Contract **3a** (`augment_cfa`) augments a base CFA with evidence assemblies (uncovered segments, insert nodes, overlap-verified bridges, and `assembly_source` provenance).
4. **Colouring.** Colour nodes and edges without changing topology. Registered methods include read depth, composition k-means, Kraken2, Kaiju, Metax, functional (DIAMOND), `evidence_assembly` (`evidence_support`, `evidence_group`, `evidence_edge`, `assembly_source`), and decaying leakage. Colours are sets. The operations are `replace`, `merge`, `intersect`, and `subtract`. A tool selects namespaces from the ToCUMG instead of recolouring.
5. **CFA → CDBG.** Compact non-branching paths. Colours on a unitig are the union of its members. The mapping back to CFA nodes is mandatory.
6. **CDBG → CGT.** Renumber unitigs to dense ids and store topology as CSR. Features, training labels, and colours stay in separate arrays. A feature registry names the columns. Incoming adjacency (CSC) is derived when needed and is not a second stored graph.
7. **Analysis on CGT.** Train a graph convolution (NumPy by default, PyTorch Geometric when requested). Results carry `dense_id`, the CDBG unitig id, and the CFA node ids. The input tensor is not modified.

An edit proposal is not an eighth format. `apply_edit_proposal` returns a new CDBG. Splits stay on CFA member boundaries, and new unitig ids record their parents. They are not biological names.

```python
from metametro import cfa_to_cdbg, cdbg_to_cgt, mock_cfa, run_ds

cfa = mock_cfa()
cdbg = cfa_to_cdbg(cfa)
label = {row["node_id"]: int(row["label"]) for row in cfa.nodes}
node_labels = {unitig.unitig_id: label[unitig.members[0]] for unitig in cdbg.unitigs}
cgt = cdbg_to_cgt(cdbg, node_labels=node_labels)
print(run_ds(cgt, seed=0)["metadata"])
```

## Install

Conda is the only supported install:

```bash
conda env create -f environment.yml
conda activate metametro
python -m pip install --no-deps --no-build-isolation -e .
```

The last step installs the package into that environment, which gives the `metametro` command and `python -m metametro`. CI runs the same step.

From v0.17.2 on, every version has a git tag `vX.Y.Z` that matches `VERSION`. Earlier versions have no tags. To use a fixed version, check out its tag before the install, for example `git checkout v0.17.13`.

`environment.yml` sets `PYTHONPATH=src` and pins every Python dependency.

External tools are not in `environment.yml` and are not pinned there: MEGAHIT (with `megahit_toolkit`), Flye, Kraken2, Kaiju, minimap2, NCBI `datasets`, Samovar, AMBER (`amber.py` at tag `v2.0.17-beta`), and, for `roxel`, `Rscript` with the R packages `sf`, `sfnetworks`, and `tidygraph`. Install them separately when a benchmark or baseline needs them.

The Contract 7 PyTorch Geometric backend is optional and is not in the required environment:

```bash
conda env create -f environment-pyg.yml
conda activate metametro-pyg
pytest -m optional
```

## Usage

```bash
metametro --version
python examples/mock_pipeline/run.py
python examples/cgt_ml/run.py
python examples/cdbg_annotation/run.py
python examples/edit_proposal/run.py
python examples/cross_assembly/run.py
```

`metametro` (and `examples/toy/run.py`) runs Contracts 1–7 end-to-end and emits JSON with `status`, `ok`, `input_path`, `contracts`, `stages`, and `ds_backend`. The external phage run (Samovar reads, MEGAHIT intermediate graph, colouring, CDBG, CGT, both GCN backends) is `scripts/phage_baseline.py`, recorded in [docs/baseline-run.md](docs/baseline-run.md).

Benchmark graphs are built with `metametro benchbuild`. The default directory is `data/bench/{name}/{assembler}/{properties}/` under the root of the checkout, and it is gitignored. Outside a checkout, for example from the conda package, pass `--outdir`. See [docs/benchmarks.md](docs/benchmarks.md). The phage graph has a second, older generator outside `benchbuild`: `scripts/phage_baseline.py`, described above. The registered benchmark for the same five phages is `phage_species_5`.

```bash
metametro benchbuild --list
metametro benchbuild --list-colourings
metametro benchbuild --all
metametro benchbuild bubble_strain_2
metametro benchfetch phage_10      # pinned T1, T3, T4, T5, T7 into data/raw/genomes
metametro benchbuild phage_10
```

## Tests

```bash
pytest -m mandatory    # every commit
pytest                 # mandatory and optional
```

The mandatory marker selects 415 tests. Three further tests are marked optional: one runs when PyTorch Geometric is installed, one when a BubbleBlower checkout is beside the MetaMetro checkout, and one downloads the pinned phage genomes from NCBI. Genome-binning AMBER scores run via `metametro benchscore <bench_dir> --output <out_dir>` (writing `contig_f1`, `amber_f1`, `amber_ap`, and `amber_ar` to `metrics.tsv`) and call `amber.py` from [CAMI-challenge/AMBER](https://github.com/CAMI-challenge/AMBER) tag `v2.0.17-beta`. Set `AMBER_SRC` to that checkout.

## License

MIT. See [LICENSE](LICENSE) and [CONTRIBUTING.md](CONTRIBUTING.md).
