# GuideWeave

GuideWeave aligns proteins progressively using a guide tree and pairwise alignment evidence.

| Fact | Value |
| --- | --- |
| Category | msa |
| Built by | GPT-Rosalind 5.5 (xhigh) |
| Source | Python; 656 lines of code |

Rank 16 of 26 in the msa Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 39.1 | 51.4 |
| Quality | 48.9 | 58.9 |
| Speed | 0.0 | 36.0 |

## How it works

![GuideWeave, msa, 12 stages: Read and size sequences; Scale pair alignment scores; Compare sequence words; Align neighbour pairs; Build an average-linkage tree; Weight sequences by branches; Score profile columns; Add residue-link support; Align profile columns; Merge aligned profiles; Realign clades and leaves; Clean and write the alignment](docs/flow.svg)

*Figure 1. How GuideWeave works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

It constructs an average-linkage guide tree from pairwise alignment scores or k-mer distances, depending on the sequence count and estimated alignment work.
Weighted profile alignment combines BLOSUM62 scoring, position-dependent gap costs, and a pairwise residue-match library when available.
Refinement realigns selected guide-tree splits and individual sequences.

## Design compared with established tools

![GuideWeave ranks 16 of 26 in msa (Combined 39.1, SOTA baseline 51.4). It uses 10 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. GuideWeave beside the established msa tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to GuideWeave. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/run.sh` runs the tool. The tool follows the biocode-arena contract for msa.

### Run it on your own data

You need the protein sequences of one family as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `in.fasta` | The unaligned protein sequences of one family as FASTA text, not compressed. Each header line holds only the sequence name, and each name occurs once. |

The benchmark families held 4 to 142 sequences; larger families are untested.
If the headers of your sequences carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' family.fasta > in.fasta
```

Run the tool with three arguments: the input file, the output file and the number of threads.
Give both files with their full paths, as the benchmark did, because a tool may change its directory before it opens them.

```bash
bash msa-guideweave/tool/run.sh "$PWD/in.fasta" "$PWD/out.afa" 8
```

`out.afa` is the alignment as FASTA text: each input sequence under its name, with `-` for gaps, and all rows of the same length.
The order of the sequences can differ from the input, and the tool may change the case of the letters.
The tool aligns one family in one run; for several families, run it once for each file.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `61f9039772fcf5c060342abd0f341ebca3037744e11f429d37e3f33c7b5c1750`.
Catalog key: `msa/agent/gpt-rosalind-5.5-xhigh-cpu-20260909`.

Code overlap with established packages: 0.8%.


## License

See [LICENSE](LICENSE).
