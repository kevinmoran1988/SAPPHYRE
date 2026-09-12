# sapphyre

Sapphyre is an assembly-less solution for processing high-throughput sequencing reads for phylogenetics.

## Requirements

### External tools

Required:

| Tool | Install |
| --- | --- |
| Diamond 2.1.6+ | <https://github.com/bbuchfink/diamond> |
| HMMER 3 | `sudo apt install hmmer` |
| BATH | <https://github.com/TravisWheelerLab/BATH> |

Optional:

| Tool | Needed for |
| --- | --- |
| MAFFT | `--align-method mafft` |
| Clustal Omega | `--align-method clustal` |
| SRA Toolkit | `toolset download` on SRA run accessions |
| BLAST+ | `toolset crosscontam` |

`--align-method` defaults to `famsa`, which needs no external binary.

### Python

3.10 through 3.14. Dependencies are declared in `pyproject.toml` and installed
by pip.

## Install

	pip install -e .

## Usage

Generic command line:

	sapphyre <global args> <module> <module args> <INPUT>
	sapphyre -p 32 -v -os Lepidoptera_orthoDB9_extended diamond test_dataset/*.fa

Pipeline order:

	prepare -> diamond -> hmmsearch -> reporter -> align -> flexcull (optional)
	        -> outlier -> merge -> reconcile -> finalize

Example run, verbose, 16 threads:

	sapphyre -p 6 prepare input/lepidoptera
	sapphyre -p 16 -v -os Lepidoptera_orthoDB9_extended diamond sapphyre/lepidoptera/*.fa
	sapphyre -p 16 -v -os Lepidoptera_orthoDB9_extended hmmsearch sapphyre/lepidoptera/*.fa
	sapphyre -p 16 -v -os Lepidoptera_orthoDB9_extended reporter sapphyre/lepidoptera/*.fa
	sapphyre -p 8  -v -os Lepidoptera_orthoDB9_extended align sapphyre/lepidoptera/*.fa
	sapphyre -p 16 -v flexcull sapphyre/lepidoptera/*.fa
	sapphyre -p 16 -v outlier sapphyre/lepidoptera/*.fa
	sapphyre -p 16 -v merge sapphyre/lepidoptera/*.fa

`auto` wraps the whole sequence, and can start at any stage or read a config file:

	sapphyre -p 16 -v -os Lepidoptera_orthoDB9_extended auto input/lepidoptera

## Modules

| Module | Purpose |
| --- | --- |
| `prepare` | Loads nucleotide sequence files (`.fa`, `.fas`, `.fasta`, `.fq`, `.fastq`, `.gz`) into a rocksdb database. |
| `diamond` | Uses Diamond to score sequences against a reference orthoset. |
| `hmmsearch` | Scores Diamond hits against a profile built from top references. |
| `reporter` | Trims sequences to the mapped region. Produces AA and NT output. |
| `align` | Aligns AA sequences against the existing reference alignment. |
| `flexcull` | Adaptive trimming of the start and end of candidate reads. Optional. |
| `outlier` | Removes outlier sequences from aligned MSAs prior to contig creation. |
| `merge` | Generates contigs from overlapping reads using a candidate consensus. |
| `combine` | Merges AA and NT files across taxa into a single AA/NT pair per gene. |
| `reconcile` | Multi-taxa MSA wrapper: combines, aligns, and produces final scaffolds. |
| `finalize` | Finalizes a dataset and prepares it for analysis. |
| `makeref` | Reference set generation tool. |
| `iterate` | Converts a dataset into a refset for reprocessing. |
| `auto` | Runs the pipeline end to end, optionally from a config file or a chosen start stage. |
| `toolset` | `taxonomy`, `download`, `isoform`, `archive`, `crosscontam`. |

## Help

	sapphyre -h
	sapphyre <module> -h
	sapphyre toolset <tool> -h

Global flags:

	-p, --processes         Threads used to call processes. {DEFAULT: 1}
	-v, --verbose           Verbosity level. Repeat for more.
	-d, --debug             Debug level. Repeat for more.
	-os, --orthoset         Orthoset name.
	-oi, --orthoset-input   Path to the orthosets folder.
	-t, --table             NCBI translation table ID. {DEFAULT: 1}
	-c, --compress          Write plain fasta; output is gzip-compressed by default.
	-gfm, --gene-finding-mode
	                        normal, multi, map, mapmulti, exonfinder, prokka, mapreads.
	                        {DEFAULT: normal}

## Tests

	pip install pytest
	pytest

See `tests/README.md`.

## Development setup

Some dependencies build C/C++ extensions, so a toolchain is needed:

	~$ apt install build-essential

Then:

	~$ python -m venv venv
	~$ source venv/bin/activate
	~$ pip install -e .
