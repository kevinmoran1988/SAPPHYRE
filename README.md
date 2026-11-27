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

	pip install sapphyre

Linux x86-64 (glibc 2.28+) or WSL2, CPython 3.10-3.14. The external tools above are installed separately.
See the [Installation Guide](docs/INSTALL.md) and the [User Guide](docs/USER_GUIDE.md).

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

Exit status:

	0   success
	1   failure
	2   invalid arguments
	3   partial failure: some inputs or taxa failed while others completed
	    (auto, iterate, diamond, hmmsearch, reporter, align, flexcull and merge)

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
	                        normal, multi, exonfinder.
	                        {DEFAULT: normal}
	--keep-all-mappings     Reads only: keep every mapping of a read. Skips the hmmsearch
	                        multi-gene filter and the reporter's duplicate removal.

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

## Credits and licence

Sapphyre is licensed under GPL-3.0-or-later (`LICENSE`).

It uses these programs:

- DIAMOND: Buchfink, Reuter & Drost (2021), Nature Methods 18:366-368
- BATH: Krause, Shands & Wheeler (2024), Bioinformatics Advances 4:vbae088
- HMMER 3: Eddy (2011), PLoS Computational Biology 7:e1002195
- FAMSA: Deorowicz, Debudaj-Grabysz & Gudyś (2016), Scientific Reports 6:33964
- MAFFT (optional): Katoh & Standley (2013), Molecular Biology and Evolution 30:772-780
- Clustal Omega (optional): Sievers et al. (2011), Molecular Systems Biology 7:539
- BLAST+ (`toolset crosscontam`): Camacho et al. (2009), BMC Bioinformatics 10:421
- SRA Toolkit (`toolset download`): NCBI

It contains code ported from:

- NCBI SEG as in BLAST+ (public domain): low-complexity masking; Wootton & Federhen (1993), Computers & Chemistry 17:149-163

Its compiled engine, [sapphyre_tools](https://github.com/mvalentine65/blosum_distance), contains code ported from:

- BATH, HMMER and Easel (BSD 3-clause): profile HMM alignment and its SIMD
- fastp (MIT): read trimming, adapter detection and overlap correction; Chen, Zhou, Chen & Gu (2018), Bioinformatics 34:i884-i890

Its codon alignment (`pn2codon`) began as a port of PAL2NAL and has since been rewritten: Suyama, Torrents & Bork (2006), Nucleic Acids Research 34:W609-W612.

The notices of all of these are in `LICENSE-THIRD-PARTY`.

Data, formats and methods:

- `makeref` reads OrthoDB gene sets: Tegenfeldt et al. (2025), Nucleic Acids Research 53:D516-D522
- `makeref` also reads Orthograph's SQLite ortholog sets: Petersen et al. (2017), BMC Bioinformatics 18:111
- `toolset download` fetches from NCBI Datasets (O'Leary et al. 2024, Scientific Data 11:732) and the Sequence Read Archive (Leinonen, Sugawara & Shumway 2011, Nucleic Acids Research 39:D19-D21)
- `finalize` counts missing data as Dietz et al. (2023), Methods in Ecology and Evolution 14:543-555
- Donor splice site frequencies are from Senapathy, Shapiro & Harris (1990), Methods in Enzymology 183:252-278
