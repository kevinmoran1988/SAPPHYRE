# SAPPHYRE User Guide

SAPPHYRE recovers protein-coding genes from genome assemblies or from unassembled sequencing reads, using a reference set of
known genes (an *orthoset*). It finds each reference gene in every input, builds a gene model or contig for it, and then
aligns all inputs gene by gene into matrices ready for phylogenetics or comparative analysis.

This guide covers SAPPHYRE 0.12.0. Install it first with the [Installation Guide](INSTALL.md). Every command also documents
its own options: run `sapphyre -h`, `sapphyre <command> -h` or `sapphyre toolset <tool> -h`.

## Contents

1. [Key ideas](#1-key-ideas)
2. [Quick start](#2-quick-start)
3. [How commands are written](#3-how-commands-are-written)
4. [Input files](#4-input-files)
5. [Orthosets](#5-orthosets)
6. [The pipeline stages](#6-the-pipeline-stages)
7. [Running the pipeline with auto](#7-running-the-pipeline-with-auto)
8. [Workflows](#8-workflows)
9. [Combining taxa: reconcile and finalize](#9-combining-taxa-reconcile-and-finalize)
10. [Where the output goes](#10-where-the-output-goes)
11. [The toolset](#11-the-toolset)
12. [Performance and disk use](#12-performance-and-disk-use)
13. [Exit codes, logs and troubleshooting](#13-exit-codes-logs-and-troubleshooting)

## 1. Key ideas

| Term | Meaning |
| --- | --- |
| **Taxon** | One sample: one genome assembly, or all the read files of one library. Each becomes a folder named `<taxon>.fa` |
| **Dataset** | A folder of taxa processed together, for example all the genomes of one study |
| **Orthoset** | A reference set: for each gene, protein sequences from reference species plus their alignment and a DIAMOND database. Selected with `-os` |
| **Gene-finding mode** | `-gfm normal` (default) for single-copy genes, `-gfm multi` for multi-copy gene families, `-gfm exonfinder` to stop after alignment |
| **Per-taxon stages** | `prepare` through `merge`: each taxon is processed on its own. `auto` runs them in order |
| **Cross-taxon stages** | `reconcile` (combine and align all taxa per gene) and `finalize` (filter and package the matrices) |

## 2. Quick start

This example recovers single-copy orthologs from a few genome assemblies. Work in one folder that holds your inputs, your
orthosets and SAPPHYRE's output:

```text
project/
├── input/MyGenomes/        one FASTA file per genome (you provide)
├── orthosets/MySet/        the reference set (built with makeref, section 5; create orthosets/ first)
└── datasets/               created by SAPPHYRE
```

From `project/`, run the per-taxon pipeline on every genome:

```bash
sapphyre -p 32 -v -os MySet auto input/MyGenomes
```

Then combine the genomes gene by gene into aligned matrices:

```bash
sapphyre -p 32 -v -os MySet reconcile datasets/MyGenomes -out MyGenomes_MySet
```

Then filter and package the matrices:

```bash
sapphyre -p 8 -v finalize MyGenomes_MySet -ct -r
```

The finished per-gene amino acid and nucleotide alignments are in `MyGenomes_MySet/Processed/Target/aa` and `.../nt`.

## 3. How commands are written

```text
sapphyre [global options] <command> [command options] INPUT [INPUT ...]
```

Global options go **before** the command name; command options go after it. These are the global options you will use most:

| Option | Meaning | Default |
| --- | --- | --- |
| `-p`, `--processes` | Number of worker processes or threads | 1 |
| `-v` / `-d` | More progress output / debug output (repeat for more) | off |
| `-os`, `--orthoset` | Name of the orthoset to use. Required by most commands | none |
| `-oi`, `--orthoset-input` | Folder that holds the orthosets | `orthosets` |
| `-gfm`, `--gene-finding-mode` | `normal`, `multi` or `exonfinder` | `normal` |
| `-t`, `--table` | NCBI genetic code table for translation | 1 |
| `-c`, `--compress` | Write plain FASTA instead of gzip-compressed output | gzip on |
| `--log-file` | Write all log output to one file instead of each taxon's `logs/run.log` | off |
| `--bhmm-cache` | Folder of BATH profiles shared between runs (saves rebuilding identical profiles) | off |
| `--archive-checkpoints` | Pack finished intermediate folders into tar files to save inodes | off |
| `--nt-compression`, `--hits-compression` | RocksDB codec for the sequence and hits databases (`zstd`, `lz4`, `snappy`, `none`) | `zstd`, `lz4` |
| `-V`, `--version` | Print the version and exit | |

Command names are case-insensitive. `sapphyre -h` lists all global options.

## 4. Input files

`prepare` (the first stage) reads every sequence file in the input folder. Accepted extensions are `.fa`, `.fna`, `.fas`,
`.fasta`, `.fq`, `.fastq` and `.fsa_nt`, each optionally gzip-compressed (`.gz`).

**One taxon per file name.** The taxon name is the file name without its extensions. Trailing mate, lane and segment
markers are removed first, so the files of one paired-end library become one taxon:

| Files in `input/MyReads/` | Taxon |
| --- | --- |
| `SampleA_R1.fastq.gz`, `SampleA_R2.fastq.gz` | `SampleA.fa` |
| `SampleB_1.fq.gz`, `SampleB_2.fq.gz` | `SampleB.fa` |
| `SampleC_L001_R1_001.fastq.gz`, `SampleC_L001_R2_001.fastq.gz` | `SampleC_L001.fa` |
| `GCA_000001405.29_GRCh38_genomic.fna.gz` | `GCA_000001405.29_GRCh38_genomic.fa` |

One marker is removed (with an optional `_001`-style segment after it). So `SampleC_L001_R1_001` and `SampleC_L002_R1_001`
stay separate taxa, but `X_L001.fq` and `X_L002.fq` merge into `X.fa`. A name ending in `_1` to `_99` also loses that
suffix, so rename genome files such as `Species_2.fna` that would otherwise collide.

**Genome or reads.** `prepare` decides per taxon: two or more files, or a single FASTQ file, are reads; a single FASTA file
is a genome if any of its sequences is longer than 50,000 bp. Override this with `-it genomic` or `-it reads` (on `prepare`
or `auto`).

- **Genomes** are stored 2-bit packed in a compressed database and searched in overlapping windows, split at `N` bases.
  Scaffolds or N-free pieces shorter than `--min-seq-length` (default 90 bp) are not searched. The database sits at the
  taxon level, so runs with different orthosets share it (section 7, *Overwriting*).
- **Reads** are deduplicated, adapter-trimmed and quality-filtered (turn off with `-ntr`), and tandem-repeat reads are
  dropped (keep them with `-nrf`). A quality report is written inside each taxon folder as `<taxon>_qual.json` and
  `<taxon>_qual.html` (skip the HTML with `-nrep`; no report with `-ntr`). Kraken2 screening is optional (`-kdb`, see section 11).

## 5. Orthosets

An orthoset is a folder under `orthosets/` (or wherever `-oi` points) named after the set. You select it with
`-os <name>`. Build one with `makeref` from protein sequences of the genes you want to recover:

```bash
sapphyre -p 16 makeref -s MySet -all path/to/references
```

`-all` runs every optional step: alignment (`--align`), a count of genes per taxon (`--count`, written to `taxon_stats.csv`)
and the DIAMOND database (`--diamond`). The set is written to `orthosets/MySet/`; the parent folder (`orthosets/`, or the
one given with `-od`) must already exist.

`makeref` accepts three kinds of input:

| Input | Header format |
| --- | --- |
| A folder of FASTA files, one per gene (the gene name is the file name) | OrthoDB IDs such as `>10020_0:001a48`, where the taxon is the part before `:`. Any other first word is accepted, but it then becomes the taxon name, so give each species' IDs a common `TAXON:` prefix |
| A single FASTA file (name ending in `.fa`) or a folder of them, with metadata in the header | `>gene\|taxon\|id` (no spaces; the gene comes from the header), or `>id {"organism_name": "...", "pub_og_id": "..."}` as in OrthoDB downloads |
| An Orthograph SQLite ortholog set (`.sqlite`, `.db` and similar) | Read from the database tables |

Folders are read for `.fa` and `.fasta` files, optionally gzip-compressed.

For multi-copy gene families, build the set with `-gfm multi`:

```bash
sapphyre -p 16 -gfm multi makeref -s MyFamily -all path/to/family_fastas
```

With `-gfm multi`, the gene name comes from the file name, and the header text before the first `|` (the whole line if
there is none) names the reference. Unless that text contains a `:`, each sequence is spliced and collapsed on its own, so
every copy that passes the filters is kept. Add `-ss` to skip splicing outright. The `-k` kick list is not applied in this
mode.

When aligning (`--align` or `-all`), `makeref` removes references that disagree with their relatives: a violation filter, and a local check that flags
a wrong exon, start or end (skip them with `-sv` and `-sf`). Other useful options: `-k` (file of taxa to leave out), `-ncg`
(genes allowed to contain stop codons), `-m` (aligner: `famsa`, `mafft` or `clustal`) and `-at` (alignment threads). See
`sapphyre makeref -h`.

## 6. The pipeline stages

Each taxon passes through these stages in order. `auto` runs them for you; you can also run any one of them directly with
the same global options.

| Stage | What it does |
| --- | --- |
| `prepare` | Loads the input files into a sequence database (section 4) |
| `diamond` | Translated DIAMOND search of the taxon against the orthoset; keeps the best hits per sequence and chooses the closest references (*top references*) for each gene |
| `hmmsearch` | Searches the DIAMOND-supported regions with BATH, a frameshift-aware profile search, using profiles built from the top references; in genomes it also expands each locus to find exons DIAMOND missed |
| `reporter` | Trims each hit to the region that matches the gene and writes amino acid and nucleotide sequences per gene |
| `align` | Adds the candidate sequences to the reference alignment of each gene |
| `flexcull` | Trims poorly matching ends of candidates (normal mode only; skipped in multi and exonfinder modes) |
| `outlier` | Removes BLOSUM outlier candidates (normal mode, or `-fb`). In genomes it also resolves gene copies, fills missing exons, refines splice sites, and flags disablements and repeat copies |
| `merge` | Builds contigs from overlapping candidates (reads), or writes the final gene models, tagging pseudogenic and truncated copies, with a cluster table and a GFF of coordinates (genomes) |
| `iterate` | Run by `auto` only with `-gfm multi`, and designed for genome runs: turns the recovered copies into extra references for another round (section 8.3) |

`reconcile` and `finalize` then work across all taxa (section 9).

## 7. Running the pipeline with auto

```bash
sapphyre -p 32 -v -os MySet auto input/MyGenomes
```

`auto` runs `prepare` on `input/MyGenomes`, writes the prepared taxa to `datasets/MyGenomes/`, and then runs every later
stage on each taxon. You can pass several input folders at once.

### Starting from a later stage

Use `-s` to start at any stage, and point `auto` at the **prepared** dataset folder:

```bash
sapphyre -p 32 -v -os MySet auto -s outlier datasets/MyGenomes
```

This is how you resume after a failure, or rerun the later stages with new settings without repeating the DIAMOND and BATH
searches. A single taxon folder (`datasets/MyGenomes/GenomeA.fa`) also works as input.

### Overwriting

Only `prepare`, `diamond` and `hmmsearch` can reuse earlier results. `reporter`, `align`, `flexcull`, `outlier` and `merge`
always rewrite their output.

| Option | Effect |
| --- | --- |
| (none) | A starting `diamond` or `hmmsearch` stage reuses its existing results; every later stage redoes its work |
| `-ovw` | The starting stage redoes its work too |
| `-novw` | `prepare`, `diamond` and `hmmsearch` reuse whatever exists |

`prepare` rebuilds a taxon's sequence database each time it runs. Within one `auto -iter` run a genome is prepared once.
To reuse an existing database in a new run, for example with another orthoset, start with `-s diamond` or pass `-novw`.

### Per-stage settings in a config file

Each stage's options can be set in a JSON file:

```bash
sapphyre -os MySet auto -cfg my_settings.json input/MyGenomes
```

If `my_settings.json` does not exist, `auto` offers to write a template (answer `g`) that lists every stage and its default
options. Edit the values you need, then run the command again. Settings for stages before `-s` are ignored.

### Other auto options

| Option | Meaning |
| --- | --- |
| `-w` / `-b` | File of genes to keep / to leave out (one per line) |
| `-it` | Force `reads` or `genomic` input |
| `-msl` | Minimum input sequence length for `prepare` (default 90) |
| `-mo` | Shortest open reading frame DIAMOND searches, in amino acids (default 30); lower it with `-msl` for short reads |
| `-iter N` | Iterate until iteration N exists: N−1 rounds after the base run (`-gfm multi` only) |
| `--famsa-threads` | Threads for FAMSA reference alignment |
| `-fb` | Run BLOSUM outlier removal in every mode |
| `--log-errors` | Print the full traceback of each failure in the end-of-run summary |

A taxon or input that fails at one stage is left out of the stages after it. The other taxa carry on, and `auto` prints a
summary of what failed at the end and writes it to `datasets/logs/auto_failures.log`.

## 8. Workflows

### 8.1 Single-copy orthologs from genomes

The default mode. Each gene gets one model per genome, with any alternative coding paths the genome supports.

```bash
sapphyre -p 32 -v -os arthropodaODB12 auto input/Arthropoda
```

```bash
sapphyre -p 32 -v -os arthropodaODB12 reconcile datasets/Arthropoda -out Arthropoda_ODB12
```

```bash
sapphyre -p 8 -v finalize Arthropoda_ODB12 -ct -r
```

### 8.2 Multi-copy gene families from genomes

`-gfm multi` keeps every copy of a gene family in each genome, for families such as receptors or cytochrome P450s. Use an
orthoset built with `-gfm multi` (section 5), and pass the same `-gfm multi` to `reconcile` and `finalize`:

```bash
sapphyre -p 8 -v -os P450 -gfm multi auto input/Arthropoda
```

```bash
sapphyre -p 32 -v -os P450 -gfm multi reconcile datasets/Arthropoda -out Arthropoda_P450
```

```bash
sapphyre -p 8 -v -gfm multi finalize Arthropoda_P450 -ct -r -lc 75
```

In multi mode `flexcull` and BLOSUM outlier removal are skipped (force the latter with `-fb`). By default `finalize` keeps
every coding path of each copy; add `--collapse-isoforms` to keep only the best one per copy. Copies tagged truncated or
repeat copy are dropped unless you add `-kt`.

### 8.3 Iteration (multi-copy genome runs)

Iteration adds each genome's own recovered copies to the references and searches the genome again, which can pick up
divergent copies the original references missed:

```bash
sapphyre -p 8 -v -os P450 -gfm multi auto -iter 2 input/Arthropoda
```

Each round writes into its own folder, `<taxon>.fa/<orthoset>/iteration1/`, `iteration2/` and so on. `-iter 2` on a fresh
run gives `iteration1` plus one round into `iteration2`. `reconcile` and `combine` take the highest iteration of each genome
that has output; pass `-it N` if the last one did not finish. Iteration does not run in normal mode. `sapphyre iterate -h` lists the options that control which candidates seed the next round.

### 8.4 Reads

Put each library's read files in one input folder (section 4) and run the same commands. SAPPHYRE detects the reads,
trims them, and in `merge` builds contigs for each gene from the overlapping reads:

```bash
sapphyre -p 16 -v -os MySet auto input/MyReads
```

```bash
sapphyre -p 16 -v -os MySet reconcile datasets/MyReads -out MyReads_MySet
```

For short-insert libraries, lower the length limits together: `prepare`/`auto -msl`, `diamond -mo` (or `auto -mo`) and
`hmmsearch -bmo`. After `reconcile`, the toolset can remove cross-sample contamination (`crosscontam`), sequences outside the
target clade (`decontam`), realign contigs against the other samples (`refine`) and recover flanking and intron sequence
(`flanks`). See section 11.

### 8.5 Running the stages one at a time

Every stage can be run on its own, with the global options before the stage name:

```bash
sapphyre -p 6 prepare input/MyGenomes
```

```bash
sapphyre -p 16 -v -os MySet diamond datasets/MyGenomes
```

```bash
sapphyre -p 16 -v -os MySet hmmsearch datasets/MyGenomes
```

Continue the same way with `reporter`, `align`, `flexcull`, `outlier` and `merge`. This is useful for tuning one stage: for
example, rerun `outlier` with different settings and then `merge`, without repeating the searches.

## 9. Combining taxa: reconcile and finalize

### reconcile

```bash
sapphyre -p 32 -v -os MySet reconcile datasets/MyGenomes -out MyGenomes_MySet
```

`reconcile` collects every taxon's `merge` output under the given dataset folders (you can list several), writes one amino
acid and one nucleotide file per gene, aligns the references and candidates together, and, in normal mode, builds the
final per-gene sequences (`merge/`). In multi-copy mode it stops after alignment and `finalize` reads `align/`. It needs
the same `-os` (and `-gfm`) as the per-taxon run. Useful options: `-b` (file of taxa to leave out) and `-it N` (genome
iteration to use). `combine` runs only the first step (collecting the files) without aligning; it also needs `-os`.

### finalize

```bash
sapphyre -p 8 -v finalize MyGenomes_MySet -ct -r
```

`finalize` filters and packages the `reconcile` output. Common options:

| Option | Effect |
| --- | --- |
| `-ct` | Write a table of the taxa present in each gene |
| `-r` | Rename taxa using `names.csv` in the folder (lines of `taxon ID,name`). Without the file, `finalize` writes one with IDs as names; `-s` fills it with organism names looked up on NCBI from each taxon's accession |
| `-tf FILE` | Keep only the genes listed in FILE; the others go to `Processed/Off_Target` |
| `-k FILE` | Leave out the taxa listed in FILE |
| `-tc`, `-lc`, `-cc` | Remove genes with too few taxa, and columns with too little data (per gene or across all taxa) |
| `-ka`, `--min-aa`, `-cov` | Remove sequences that are too ambiguous, too short or cover too little of the alignment |
| `-pos 12` | Keep only the given codon positions in the nucleotide output |
| `-stop` | Replace stop codons with `X` (amino acids) and `N` (nucleotides) |
| `-con`, `-rt TAXON` | Concatenate the genes into one supermatrix, optionally starting with a chosen root taxon |
| `-app` | Write every sequence of every gene, unaligned, into one FASTA per type |
| `-kr` | Keep the reference sequences in the output |
| `-cs` | Write per-gene column statistics |

See `sapphyre finalize -h` for the full list.

## 10. Where the output goes

### Per taxon

```text
datasets/MyGenomes/
└── GenomeA.fa/
    ├── sequences/                  prepared sequence database
    └── MySet/                      one folder per orthoset
        └── iteration1/             genomes only; reads use MySet/ directly
            ├── logs/               cli_history.log and run.log
            ├── diamond/  hmmsearch/  reporter/  align/  outlier/   intermediate stages
            └── merge/
                ├── aa/  nt/                        per-gene FASTA (gzip)
                ├── MySet_cluster_iter1.csv         one row per gene copy and coding path
                └── MySet_coords_iter1.gff          genome coordinates of the gene models
```

Intermediate folders can be packed into tar files (`--archive-checkpoints`, `toolset archive`); SAPPHYRE reads them in
place.

### After reconcile and finalize

```text
MyGenomes_MySet/
├── aa/  nt/                          combined per-gene files
├── align/                            alignments
├── merge/                            final per-gene sequences (normal mode; read by finalize)
├── gff/                              per-genome coordinates
├── MySet_combined_cluster.csv        the cluster tables of all taxa
├── names.csv
└── Processed/
    ├── Target/aa  Target/nt          finished per-gene alignments
    ├── Off_Target/                   genes outside a -tf list
    └── TaxaPresent_<name>.csv        with -ct
```

## 11. The toolset

`sapphyre toolset <tool> -h` documents each tool.

| Tool | Use |
| --- | --- |
| `download` | Download genome assemblies (GCA_/GCF_ accessions) or SRA reads listed in a CSV, TSV or Excel file |
| `taxonomy` | Fill in missing taxonomy for a list of organism names from NCBI |
| `repack` | Convert genome sequence stores to the compact 2-bit format, in place (`--dry-run` to preview) |
| `archive` | Pack or unpack (`-u`) intermediate folders |
| `kraken-screen` | Classify prepared read taxa with Kraken2 and record the reads to remove; `--apply` removes them |
| `crosscontam` | Reads: remove sequences shared near-identically across taxa, then rerun merge (needs BLAST+) |
| `decontam` | Reads: remove sequences that cannot be tied to the target clade, then rerun merge |
| `refine` | Reads: realign each contig to the other samples' contigs and keep moves that fit clearly better |
| `flanks` | Reads: recover flanking and intron sequence beside the coding columns |
| `isoform` | Filter isoforms in a folder of gene files |

## 12. Performance and disk use

- `-p` sets the total number of processes. The published genome runs used `-p 32` for single-copy orthologs and `-p 8` for
  multi-copy gene families, on a 64-core machine.
- Genome databases are stored once per taxon, at the taxon level; start later orthoset runs with `-s diamond` to reuse them. The default `zstd` codec is the
  smallest; `--nt-compression lz4` is faster but larger.
- `--bhmm-cache DIR` and `diamond --top-ref-cache DIR` share BATH profiles and reference alignments between runs that use
  the same references.
- Output FASTA is gzip-compressed unless you pass `-c`.
- On Linux, install jemalloc (`libjemalloc2`) to keep memory in check during long runs. SAPPHYRE uses it automatically.

## 13. Exit codes, logs and troubleshooting

| Exit code | Meaning |
| --- | --- |
| 0 | Success |
| 1 | Failure |
| 2 | Invalid arguments |
| 3 | Partial failure: some inputs or taxa failed while others completed |

Each taxon keeps its logs in its run folder (`<taxon>.fa/<orthoset>/iteration<N>/logs/` for genomes,
`<taxon>.fa/<orthoset>/logs/` for reads). Commands run on prepared taxa are appended to `cli_history.log` there, and each
run starts a section of `run.log` headed by its command line (or goes to `--log-file`). `prepare`, and `auto` pointed at a
raw input folder, are not written to `cli_history.log`. Failures from `auto` are also in `datasets/logs/auto_failures.log`.

| Problem | What to do |
| --- | --- |
| `error: the following arguments are required: -os/--orthoset` | Add `-os <name>` **before** the command name |
| `Binary not found in PATH: ...` | Install the named tool (see the [Installation Guide](INSTALL.md)) |
| `<stage> found no prepared taxa for ...` | When starting with `-s`, pass the prepared folder (`datasets/<name>`) or a taxon folder, and run from the folder that holds `datasets/`. A nested or absolute raw input path is not mapped to `datasets/` |
| A genome is treated as reads, or the reverse | Force the type with `-it genomic` or `-it reads` |
| `reconcile` finds nothing to combine | The per-taxon run did not reach `merge` for those taxa, or `-os` differs from the one used in `auto` |
| A taxon is missing from the final matrices | Check `datasets/logs/auto_failures.log`, then that taxon's `run.log` |
| Reads from one library ended up as separate taxa | Give their files one base name followed by `_R1`/`_R2` (or `_1`/`_2`) |

To report a problem, open an issue at <https://github.com/kevinmoran1988/SAPPHYRE/issues> with the command you ran, the
SAPPHYRE version (`sapphyre --version`) and the end of the relevant `run.log`.
