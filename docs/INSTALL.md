# Installing SAPPHYRE

SAPPHYRE is a Python package installed from PyPI. It calls a few external programs, chiefly DIAMOND and BATH, which you install
separately. This guide covers both. For how to run the pipeline once it is installed, see the [User Guide](USER_GUIDE.md).

## 1. Check your platform

| Requirement | Supported |
| --- | --- |
| Operating system | Linux on x86-64 with glibc 2.28 or newer (for example Ubuntu 20.04+, Debian 10+, RHEL/Rocky/Alma 8+) |
| Windows | Through WSL2, using a Linux distribution from the list above |
| macOS, Linux on ARM | Not supported: the compiled dependencies are published only as Linux x86-64 wheels |
| Python | CPython 3.10 to 3.14 (3.12 is the reference interpreter) |

SAPPHYRE's two compiled dependencies, `sapphyre_tools` (the Rust engine) and `wrap_rocks` (RocksDB bindings), ship as prebuilt
`manylinux_2_28_x86_64` wheels with no source distribution. Check your glibc version with:

```bash
ldd --version | head -1
```

Genome runs need a multi-core machine, ample memory and fast local disk for the `datasets/` folder. The published genome
analyses ran 32 processes per genome (single-copy orthologs) and 8 (multi-copy gene families) on a 64-core workstation.

## 2. Install the Python package

Install into a fresh virtual environment so SAPPHYRE's pinned dependencies do not clash with other software.

**With venv:**

```bash
python3 -m venv ~/sapphyre-env
```

```bash
source ~/sapphyre-env/bin/activate
```

```bash
pip install --upgrade pip
```

```bash
pip install sapphyre
```

**With conda or mamba** (also convenient for the external tools in step 3):

```bash
mamba create -n sapphyre -c conda-forge -c bioconda python=3.12 pip diamond hmmer
```

```bash
mamba activate sapphyre
```

```bash
pip install sapphyre
```

`pip install sapphyre` pulls in every Python dependency, including `sapphyre_tools`, `wrap_rocks` and `pyfamsa` (FAMSA, the
default aligner, used as a library, so no FAMSA binary is needed).

## 3. Install the external tools

SAPPHYRE looks for these programs on your `PATH` and stops with `Binary not found in PATH: ...` if one a command needs is missing.

### Required

| Tool | Programs SAPPHYRE calls | Used by | How to install |
| --- | --- | --- | --- |
| DIAMOND 2.1.6 or newer | `diamond` | `diamond`, `auto`, `iterate`, `makeref --diamond` / `-all` / `-ro` | `mamba install -c bioconda diamond`, or a release binary from <https://github.com/bbuchfink/diamond/releases> |
| BATH 2.0 | `bathbuild`, `bathsearch`, `bathalign` | `hmmsearch`, `align`, `outlier`, `reconcile`, `auto` | See below; BATH is not on bioconda |
| HMMER 3.4 | `hmmbuild`, `hmmsearch` | `iterate`, `auto` | `sudo apt install hmmer` or `mamba install -c bioconda hmmer` |

`auto` checks for all six programs before it starts, even when your run will not reach the stages that use them.

**BATH.** The simplest route is a release binary from <https://github.com/TravisWheelerLab/BATH/releases>: unpack it and put
its `bin` folder on your `PATH`. To build from source instead (needs a C compiler, `make` and `autoconf`):

```bash
git clone https://github.com/TravisWheelerLab/BATH
```

```bash
cd BATH && git clone https://github.com/TravisWheelerLab/easel && (cd easel && git checkout BATH)
```

```bash
autoconf && ./configure && make && sudo make install
```

`make install` puts the programs in `/usr/local/bin`. Use `./configure --prefix=$HOME/.local` to install without `sudo`, and
add `$HOME/.local/bin` to your `PATH`.

### Optional

| Tool | Needed for | How to install |
| --- | --- | --- |
| jemalloc | Lower memory use in long runs. When `libjemalloc` is installed, SAPPHYRE restarts itself under it automatically | `sudo apt install libjemalloc2` |
| MAFFT | `--align-method mafft` (`diamond`, `makeref`, `toolset isoform`) and `toolset flanks --side-align add` | `sudo apt install mafft` |
| Clustal Omega | `--align-method clustal` | `sudo apt install clustalo` |
| BLAST+ | `toolset crosscontam`, `toolset decontam` | `sudo apt install ncbi-blast+` |
| SRA Toolkit | `toolset download` of SRA run accessions | <https://github.com/ncbi/sra-tools> |
| Kraken2 | Read contamination screening (`prepare -kdb`, `diamond -kdb`, `toolset kraken-screen`) | `mamba install -c bioconda kraken2`, plus a Kraken2 database |

## 4. Check the installation

```bash
sapphyre --version
```

This prints `sapphyre 0.12.1` (or the version you installed). Then confirm the external tools are found:

```bash
for b in diamond bathbuild bathsearch bathalign hmmbuild hmmsearch; do printf '%-11s' $b; command -v $b || echo MISSING; done
```

```bash
diamond version
```

Every line should show a path, not `MISSING`. `sapphyre -h` lists the commands, and `sapphyre <command> -h` shows each
command's options.

## 5. Upgrading

```bash
pip install --upgrade sapphyre
```

Each SAPPHYRE release sets a minimum `sapphyre_tools` and `wrap_rocks` version (0.12.1 needs `sapphyre_tools>=0.13.28` and
`wrap_rocks>=0.7.9`), and pip upgrades them when the installed ones are older. Genome sequence stores written by older releases in the text-chunk format can be converted in place to the
current, smaller 2-bit format with `sapphyre toolset repack <dataset folders>`. Run it with `--dry-run` first to see what
would change. Stores converted this way cannot be read by `sapphyre_tools` older than 0.13.20.

## 6. Installing from source (developers)

```bash
git clone https://github.com/kevinmoran1988/SAPPHYRE
```

```bash
cd SAPPHYRE && pip install -e .
```

```bash
pip install pytest && pytest -q tests
```

The unit tests need no external tools and finish in seconds. See `tests/README.md`.

## Troubleshooting

| Message | Cause and fix |
| --- | --- |
| `ERROR: Could not find a version that satisfies the requirement sapphyre_tools` | No wheel for your platform or Python. Check that you are on Linux x86-64 with glibc 2.28+ and CPython 3.10 to 3.14 (`python3 --version`). PyPy is not supported |
| `Binary not found in PATH: bathbuild, bathsearch` | BATH is not installed or its `bin` folder is not on `PATH`. In a new shell, re-run `source ~/sapphyre-env/bin/activate` and re-export `PATH` |
| `WARNING: 'mafft' was selected as the alignment method, but the 'mafft' binary was not found` | Install MAFFT, or leave `--align-method` at its default (`famsa`) |
| `sapphyre: command not found` | The virtual environment is not active. Run `source ~/sapphyre-env/bin/activate` (or `mamba activate sapphyre`) |
