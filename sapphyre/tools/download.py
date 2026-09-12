import csv
import os
import re
import shutil
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import PIPE

import openpyxl
import requests
from bs4 import BeautifulSoup
from isal import igzip as isal_gzip
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from ..utils.core import logv, logerr
from ..utils.common import log_worker_errors, run_tool

_DOWNLOAD_BUFFER = 1 << 20  # 1 MiB

# Assembly accessions (GCA_ = GenBank, GCF_ = RefSeq) name a genome, not a run,
# so they go to the Datasets API instead of the SRA/WGS scrapers.
_GENOME_ACCESSION = re.compile(r"^GC[AF]_\d+\.\d+$")
_DATASETS_API = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha"

# Header label naming the accession column. Matched case-insensitively; when
# absent the first column is used, which is what SRA run lists have always done.
_ACCESSION_HEADER = "assembly accession"


def _make_retrying_session() -> requests.Session:
    """Build a requests Session with retry/backoff on 5xx and 429."""
    session = requests.Session()
    retries = Retry(
        total=5,
        backoff_factor=1.5,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=("GET",),
    )
    adapter = HTTPAdapter(max_retries=retries)
    session.mount("http://", adapter)
    session.mount("https://", adapter)
    return session


_HTTP = _make_retrying_session()


def download_parallel_srr(arguments):
    """Download parallel srr.

    Args:
    ----
        arguments (Any): Value for arguments.
    Returns:
    -------
        None: None.
    """
    command, srr_acession, path_to_download, verbose = arguments
    logv(f"Attempting to download: {srr_acession}")
    logv(f"Download {srr_acession} to {path_to_download}...")

    result = run_tool(
        f"{command} {srr_acession} -O {path_to_download}",
        context=f"for {srr_acession}",
        shell=True,
        stdout=PIPE,
    )
    try:
        print(result.stdout.decode())
    except UnicodeDecodeError:
        print(
            f"Unicode decoding error reading output for {srr_acession}. Skipping.",
        )
        return


def download_parallel_wgs(arguments):
    """Download parallel wgs.

    Args:
    ----
        arguments (Any): Value for arguments.
    Returns:
    -------
        None: None.
    """
    download_link, prefix, path_to_download, verbose = arguments
    logv(f"Attempting to download: {prefix}")

    file_name = download_link.split("/")[-1]

    logv(f"Download {file_name} to {path_to_download}...")
    path = os.path.join(path_to_download, file_name)

    with _HTTP.get(download_link, timeout=(30, None), stream=True) as resp:
        resp.raise_for_status()
        resp.raw.decode_content = True
        with open(path, "wb") as fp:
            shutil.copyfileobj(resp.raw, fp, length=_DOWNLOAD_BUFFER)


def download_genome(accession, path_to_download, verbose):
    """Fetch one assembly's genomic FASTA from the NCBI Datasets API.

    The API serves a zip holding ``ncbi_dataset/data/<acc>/<acc>_<name>_genomic.fna``.
    That member is re-written as ``<acc>.fa.gz`` so prepare can read it directly
    and the genome costs roughly its download size on disk rather than ~3x it.
    """
    out_path = Path(path_to_download, f"{accession}.fa.gz")
    if out_path.exists():
        logv(f"{accession} already present, skipping.")
        return

    url = (
        f"{_DATASETS_API}/genome/accession/{accession}/download"
        "?include_annotation_type=GENOME_FASTA"
    )
    logv(f"Attempting to download: {accession}")

    zip_path = Path(path_to_download, f"{accession}.zip.part")
    try:
        with _HTTP.get(url, timeout=(30, None), stream=True) as resp:
            resp.raise_for_status()
            # Datasets serves the zip under Content-Encoding: gzip, so the raw
            # stream is still gzip-wrapped; decode it or the archive is garbage.
            resp.raw.decode_content = True
            with open(zip_path, "wb") as fp:
                shutil.copyfileobj(resp.raw, fp, length=_DOWNLOAD_BUFFER)

        with zipfile.ZipFile(zip_path) as archive:
            members = [n for n in archive.namelist() if n.endswith("_genomic.fna")]
            if not members:
                logerr(f"No genomic FASTA in the Datasets archive for {accession}")
                return
            if len(members) > 1:
                logv(f"{accession}: {len(members)} FASTA members, taking {members[0]}")

            logv(f"Download {members[0]} to {path_to_download}...")
            part_path = Path(str(out_path) + ".part")
            with archive.open(members[0]) as src, isal_gzip.open(part_path, "wb") as dst:
                shutil.copyfileobj(src, dst, length=_DOWNLOAD_BUFFER)
            part_path.replace(out_path)
    finally:
        zip_path.unlink(missing_ok=True)


@log_worker_errors
def search_and_download(arguments):
    """Look up an accession page and download matching run files.

    Args:
    ----
        arguments (Any): Value for arguments.
    Returns:
    -------
        None: None.
    """
    cmd, acession, path_to_download, verbose, wgs_flag = arguments
    if _GENOME_ACCESSION.match(acession):
        download_genome(acession, path_to_download, verbose)
        return

    if wgs_flag:
        url = f"https://www.ncbi.nlm.nih.gov/Traces/wgs/{acession}"
    else:
        url = f"https://www.ncbi.nlm.nih.gov/sra/{acession}[accn]"

    req = _HTTP.get(url, timeout=(30, None))
    soup = BeautifulSoup(req.content, "html.parser")

    if wgs_flag:
        em = soup.find("em", text="FASTA:")
        if not em:
            print(f"Failed to find FASTA: {acession}")
            return
        container = em.find_parent()
        for a in container.find_all("a", href=True):
            if "sra-download.ncbi.nlm.nih.gov" in a["href"]:
                download_parallel_wgs((a["href"], acession, path_to_download, verbose))
    else:
        for srr_acession in (
            a.contents[0]
            for a in soup.find_all("a", href=True)
            if a["href"].startswith("//trace.ncbi.nlm.nih.gov/Traces?run")
        ):
            download_parallel_srr((cmd, srr_acession, path_to_download, verbose))


def _accession_column(header):
    """Index of the column named by ``_ACCESSION_HEADER``, or None if unlabelled."""
    for i, cell in enumerate(header):
        if str(cell or "").strip().lower() == _ACCESSION_HEADER:
            return i
    return None


def _read_accessions(input_path):
    """Read the accession column out of a CSV, TSV, or spreadsheet.

    The column labelled "Assembly Accession" wins when the header names one, so
    a Datasets genome table can be passed as-is. Otherwise the first column is
    used, which is how SRA run lists have always been read.
    """
    suffix = input_path.suffix.lower()
    if suffix in {".csv", ".tsv"}:
        delimiter = "\t" if suffix == ".tsv" else ","
        with open(input_path, encoding="utf-8", newline="") as fp:
            rows = [row for row in csv.reader(fp, delimiter=delimiter, quotechar='"')]
    elif "xls" in suffix:
        workbook = openpyxl.load_workbook(input_path)
        rows = [list(row) for row in workbook.active.iter_rows(values_only=True)]
    else:
        logerr(f"Unsupported input '{suffix}'. Use .csv, .tsv, or .xlsx.")
        return []

    if not rows:
        return []

    column = _accession_column(rows[0])
    if column is None:
        column = 0
        # Run lists carry a header row; spreadsheets were never treated as if
        # they did, so only drop row 0 where that was already the behaviour.
        body = rows[1:] if suffix in {".csv", ".tsv"} else rows
    else:
        body = rows[1:]

    accessions = []
    for fields in body:
        if column >= len(fields):
            continue
        accession = str(fields[column] or "").strip()
        if accession:
            accessions.append(accession)
    return accessions


def main(args):
    """Run the download entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    cmd = "fastq-dump --split-3 --gzip"
    if args.bin:
        cmd = Path(args.bin, cmd)

    csvfile = Path(args.INPUT)
    this_suffix = csvfile.suffix

    path_to_download = Path(
        os.getcwd(), "input", csvfile.name.removesuffix(this_suffix)
    )
    os.makedirs(path_to_download, exist_ok=True)

    wgs_flag = args.wgs
    arguments = [
        (cmd, acession, path_to_download, args.verbose, wgs_flag)
        for acession in _read_accessions(csvfile)
    ]

    # Resilient download: attempt every accession regardless of individual
    # failures (each failure is already logged with context by the
    # log_worker_errors decorator), then report a summary. One bad accession
    # must neither crash the run nor cancel the remaining downloads.
    failed = 0
    if args.processes <= 1:
        for arg in arguments:
            try:
                search_and_download(arg)
            except Exception:
                failed += 1
    else:
        with ThreadPoolExecutor(args.processes) as pool:
            futures = [pool.submit(search_and_download, arg) for arg in arguments]
            for future in futures:
                try:
                    future.result()
                except Exception:
                    failed += 1

    if failed:
        logerr(
            f"{failed} of {len(arguments)} download(s) failed; see errors above. "
            "Remaining downloads completed.",
        )

    return True
