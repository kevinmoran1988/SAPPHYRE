import csv
import os
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import PIPE

import openpyxl
import requests
from bs4 import BeautifulSoup
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from ..utils.core import logv, logerr
from ..utils.common import log_worker_errors, run_tool

_DOWNLOAD_BUFFER = 1 << 20  # 1 MiB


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

    arguments = []
    wgs_flag = args.wgs
    if this_suffix == ".csv":
        with open(csvfile, encoding="utf-8") as fp:
            csv_read = csv.reader(fp, delimiter=",", quotechar='"')
            for i, fields in enumerate(csv_read):
                if i == 0:
                    continue
                acession = fields[0]

                arguments.append(
                    (cmd, acession, path_to_download, args.verbose, wgs_flag)
                )
    elif "xls" in this_suffix:
        workbook = openpyxl.load_workbook(csvfile)
        sheet = workbook.active
        for row in sheet.iter_rows(values_only=True):
            fields = list(row)
            acession = fields[0]
            arguments.append((cmd, acession, path_to_download, args.verbose, wgs_flag))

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
