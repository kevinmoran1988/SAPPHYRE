import csv
from math import ceil
import time
import openpyxl
import requests
from bs4 import BeautifulSoup
from multiprocessing.pool import ThreadPool as Pool
from ..utils.core import logerr, logv
from ..utils.common import log_worker_errors
from ..utils.web import fetch_url
import os


def get_target_col(row, column_name, verbose, is_xlsx=False):
    """Return target col.

    Args:
    ----
        row (Any): Value for row.
        column_name (Any): Value for column name.
        verbose (Any): Verbosity level.
        is_xlsx (Any): Boolean flag controlling whether to xlsx.
    Returns:
    -------
        Any: Computed result for get target col.
    """
    order = []
    for val in row:
        order.append(val)

    if column_name.lower() == "search":
        print("Searching for organism column")
        column_names = ["organism", "organism_name", "organismname", "organism name"]
    else:
        column_names = [column_name]

    if is_xlsx:
        lowered_cols = list(map(lambda x: str(x.value).lower(), order))
    else:
        lowered_cols = list(map(lambda x: str(x).lower(), order))

    target_col = None
    for col_name in column_names:
        if col_name in lowered_cols:
            target_col = lowered_cols.index(col_name)
            break

    if target_col is None:
        logv(f"Could not find organism column, tried [{', '.join(column_names)}]")
        exit(1)

    else:
        logv(f"Found target column: {target_col}")

    return target_col


def do_scrape(query, verbose):
    """Run scrape.

    Args:
    ----
        query (Any): Query identifier from HMM output.
        verbose (Any): Verbosity level.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    url = "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?name={}".format(
        query
    )

    req = fetch_url(url)
    if req is None:
        return {}, False
    logv(req.url, level=2)
    soup = BeautifulSoup(req.content, "html.parser")

    worked = True
    for strong in soup.find_all("strong"):
        strong_content = strong.contents[0]
        if "<" in strong_content and ">" in strong_content:
            worked = False
            break

    if not worked:
        return {}, worked

    this_out = {}
    done = []

    worked = False
    for a in soup.find_all("a"):
        if "command=show" in a["href"]:
            if a.get("title", ""):
                field = a.get("title", "").title()
                done.append(field)
                if field in this_out:
                    field = f"{field}_{done.count(field)}"
                this_out[field.lower()] = a.contents[0]
                worked = True
    return this_out, worked


@log_worker_errors
def scrape(organisms, verbose):
    """Scrape taxonomy metadata for a chunk of organisms.

    Args:
    ----
        organisms (Any): Value for organisms.
        verbose (Any): Verbosity level.
    Returns:
    -------
        Any: Computed result for scrape.
    """
    logv(f"Thread started: Scraping {len(organisms)}")
    this_values = {}
    for organism in organisms:
        try:
            this_out, worked = do_scrape(organism, verbose)

            if not worked:
                continue

            this_values[organism] = this_out
        except Exception:
            logerr(f"Warning: failed to scrape organism {organism}")
            continue

    return this_values


def main(args):
    """Run the taxonomy filler entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    start = time.time()
    file_input = args.INPUT
    processes = args.processes
    output_fails = args.output_fails
    verbose = args.verbose
    column_name = args.organism_col

    # Use the user-specified output path if given, else prefix Filled_ to the input name
    out = args.output or os.path.join(
        os.path.dirname(file_input), "Filled_" + os.path.basename(file_input)
    )

    output_type = out.split(".")[-1]

    # --output may relocate/rename the file but must keep the input's format
    # family: the cross-format conversion paths below are not fully implemented,
    # so reject a mismatch cleanly instead of duplicating a header, writing cell
    # reprs (xlsx->csv), or crashing on wb=None (unknown extension).
    src_is_xlsx = file_input.split(".")[-1] not in {"csv", "tsv"}
    if output_type not in {"csv", "tsv", "xlsx"} or (output_type == "xlsx") != src_is_xlsx:
        logerr(
            f"--output must keep the input format "
            f"({'xlsx' if src_is_xlsx else 'csv/tsv'}); got '.{output_type}'.",
        )
        return False

    rows = []
    to_scrape = []

    wb = None
    if file_input.split(".")[-1] in {"csv", "tsv"}:
        input_type = file_input.split(".")[-1]
        with open(file_input, "r") as f:
            csv_reader = csv.reader(
                f, delimiter="," if input_type == "csv" else "\t", quotechar='"'
            )
            for i, row in enumerate(csv_reader):
                if i == 0:
                    rows.append(row)
                    order = row
                    target_col = get_target_col(row, column_name, verbose)
                else:
                    rows.append(row)
                    organism_name = row[target_col]
                    to_scrape.append(organism_name)
    else:
        input_type = "xlsx"
        wb = openpyxl.load_workbook(file_input)
        sheet = wb[wb.sheetnames[0]]
        for i, row in enumerate(sheet.rows):
            if i == 0:
                rows.append(row)
                order = [x.value for x in row]
                target_col = get_target_col(row, column_name, verbose, True)
            else:
                rows.append(row)
                organism_name = row[target_col].value
                to_scrape.append(organism_name)

    to_scrape = list(set(to_scrape))

    genus_scrape = set()
    for organism in to_scrape:
        genus = organism.replace("_", " ").split(" ")[0]
        genus_scrape.add(genus)

    genus_scrape = list(genus_scrape)

    x = max(1, ceil(len(genus_scrape) / processes))
    arguments = [
        (genus_scrape[i : i + x], verbose) for i in range(0, len(genus_scrape), x)
    ]

    if processes == 1:
        results = [scrape(*i) for i in arguments]
    else:
        with Pool(processes) as p:
            results = p.starmap(scrape, arguments)

    genus_dict = {}
    for result in results:
        genus_dict.update(result)

    final_dict = {}

    organism_to_scrape = []
    original_names = {}
    for organism in to_scrape:
        genus = organism.replace("_", " ").split(" ")[0]
        if genus in genus_dict:
            final_dict[organism] = genus_dict[genus]
        else:
            formatted_name = (
                organism.replace("PROKKA_", "")
                .replace("_", " ")
                .replace(" sp.", "")
                .replace(" spp.", "")
                .replace("nr.", "")
                .strip()
            )
            original_names[formatted_name] = organism
            organism_to_scrape.append(formatted_name)

    x = max(1, ceil(len(organism_to_scrape) / processes))
    arguments = [
        (organism_to_scrape[i : i + x], verbose)
        for i in range(0, len(organism_to_scrape), x)
    ]

    if processes == 1:
        results = [scrape(*i) for i in arguments]
    else:
        with Pool(processes) as p:
            results = p.starmap(scrape, arguments)

    for result in results:
        for key, values in result.items():
            final_dict[original_names[key]] = values

    all_fails = set(to_scrape) - set(final_dict.keys())
    if all_fails:
        if not output_fails:
            logv(f"Failed to scrape {len(all_fails)} organisms, use -of to output them")
        else:
            logv(f"Wrote {len(all_fails)} failed organisms")
            with open(output_fails, "w") as f:
                for fail in all_fails:
                    f.write(fail + "\n")

    lowered_order = [str(col).lower() for col in order]

    for i, row in enumerate(rows):
        if i == 0:
            continue
        if input_type in {"csv", "tsv"}:
            if len(order) != len(row):
                row += [""] * (len(order) - len(row))
            organism_name = row[target_col]
        else:
            organism_name = row[target_col].value

        this_out = final_dict.get(organism_name, {})

        for x, col in enumerate(order):
            col = lowered_order[x]
            if col in this_out:
                val = this_out[col]
                if input_type in {"csv", "tsv"}:
                    if x >= len(row):
                        row.append(val)
                        continue

                    row[x] = val
                    continue

                row[x].value = val

    if output_type in {"csv", "tsv"}:
        with open(out, "w") as f:
            csv_writer = csv.writer(
                f, delimiter="," if output_type == "csv" else "\t", quotechar='"'
            )
            for row in rows:
                csv_writer.writerow(row)
    else:
        if input_type in {"csv", "tsv"} and output_type == "xlsx":
            wb = openpyxl.Workbook()
            sheet = wb.active

            for i, col in enumerate(order):
                sheet.cell(row=1, column=i + 1, value=col)

            for i, row in enumerate(rows):
                for j, val in enumerate(row):
                    sheet.cell(row=i + 2, column=j + 1, value=val)
        wb.save(out)

    logv("Done. Took {:.2f} seconds".format(time.time() - start))

    return True
