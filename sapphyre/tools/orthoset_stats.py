import os
import argparse


def generate_gene_matrix(
    orthoset_source, orthoset_genes, orthoset_target, folder2, output_csv
):
    """Generate gene matrix.

    Args:
    ----
        orthoset_source (Any): Value for orthoset source.
        orthoset_genes (Any): Value for orthoset genes.
        orthoset_target (Any): Value for orthoset target.
        folder2 (Any): Value for folder2.
        output_csv (Any): Value for output csv.
    Returns:
    -------
        None: None.
    """
    genes = set()
    samples = []
    folder1 = os.path.join(orthoset_source, orthoset_target, orthoset_genes)
    # Collect all genes from folder1
    for gene_file in os.listdir(folder1):
        if gene_file.endswith(".fa"):
            genes.add(gene_file.split(".")[0])
    with open(output_csv, "w") as f:
        f.write("," + ",".join(genes))

        # Collect all samples from folder2 and check for gene presence
        for sample_folder in os.listdir(folder2):
            sample_path = os.path.join(folder2, sample_folder, "align")
            if os.path.isdir(sample_path):
                samples.append(sample_folder)

                genes_present = {
                    gene.split(".")[0]: False
                    for gene in os.listdir(sample_path)
                    if gene.endswith(".fa") or gene.endswith(".fa.gz")
                }
                data = sample_folder
                for gene in genes:
                    if gene in genes_present:
                        data += ",1"
                    else:
                        data += ",0"
                f.write("\n" + data)


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Generate gene matrix.")
    parser.add_argument(
        "-od",
        "--orthoset_dir",
        type=str,
        default="Orthosets",
        help="Path to the orthoset directory",
    )
    parser.add_argument(
        "-ogd",
        "--orthoset_gene_dir",
        type=str,
        default="raw",
        help="Path to the orthoset gene directory",
    )
    parser.add_argument(
        "-ortho", "--orthoset", type=str, default="CazyCleanHGT", help="Target Orthoset"
    )
    parser.add_argument(
        "-i",
        "--input_dir",
        type=str,
        default="Datasets",
        help="Path to the input directory",
    )
    parser.add_argument(
        "-o",
        "--output_csv",
        type=str,
        default="gene_matrix.csv",
        help="Path to the output CSV file",
    )

    args = parser.parse_args()

    generate_gene_matrix(
        args.orthoset_dir,
        args.orthoset_gene_dir,
        args.orthoset,
        args.input_dir,
        args.output_csv,
    )
