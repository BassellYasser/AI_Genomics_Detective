
import re


def find_overlapping_genes(
    gff_path,
    chromosome,
    hit_start,
    hit_end,
    hit_strand
):

    # 1. Normalize chromosome accession
    match = re.search(r"NC_\d+\.\d+", chromosome)

    if match:
        chromosome = match.group()

    # 2. Normalize coordinates
    hit_start, hit_end = sorted([hit_start, hit_end])

    overlapping_genes = []

    # 3. Read GFF
    with open(gff_path, "r", encoding="utf-8") as file:

        for line in file:

            if line.startswith("#"):
                continue

            columns = line.strip().split("\t")

            if len(columns) != 9:
                continue

            seqid = columns[0]
            feature = columns[2]

            if feature != "gene":
                continue

            if seqid != chromosome:
                continue

            gene_start = int(columns[3])
            gene_end = int(columns[4])
            gene_strand = columns[6]

            # 4. Check genomic overlap
            if hit_start <= gene_end and hit_end >= gene_start:

                overlap_start = max(hit_start, gene_start)
                overlap_end = min(hit_end, gene_end)

                overlap_length = overlap_end - overlap_start + 1
                hit_length = hit_end - hit_start + 1

                overlap_percentage = (
                    overlap_length / hit_length
                ) * 100

                # 5. Extract attributes
                attributes = {}

                for item in columns[8].split(";"):

                    if "=" in item:
                        key, value = item.split("=", 1)
                        attributes[key] = value

                gene_name = (
                    attributes.get("Name")
                    or attributes.get("gene")
                    or attributes.get("gene_name")
                    or "Unknown"
                )

                # Extract official NCBI Gene ID
                dbxref = attributes.get("Dbxref", "")

                gene_id = "Unknown"

                for item in dbxref.split(","):

                    if item.startswith("GeneID:"):
                        gene_id = item.replace("GeneID:", "")
                        break

                # 6. Compare gene strand with BLAST strand
                strand_match = gene_strand == hit_strand

                overlapping_genes.append({

                    "gene_name": gene_name,
                    "gene_id": gene_id,
                    "chromosome": chromosome,

                    "gene_start": gene_start,
                    "gene_end": gene_end,

                    "strand": gene_strand,

                    "overlap_start": overlap_start,
                    "overlap_end": overlap_end,

                    "overlap_length": overlap_length,
                    "overlap_percentage": overlap_percentage,

                    "strand_match": strand_match

                })

    # 7. Rank candidates
    overlapping_genes.sort(
        key=lambda gene: (
            gene["strand_match"],
            gene["overlap_percentage"]
        ),
        reverse=True
    )

    return overlapping_genes
