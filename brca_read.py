
from Bio import SeqIO


# ==========================================
# 1. File paths
# ==========================================

fasta_path = (
    r"data\reference\GCF_000001405.40_GRCh38.p14_genomic.fna"
)

gff_path = r"data\reference\genomic.gff"

target_gene = "EGFR"


# ==========================================
# 2. Find gene in GFF
# ==========================================

gene_info = None

with open(gff_path, "r", encoding="utf-8") as file:

    for line in file:

        if line.startswith("#"):
            continue

        columns = line.strip().split("\t")

        if len(columns) != 9:
            continue

        feature = columns[2]

        if feature != "gene":
            continue

        attributes = {}

        for item in columns[8].split(";"):

            if "=" in item:
                key, value = item.split("=", 1)
                attributes[key] = value

        gene_name = (
            attributes.get("Name")
            or attributes.get("gene")
            or attributes.get("gene_name")
        )

        if gene_name == target_gene:

            gene_info = {
                "name": gene_name,
                "id": attributes.get("ID", "Unknown"),
                "chromosome": columns[0],
                "start": int(columns[3]),
                "end": int(columns[4]),
                "strand": columns[6]
            }

            break


if gene_info is None:
    raise ValueError(f"Gene {target_gene} was not found in GFF.")


# ==========================================
# 3. Extract sequence from reference genome
# ==========================================

genome = SeqIO.index(fasta_path, "fasta")

chromosome_id = gene_info["chromosome"]

if chromosome_id not in genome:
    genome.close()
    raise ValueError(
        f"Chromosome {chromosome_id} not found in reference FASTA."
    )

chromosome = genome[chromosome_id].seq

start = gene_info["start"]
end = gene_info["end"]
strand = gene_info["strand"]

gene_sequence = chromosome[start - 1:end]


# ==========================================
# 4. Handle gene orientation
# ==========================================

if strand == "-":
    gene_sequence = gene_sequence.reverse_complement()

sequence_text = str(gene_sequence).upper()


# ==========================================
# 5. Display results
# ==========================================

print("=" * 50)
print("GENE SEQUENCE EXTRACTION")
print("=" * 50)

print("Gene:", gene_info["name"])
print("Gene ID:", gene_info["id"])
print("Chromosome:", chromosome_id)
print("Strand:", strand)
print("Sequence length:", len(sequence_text), "bp")

print("\nFirst 1000 DNA bases:\n")
print(sequence_text[:1000])


# ==========================================
# 6. Save FASTA file
# ==========================================

output_file = f"{target_gene}_sequence.fasta"

with open(output_file, "w") as file:

    file.write(f">{target_gene}_GRCh38\n")

    for i in range(0, len(sequence_text), 60):
        file.write(sequence_text[i:i + 60] + "\n")


genome.close()

print("\nFull sequence saved:", output_file)
print("Extraction completed successfully!")
