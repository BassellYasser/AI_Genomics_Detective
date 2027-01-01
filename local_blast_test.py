
import subprocess
import re

from gene_mapper import find_overlapping_genes


# ==========================================
# 1. Paths
# ==========================================

BLASTN_PATH = (
    r"C:\Program Files\NCBI\blast-2.17.0+\bin\blastn.exe"
)

DATABASE_PATH = (
    r"D:\Coding\AI_Genomics_Detective\data\reference\human_grch38_db"
)

GFF_PATH = (
    r"D:\Coding\AI_Genomics_Detective\data\reference\genomic.gff"
)


# ==========================================
# 2. DNA Sequence
# ==========================================

# ضع تسلسل DNA الذي تريد البحث عنه هنا
dna_sequence = """
CGAGGTTTCTCCGTATTGGTCAGGCTGGTCTTGAACTCCCGACCTCAGGTCATCCGCCCG
CCTCGGCCTCCCTAAGTGCTGTGATTACAGGCGTGAGCCACCACGCCCAGCCCAATTTAC
CTTATTTTAAAATGATAAAATGAAGTTGTCATTTTTCTAAACCTTTTTAAAAGATACATG
TTTTTCTAATGTGTTAAAGTTCATTGGAACAGAAAGAGATAGATTTATCTGCTGTTTGCG
TTGAAGAAGTACAAAATGTCCTTAATGCTATGCAGAAAATCTTACAGTGTCCAATCTGGT
AAGTCACCAGAAGAGGGTATTAATTTGGGATTCCTATATGATTATCTCCTATGCAAATGA
"""


# ==========================================
# 3. Clean and Validate DNA
# ==========================================

dna_sequence = "".join(dna_sequence.split()).upper()

if not dna_sequence or dna_sequence == "PASTE_YOUR_DNA_SEQUENCE_HERE":
    raise ValueError("Please enter a DNA sequence.")

allowed_bases = set("ACGTN")

if not set(dna_sequence).issubset(allowed_bases):
    raise ValueError("Invalid DNA sequence. Use only A, C, G, T, N.")

print("=" * 60)
print("LOCAL BLAST - HUMAN GENOME SEARCH")
print("=" * 60)

print("Query length:", len(dna_sequence), "bp")


# ==========================================
# 4. Run Local BLAST
# ==========================================

command = [
    BLASTN_PATH,
    "-task", "blastn",
    "-db", DATABASE_PATH,
    "-query", "-",
    "-outfmt",
    "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore",
    "-perc_identity", "100",
    "-max_target_seqs", "1000",
    "-num_threads", "4",
    "-dust", "no",
    "-soft_masking", "false"
]

query_fasta = f">test_sequence\n{dna_sequence}\n"

result = subprocess.run(
    command,
    input=query_fasta,
    capture_output=True,
    text=True
)


# ==========================================
# 5. Check BLAST Execution
# ==========================================

if result.returncode != 0:
    print("\nBLAST ERROR:")
    print(result.stderr)
    raise RuntimeError("Local BLAST failed.")

if not result.stdout.strip():
    print("\nNo matching sequences found.")
    raise SystemExit


# ==========================================
# 6. Parse and Filter Results
# ==========================================

exact_matches = []

for line in result.stdout.strip().splitlines():

    row = line.split("\t")

    if len(row) != 10:
        continue

    pident = float(row[2])
    alignment_length = int(row[3])

    query_coverage = alignment_length / len(dna_sequence) * 100

    # Accept:
    # 100% identity
    # At least 70% of the input sequence aligned

    if pident == 100.0 and query_coverage >= 70:

        exact_matches.append(row)


# ==========================================
# 7. Display Results
# ==========================================

if not exact_matches:

    print("\nNo matches passed the filtering criteria.")

else:

    print("\nMatches found:", len(exact_matches))

    for index, row in enumerate(exact_matches, start=1):

        chromosome_raw = row[1]

        pident = float(row[2])
        alignment_length = int(row[3])

        query_start = int(row[4])
        query_end = int(row[5])

        subject_start = int(row[6])
        subject_end = int(row[7])

        evalue = row[8]
        bitscore = row[9]

        # Extract chromosome accession from BLAST subject ID
        chromosome_match = re.search(
            r"NC_\d+\.\d+",
            chromosome_raw
        )

        if chromosome_match:
            chromosome = chromosome_match.group()
        else:
            chromosome = chromosome_raw

        # Normalize genomic coordinates
        genomic_start = min(subject_start, subject_end)
        genomic_end = max(subject_start, subject_end)

        # Determine alignment orientation
        strand = "+" if subject_start <= subject_end else "-"

        query_coverage = alignment_length / len(dna_sequence) * 100

        print("\n" + "=" * 60)
        print(f"MATCH #{index}")
        print("=" * 60)

        print("Chromosome:", chromosome)

        print(
            "Reference genomic coordinates:",
            f"{genomic_start:,} - {genomic_end:,}"
        )

        print("Strand:", strand)

        print("Identity:", f"{pident}%")

        print("Alignment length:", alignment_length, "bp")

        print(
            "Query coordinates:",
            f"{query_start} - {query_end}"
        )

        print("Query coverage:", f"{query_coverage:.2f}%")

        print("E-value:", evalue)

        print("Bit score:", bitscore)

        # ==========================================
        # 8. Find Overlapping Genes
        # ==========================================

        genes = find_overlapping_genes(
            GFF_PATH,
            chromosome,
            subject_start,
            subject_end,
            strand
        )

        print("\nOverlapping genes:")

        if not genes:

            print("No overlapping genes found.")

        else:

            for gene in genes:

                print("\nGene name:", gene["gene_name"])
                print("NCBI Gene ID:", gene["gene_id"])
                print(
                    "Gene coordinates:",
                    f'{gene["gene_start"]:,} - {gene["gene_end"]:,}'
                )

                print("Gene strand:", gene["strand"])

                print(
                    "Overlap with alignment:",
                    f'{gene["overlap_percentage"]:.2f}%'
                )

                if gene["strand_match"]:
                    print("Orientation: MATCH")
                    print("Candidate: Compatible with BLAST orientation")
                else:
                    print("Orientation: OPPOSITE")
                    print("Candidate: Opposite to BLAST orientation")

print("\n" + "=" * 60)
print("SEARCH COMPLETED")
print("=" * 60)
