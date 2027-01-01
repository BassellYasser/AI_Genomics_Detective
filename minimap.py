
import subprocess
from pathlib import Path

from gene_mapper import find_overlapping_genes


# ==========================================
# FILE PATHS
# ==========================================

MINIMAP2_PATH = Path(
    r"D:\apps\minimap\minimap2\minimap2.exe"
)

REFERENCE_INDEX = Path(
    r"D:\Coding\AI_Genomics_Detective\data\reference\human_grch38.mmi"
)

INPUT_FILE = Path(
    r"D:\Coding\AI_Genomics_Detective\DNA_Input.txt"
)

GFF_PATH = Path(
    r"D:\Coding\AI_Genomics_Detective\data\reference\genomic.gff"
)

OUTPUT_FILE = Path(
    r"D:\Coding\AI_Genomics_Detective\mapping_result.paf"
)


# ==========================================
# 1. READ DNA INPUT
# ==========================================

def read_dna_sequence():

    sequence = INPUT_FILE.read_text(encoding="utf-8")

    sequence = "".join(sequence.split()).upper()

    if not sequence:
        raise ValueError("DNA sequence is empty!")

    allowed_bases = set("ACGTN")

    if not set(sequence).issubset(allowed_bases):
        raise ValueError("Invalid DNA sequence!")

    return sequence


# ==========================================
# 2. RUN MINIMAP2
# ==========================================

def run_minimap():

    required_files = [
        MINIMAP2_PATH,
        REFERENCE_INDEX,
        INPUT_FILE,
        GFF_PATH
    ]

    for file_path in required_files:

        if not file_path.exists():
            raise FileNotFoundError(
                f"File not found: {file_path}"
            )

    dna_sequence = read_dna_sequence()

    print(f"DNA Length: {len(dna_sequence)} bp")
    print("Starting Minimap2...")

    fasta_content = f">User_DNA\n{dna_sequence}\n"

    command = [
        str(MINIMAP2_PATH),
        "-c",
        "-x", "asm5",
        "-t", "4",
        str(REFERENCE_INDEX),
        "-"
    ]

    result = subprocess.run(
        command,
        input=fasta_content,
        capture_output=True,
        text=True,
        check=True
    )

    OUTPUT_FILE.write_text(
        result.stdout,
        encoding="utf-8"
    )

    print("Minimap2 mapping completed!")

    if not result.stdout.strip():
        print("No mapping found.")
        return

    return result.stdout


# ==========================================
# 3. PARSE PAF RESULT
# ==========================================

def parse_paf(paf_content):

    alignments = []

    for line in paf_content.strip().splitlines():

        columns = line.split("\t")

        if len(columns) < 12:
            continue

        alignment = {

            "query_name": columns[0],
            "query_length": int(columns[1]),

            "query_start": int(columns[2]),
            "query_end": int(columns[3]),

            "strand": columns[4],

            "chromosome": columns[5],
            "target_length": int(columns[6]),

            "target_start": int(columns[7]),
            "target_end": int(columns[8]),

            "matches": int(columns[9]),
            "block_length": int(columns[10]),

            "mapping_quality": int(columns[11]),

            "tags": columns[12:]
        }

        alignments.append(alignment)

    if not alignments:
        return None

    # Prefer the primary alignment if available
    primary_alignments = [
        alignment
        for alignment in alignments
        if "tp:A:P" in alignment["tags"]
    ]

    if primary_alignments:
        return primary_alignments[0]

    # Otherwise select the strongest available alignment
    return max(
        alignments,
        key=lambda x: (x["mapping_quality"], x["matches"])
    )


# ==========================================
# 4. CONVERT PAF TO GFF COORDINATES
# ==========================================

def convert_coordinates(alignment):

    # PAF: 0-based, end-exclusive
    # GFF3: 1-based, end-inclusive

    genomic_start = alignment["target_start"] + 1
    genomic_end = alignment["target_end"]

    return {
        "chromosome": alignment["chromosome"],
        "start": genomic_start,
        "end": genomic_end,
        "strand": alignment["strand"]
    }


# ==========================================
# 5. FIND OVERLAPPING GENES
# ==========================================

def find_genes(mapping):

    genes = find_overlapping_genes(
        str(GFF_PATH),
        mapping["chromosome"],
        mapping["start"],
        mapping["end"],
        mapping["strand"]
    )

    return genes


# ==========================================
# 6. DISPLAY RESULTS
# ==========================================

def display_results(alignment, mapping, genes):

    print("\n========== MAPPING RESULTS ==========")

    print("Chromosome:", mapping["chromosome"])
    print("Start:", mapping["start"])
    print("End:", mapping["end"])
    print("Strand:", mapping["strand"])

    coverage = (
        (alignment["query_end"] - alignment["query_start"])
        / alignment["query_length"]
    ) * 100

    identity = (
        alignment["matches"]
        / alignment["block_length"]
    ) * 100 if alignment["block_length"] else 0

    print(f"Query Coverage: {coverage:.2f}%")
    print(f"Identity (matches/block length): {identity:.2f}%")
    print("Mapping Quality:", alignment["mapping_quality"])

    print("\n========== OVERLAPPING GENES ==========")

    if not genes:
        print("No overlapping genes found.")
        return

    for index, gene in enumerate(genes, start=1):

        print(f"\nGene #{index}")
        print("Gene Name:", gene["gene_name"])
        print("Gene ID:", gene["gene_id"])
        print("Gene Strand:", gene["strand"])
        print("Gene Start:", gene["gene_start"])
        print("Gene End:", gene["gene_end"])
        print(
            f"Query Overlap: {gene['overlap_percentage']:.2f}%"
        )
        print("Strand Match:", gene["strand_match"])


# ==========================================
# MAIN
# ==========================================

if __name__ == "__main__":

    paf_content = run_minimap()

    if paf_content:

        alignment = parse_paf(paf_content)

        if alignment is None:
            print("Could not parse mapping result.")

        else:

            mapping = convert_coordinates(alignment)

            genes = find_genes(mapping)

            display_results(
                alignment,
                mapping,
                genes
            )
