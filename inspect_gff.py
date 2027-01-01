
GFF_PATH = r"D:\Coding\AI_Genomics_Detective\data\reference\genomic.gff"

target_chromosome = "NC_000017.11"
target_start = 43044295
target_end = 43170327

with open(GFF_PATH, "r", encoding="utf-8") as file:

    for line in file:

        if line.startswith("#"):
            continue

        columns = line.strip().split("\t")

        if len(columns) != 9:
            continue

        chromosome = columns[0]
        feature = columns[2]
        start = int(columns[3])
        end = int(columns[4])
        attributes = columns[8]

        if chromosome != target_chromosome:
            continue

        if start <= target_end and end >= target_start:

            if (
                    "gene=BRCA1" in attributes
                    or "Name=BRCA1" in attributes
                    or "ID=gene-BRCA1" in attributes
            ):
                print(
                    feature,
                    start,
                    end,
                    attributes
                )