
import os
import csv
from collections import Counter


# --------------------------------
# 1. Define folder and file paths
# --------------------------------

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

DATA_DIR = os.path.join(BASE_DIR, "DATA")
RESULTS_DIR = os.path.join(BASE_DIR, "results")

FASTA_FILE = os.path.join(DATA_DIR, "HBBsequence.fasta.txt")
BLAST_FILE = os.path.join(DATA_DIR, "blast_result.csv")
ANNOTATION_FILE = os.path.join(DATA_DIR, "HBB_Blastn_annotation_Table.csv")


# --------------------------------
# 2. Read FASTA file
# --------------------------------

def read_fasta(filename):

    sequence = ""

    with open(filename, "r", encoding="utf-8") as file:

        for line in file:

            line = line.strip()

            if not line.startswith(">"):
                sequence += line.upper()

    return sequence


# --------------------------------
# 3. Analyse DNA sequence
# --------------------------------

def analyse_sequence(sequence):

    counts = Counter(sequence)

    a = counts.get("A", 0)
    t = counts.get("T", 0)
    g = counts.get("G", 0)
    c = counts.get("C", 0)

    valid_bases = a + t + g + c

    if valid_bases > 0:
        gc_content = ((g + c) / valid_bases) * 100
    else:
        gc_content = 0

    return {
        "Sequence Length": len(sequence),
        "A": a,
        "T": t,
        "G": g,
        "C": c,
        "GC Content (%)": round(gc_content, 2)
    }


# --------------------------------
# 4. Read CSV files
# --------------------------------

def read_csv(filename):

    with open(filename, "r", newline="", encoding="utf-8-sig") as file:

        reader = csv.DictReader(file)

        if not reader.fieldnames:
            raise ValueError(f"No column headings found in {filename}")

        print("\nReading:", os.path.basename(filename))
        print("Column headings:", reader.fieldnames)

        return list(reader)


# --------------------------------
# 5. Find CSV columns safely
# --------------------------------

def normalize_heading(heading):

    return "".join(
        character.lower()
        for character in heading
        if character.isalnum()
    )


def get_value(row, possible_names):

    normalized_row = {
        normalize_heading(key): value
        for key, value in row.items()
        if key is not None
    }

    for name in possible_names:

        key = normalize_heading(name)

        if key in normalized_row:
            return (normalized_row[key] or "").strip()

    raise KeyError(
        f"Could not find any of these columns: {possible_names}. "
        f"Available columns: {list(row.keys())}"
    )


# --------------------------------
# 6. Combine BLAST and annotation
# --------------------------------

def combine_results(blast_data, annotation_data):

    annotation_lookup = {}

    for row in annotation_data:

        accession = get_value(
            row,
            ["Accession / Subject ID", "Accession Number", "Accession"]
        )

        annotation_lookup[accession] = row

    combined = []

    for blast_row in blast_data:

        accession = get_value(
            blast_row,
            ["Accession number", "Accession Number", "Accession"]
        )

        if accession in annotation_lookup:

            annotation_row = annotation_lookup[accession]

            combined.append({

                "Organism": get_value(
                    blast_row, ["Organism"]
                ),

                "Accession Number": accession,

                "Query Cover": get_value(
                    blast_row, ["Query cover", "Query Coverage"]
                ),

                "BLAST Identity": get_value(
                    blast_row, ["Identity", "Percent Identity"]
                ),

                "E-value": get_value(
                    blast_row, ["E-value", "E-Value"]
                ),

                "Alignment Length (bp)": get_value(
                    annotation_row,
                    ["Alignmenlength(bp)", "Alignment Length (bp)"]
                ),

                "Annotation Identity": get_value(
                    annotation_row,
                    ["Percent Identity", "Identity"]
                ),

                "Bit Score": get_value(
                    annotation_row, ["Bit Score"]
                )

            })

    return combined


# --------------------------------
# 7. Save CSV output
# --------------------------------

def save_csv(data, filename):

    if not data:
        print("No matching records found for:", filename)
        return

    with open(filename, "w", newline="", encoding="utf-8-sig") as file:

        writer = csv.DictWriter(
            file,
            fieldnames=data[0].keys()
        )

        writer.writeheader()
        writer.writerows(data)


# --------------------------------
# 8. Main pipeline
# --------------------------------

def main():

    print("Starting HBB analysis pipeline...")

    os.makedirs(RESULTS_DIR, exist_ok=True)

    # Read and analyse FASTA
    sequence = read_fasta(FASTA_FILE)

    sequence_results = analyse_sequence(sequence)

    # Read BLAST and annotation CSV files
    blast_data = read_csv(BLAST_FILE)

    annotation_data = read_csv(ANNOTATION_FILE)

    # Combine results
    combined_results = combine_results(
        blast_data,
        annotation_data
    )

    # Save sequence analysis
    save_csv(
        [sequence_results],
        os.path.join(RESULTS_DIR, "sequence_analysis.csv")
    )

    # Save combined annotation
    save_csv(
        combined_results,
        os.path.join(RESULTS_DIR, "combined_annotation.csv")
    )

    # Save text report
    report_file = os.path.join(
        RESULTS_DIR, "pipeline_report.txt"
    )

    with open(report_file, "w", encoding="utf-8") as file:

        file.write("HBB BIOINFORMATICS ANALYSIS PIPELINE\n")
        file.write("------------------------------------\n\n")

        file.write("SEQUENCE ANALYSIS\n")

        for key, value in sequence_results.items():
            file.write(f"{key}: {value}\n")

        file.write("\nBLAST ANNOTATION SUMMARY\n")
        file.write(f"Total BLAST records: {len(blast_data)}\n")
        file.write(f"Matched annotation records: {len(combined_results)}\n")

    print("\nPipeline completed successfully!")
    print("Sequence length:", sequence_results["Sequence Length"])
    print("GC content:", sequence_results["GC Content (%)"], "%")
    print("Matched records:", len(combined_results))
    print("Results saved in:", RESULTS_DIR)


# --------------------------------
# 9. Run the pipeline
# --------------------------------

if __name__ == "__main__":
    main()
