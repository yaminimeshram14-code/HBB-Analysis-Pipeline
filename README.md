# HBB-Analysis-Pipeline
Automated HBB DNA sequence analysis and BLASTn annotation pipeline using Python.

# HBB Bioinformatics Analysis Pipeline

## Project Overview
This project uses Python to analyse the human HBB (Hemoglobin Subunit Beta) DNA sequence and integrate BLASTn results with annotation data.

## Objectives
- Read and process FASTA sequences.
- Calculate sequence length and GC content.
- Analyse nucleotide composition (A, T, G, C).
- Combine BLASTn results with annotation data using accession numbers.
- Generate automated output files.

## Tools Used
- Python
- VS Code
- NCBI BLASTn
- CSV files
- GitHub

## Results

| Parameter | Result |
|---|---:|
| Gene | HBB |
| Sequence length | 444 bp |
| GC content | 56.08% |
| Matched records | 5 |

## Output Files
- `sequence_analysis.csv`
- `combined_annotation.csv`
- `pipeline_report.txt`

## How to Run

```bash
python SCRIPTS/pipeline.py
```

## Conclusion
This project demonstrates automated DNA sequence analysis, BLAST result processing, and annotation data integration using Python.
