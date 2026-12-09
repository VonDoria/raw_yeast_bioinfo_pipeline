import os
import sys
import pandas as pd
from Bio import AlignIO
from datetime import datetime

# ==============================================================================
# ARGUMENTS AND LOGGING
# ==============================================================================
OUTPUT_DIR = sys.argv[1]
SEQ_TYPE = sys.argv[2]

def log_info(msg):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{timestamp}] [INFO] {msg}", flush=True)

def log_error(msg):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{timestamp}] [ERROR] {msg}", file=sys.stderr, flush=True)
    sys.exit(1)

# ==============================================================================
# MAIN PIPELINE
# ==============================================================================
if __name__ == "__main__":
    aligned_folder = os.path.join(OUTPUT_DIR, "genes_aligned")
    csv_presence = os.path.join(OUTPUT_DIR, "gene_presence_matriz.csv")

    if not os.path.exists(aligned_folder):
        log_error(f"Aligned genes folder not found: {aligned_folder}")

    if not os.path.exists(csv_presence):
        log_error(f"Presence matrix not found: {csv_presence}")

    log_info("Concatenating alignments and building the Supermatrix...")

    # Load samples list from previously generated presence matrix
    samples_df = pd.read_csv(csv_presence)
    samples = samples_df[samples_df.columns[0]].tolist()

    super_alignment = {sample: "" for sample in samples}
    partitions = []
    current_position = 1

    aligned_files = [f for f in os.listdir(aligned_folder) if f.endswith(".fasta")]
    total_files = len(aligned_files)
    
    if total_files == 0:
        log_error("No FASTA files found in the aligned genes directory.")

    # Iterate over each aligned gene to append to the global supermatrix
    for gene in aligned_files:
        aligned_path = os.path.join(aligned_folder, gene)
        alignment = AlignIO.read(aligned_path, "fasta")
        
        gene_len = alignment.get_alignment_length()
        gene_name = gene.split("_")[0]
        
        # Track partition coordinates for IQ-TREE (Nexus format)
        partitions.append(f"{SEQ_TYPE.upper()}, {gene_name} = {current_position}-{current_position + gene_len - 1}")
        current_position += gene_len

        # Fill the sequence for each sample
        for sample in samples:
            found = False
            for record in alignment:
                if record.id == sample:
                    super_alignment[sample] += str(record.seq)
                    found = True
                    break
            
            # If the sample lacks this specific gene, fill with gaps (-) matching gene length
            if not found:
                super_alignment[sample] += "-" * gene_len

    # ==========================================================================
    # FILE OUTPUT
    # ==========================================================================
    supermatrix_path = os.path.join(OUTPUT_DIR, "supermatrix.fasta")
    with open(supermatrix_path, "w", encoding="utf-8") as f:
        for sample, sequence in super_alignment.items():
            f.write(f">{sample}\n{sequence}\n")

    partitions_path = os.path.join(OUTPUT_DIR, "partitions.nex")
    with open(partitions_path, "w", encoding="utf-8") as f:
        f.write("#nexus\nbegin sets;\n")
        for part in partitions:
            # Extract charset name (e.g., from 'FAA, 100010 = 1-100', get '100010 = 1-100')
            charset_def = part.split(', ')[1]
            f.write(f"    charset {charset_def};\n")
        f.write("end;\n")

    log_info(f"Supermatrix successfully generated: {supermatrix_path}")
    log_info(f"Total alignment length: {current_position - 1} positions.")
    log_info(f"Nexus partition file saved: {partitions_path}")