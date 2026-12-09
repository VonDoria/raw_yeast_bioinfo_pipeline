import os
import sys
import glob
import csv
from collections import defaultdict
from datetime import datetime

# ==============================================================================
# ARGUMENTS AND LOGGING
# ==============================================================================
REF_ASSEMBLYS_FOLDER = sys.argv[1]
MAP_FILE_GENES = sys.argv[2]
OUTPUT_DIR = sys.argv[3]
SEQ_TYPE = sys.argv[4]
MIN_PRESENCE_THRESHOLD = float(sys.argv[5])
TARGET_NCBI_GENOMES = sys.argv[6].split(",") if len(sys.argv) > 6 else []
BUSCO_LINEAGE = sys.argv[7] if len(sys.argv) > 7 else "saccharomycetes_odb12"

def log_info(msg):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{timestamp}] [INFO] {msg}", flush=True)

def log_error(msg):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{timestamp}] [ERROR] {msg}", file=sys.stderr, flush=True)
    sys.exit(1)

# ==============================================================================
# FUNCTIONS
# ==============================================================================
def generate_assemblys_dict():
    """Reads target samples from the mapping file and NCBI references from the DB."""
    assemblys_dict = {}
    
    # 1. Load target samples from the TSV mapping file
    if os.path.exists(MAP_FILE_GENES):
        with open(MAP_FILE_GENES, 'r', encoding='utf-8') as f:
            for line in f:
                if line.strip():
                    parts = line.strip().split('\t')
                    if len(parts) == 2:
                        sample_name, sc_genes_path = parts
                        assemblys_dict[sample_name] = sc_genes_path
    else:
        log_error(f"Target mapping file not found: {MAP_FILE_GENES}")

    # 2. Load reference assemblies from the NCBI folder
    if os.path.exists(REF_ASSEMBLYS_FOLDER):
        for item in os.listdir(REF_ASSEMBLYS_FOLDER):

            if TARGET_NCBI_GENOMES and not any(accession in item for accession in TARGET_NCBI_GENOMES):
                continue
            
            full_path = os.path.join(REF_ASSEMBLYS_FOLDER, item)
            
            if os.path.isdir(full_path):
                # Standard BUSCO output structure
                target_folder = os.path.join(
                    full_path, 
                    "BUSCO_results", 
                    f"run_{BUSCO_LINEAGE}", 
                    "busco_sequences", 
                    "single_copy_busco_sequences"
                )
                assemblys_dict[item] = target_folder
    else:
        log_info(f"Reference folder '{REF_ASSEMBLYS_FOLDER}' not found or empty.")

    log_info(f"Total samples registered for analysis: {len(assemblys_dict)}")
    return assemblys_dict

def mapping_single_copy_genes(assemblys_dict):    
    """Maps all single copy genes found across all registered samples."""
    genes_by_sample = defaultdict(dict)
    all_keys_genes = set()

    for sample, sc_genes_folder in assemblys_dict.items():
        search_path = os.path.join(sc_genes_folder, f"*.{SEQ_TYPE}")
        genes_file = glob.glob(search_path)
        
        if not genes_file:
            log_info(f"[WARNING] No '{SEQ_TYPE}' files found in {sc_genes_folder}")
            continue

        for file_path in genes_file:
            gene_id = os.path.basename(file_path).split(f".{SEQ_TYPE}")[0]
            genes_by_sample[sample][gene_id] = file_path
            all_keys_genes.add(gene_id)

        log_info(f"Sample '{sample}': {len(genes_file)} genes found.")

    # Create Gene Presence CSV
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    csv_path = os.path.join(OUTPUT_DIR, "gene_presence_matriz.csv")
    
    genes_list = sorted(list(all_keys_genes))
    
    with open(csv_path, mode="w", newline="", encoding="utf-8") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(["Sample"] + genes_list)
        
        for sample in assemblys_dict.keys():
            row = [sample]
            for gene in genes_list:
                valor = 1 if gene in genes_by_sample[sample] else 0
                row.append(valor)
            writer.writerow(row)

    log_info(f"Presence matrix generated successfully at: {csv_path}")
    return genes_by_sample, all_keys_genes

def filter_common_genes(genes_by_sample, all_genes, assemblys_dict):
    """Filters orthologs that meet the minimum presence threshold across samples."""
    num_total_sample = len(assemblys_dict)
    common_genes = []

    if num_total_sample == 0:
        return common_genes

    for gene_id in all_genes:
        presence = sum(1 for sample in assemblys_dict if gene_id in genes_by_sample[sample])
        presence_tax = presence / num_total_sample

        if presence_tax >= MIN_PRESENCE_THRESHOLD:
            common_genes.append(gene_id)

    log_info(f"Ortholog filtering complete:")
    log_info(f"-> Total genes analyzed: {len(all_genes)}")
    log_info(f"-> Retained genes (>= {MIN_PRESENCE_THRESHOLD*100}% presence): {len(common_genes)}")
    
    return common_genes

def group_sequences(genes_by_sample, common_genes, assemblys_dict):
    """Groups unaligned sequences into individual FASTA files per gene. Skips existing ones."""
    unaligned_folder = os.path.join(OUTPUT_DIR, "genes_unaligned")
    os.makedirs(unaligned_folder, exist_ok=True)

    log_info("Creating unaligned FASTA files for MAFFT...")
    
    skipped_count = 0
    processed_count = 0

    for gene_id in common_genes:
        out_fasta = os.path.join(unaligned_folder, f"{gene_id}.fasta")

        # Idempotency check: Skip if file already exists
        if os.path.exists(out_fasta):
            skipped_count += 1
            continue

        with open(out_fasta, "w", encoding="utf-8") as f_out:
            for sample in assemblys_dict.keys():
                if gene_id in genes_by_sample.get(sample, {}):
                    gene_path = genes_by_sample[sample][gene_id]
                    
                    with open(gene_path, "r") as f_in:
                        lines = f_in.readlines()
                        seq = "".join(l.strip() for l in lines if not l.startswith(">"))
                        f_out.write(f">{sample}\n{seq}\n")
        
        processed_count += 1

    log_info(f"Grouping finished! Processed: {processed_count} | Skipped (already exist): {skipped_count}")

# ==============================================================================
# MAIN PIPELINE
# ==============================================================================
if __name__ == "__main__":
    assemblys_dict = generate_assemblys_dict()

    if not assemblys_dict:
        log_error("No samples found in the specified directories.")
        
    genes_by_sample, all_genes = mapping_single_copy_genes(assemblys_dict)

    common_genes = filter_common_genes(genes_by_sample, all_genes, assemblys_dict)

    if not common_genes:
        log_error("No shared genes reached the minimum presence threshold.")
        
    group_sequences(genes_by_sample, common_genes, assemblys_dict)