#!/usr/bin/env bash
# chmod +x download_NCBI_assemblys.sh

# ==============================================================================
# SCRIPT BEHAVIOR SETTINGS
# ==============================================================================
# Exit immediately if a command exits with a non-zero status (-e).
# Treat unset variables as an error (-u).
# Fail pipeline if any command in a pipe fails (-o pipefail).
set -euo pipefail

# ==============================================================================
# HELPER FUNCTIONS: LOGGING AND DEPENDENCIES
# ==============================================================================

# Prints informative messages to the console with a timestamp.
# Does NOT redirect to a file, allowing the parent wrapper to capture it.
log_info() {
    echo -e "[$(date +'%Y-%m-%d %H:%M:%S')] [INFO] $*"
}

# Prints error messages to the console (stderr) and exits the script.
log_error() {
    echo -e "[$(date +'%Y-%m-%d %H:%M:%S')] [ERROR] $*" >&2
    exit 1
}

# Ensures all necessary external commands are available.
check_dependencies() {
    local tools=("unzip" "busco" "grep" "find" "datasets")
    for tool in "${tools[@]}"; do
        if ! command -v "$tool"; then
            log_error "Required tool '$tool' is not installed or not in PATH."
        fi
    done
}

# ==============================================================================
# CONFIGURATION LOADING & PATH SETUP
# ==============================================================================

CONFIG_FILE="./config.cfg"
if [ ! -f "$CONFIG_FILE" ]; then
    log_error "Configuration file not found: $CONFIG_FILE"
fi

# Load variables from the .cfg file (THREADS, MEMORY, BUSCO_LINEAGE, etc.)
source "$CONFIG_FILE"

# Define the central database path for NCBI assemblies
NCBI_DB_DIR="./db/NCBI_assemblys"
mkdir -p "$NCBI_DB_DIR"

log_info "=================================================="
log_info "Initializing NCBI Assemblies Download & Assessment"
log_info "Target Directory: $NCBI_DB_DIR"
log_info "=================================================="

check_dependencies

# ==============================================================================
# PIPELINE STAGES FUNCTIONS
# ==============================================================================

run_busco_assessment() {
    local input_fasta="$1"
    local busco_out_dir="$2"
    
    # We enforce finding the short_summary to consider it completed
    # Note: BUSCO prefixes the output run folder based on the lineage or run name
    local summary_file_pattern="${busco_out_dir}/run_${BUSCO_LINEAGE}/short_summary.txt"

    if [[ -f "${summary_file_pattern}" || -f "${busco_out_dir}/short_summary.specific.${BUSCO_LINEAGE}.${busco_out_dir##*/}.txt" ]]; then
        log_info "[SKIP] BUSCO evaluation already completed in: ${busco_out_dir}"
    else
        log_info "Running BUSCO assessment for downloaded genome..."
        mkdir -p "${busco_out_dir}"
        
        # We enforce --force (-f) so BUSCO overrides partial directories
        busco -i "${input_fasta}" \
              -o "${busco_out_dir}" \
              -m genome \
              -l "${BUSCO_LINEAGE}" \
              -c "${THREADS}" \
              -f \
              --download_path "${BUSCO_DOWNLOAD_PATH}" >&1
              
        log_info "BUSCO evaluation finished for ${input_fasta}"
    fi
}

ncbi_dataset_get_assembly() {
    local accession="$1"
    
    # Extract organism name from NCBI via datasets summary
    local species_name
    species_name=$(datasets summary genome accession "${accession}" | grep -oP '"organism_name":"[^"]+"' | head -1 | cut -d'"' -f4 || echo "")
    
    if [[ -z "$species_name" ]]; then
        log_info "Could not parse organism name from NCBI. Using fallback ID."
        species_name="Yeast_${accession}"
    fi
    
    # Create a safe folder name replacing spaces and special characters with underscores
    local safe_folder_name=$(echo "$species_name" | tr -s '[:blank:][:punct:]' '_')
    local target_dir="${NCBI_DB_DIR}/${safe_folder_name}_${accession}"

    
    if [[ -d "${target_dir}" || -d "${NCBI_DB_DIR}/*_${accession}" ]]; then
        log_info "[SKIP] Genome data for ${safe_folder_name} (${accession}) already exists."
    else       
        log_info "Creating directory and downloading genome data for: ${species_name} (${accession})"
        mkdir -p "${target_dir}"

        # Download genome fasta strictly
        datasets download genome accession "${accession}" \
            --assembly-source all \
            --include genome \
            --filename "${target_dir}/${accession}_dataset.zip" >&1
            
        log_info "Extracting files for ${accession}..."
        
        # Use subshell to safely navigate and extract
        (
            cd "${target_dir}"
            unzip -q "${accession}_dataset.zip"
            
            # Move the contents out of the nested ncbi_dataset directory safely
            mv ncbi_dataset/data/${accession}/* .
            
            # Clean up the zip file and unnecessary NCBI metadata
            rm -rf ncbi_dataset README.md dataset_catalog.json md5sum.txt "${accession}_dataset.zip"
        )
    fi
    

    # Locate the extracted genomic fasta file securely
    local genomic_fna
    genomic_fna=$(find "${target_dir}" -maxdepth 1 -name "*_genomic.fna" | head -n 1)
    
    if [[ -z "$genomic_fna" ]]; then    
        log_error "Could not find a valid *_genomic.fna file in ${target_dir} after extraction."
    fi
    
    local busco_dir="${target_dir}/BUSCO_results"
    
    run_busco_assessment "${genomic_fna}" "${busco_dir}"
}

# ==============================================================================
# MAIN WORKFLOW EXECUTION
# ==============================================================================

for accession in "${GENOME_LIST[@]}"; do
    log_info "--------------------------------------------------"
    log_info "Processing Assembly Accession: ${accession}"
    
    ncbi_dataset_get_assembly "${accession}"

    log_info "Successfully processed ${accession}"
done

log_info "=================================================="
log_info "All NCBI assembly downloads and BUSCO assessments are complete."
log_info "=================================================="