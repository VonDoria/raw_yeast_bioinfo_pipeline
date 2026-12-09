#!/usr/bin/env bash
# chmod +x tree_builder.sh

# ==============================================================================
# SCRIPT BEHAVIOR SETTINGS
# ==============================================================================
set -euo pipefail

# ==============================================================================
# HELPER FUNCTIONS: LOGGING AND DEPENDENCIES
# ==============================================================================
log_info() {
    echo -e "[$(date +'%Y-%m-%d %H:%M:%S')] [INFO] $*"
}

log_error() {
    echo -e "[$(date +'%Y-%m-%d %H:%M:%S')] [ERROR] $*" >&2
    exit 1
}

check_dependencies() {
    local tools=("mafft" "iqtree" "fastANI" "python" "/usr/bin/time")
    for tool in "${tools[@]}"; do
        if ! command -v "$tool" &> /dev/null; then
            log_error "Required tool '$tool' is not installed or not in PATH."
        fi
    done
}

get_tool_version() {
    local tool="$1"
    case "$tool" in
        ("mafft")    mafft --version 2>&1 | head -n 1 | awk '{print $2}' ;;
        ("iqtree")   iqtree --version 2>&1 | head -n 1 | awk '{print $3}' ;;
        ("fastANI")  fastANI --version 2>&1 | head -n 1 | awk '{print $2}' ;;
        ("python")   python --version 2>&1 | awk '{print $2}' ;;
        (*)          echo "unknown" ;;
    esac
}

# ==============================================================================
# CONFIGURATION LOADING
# ==============================================================================
CONFIG_FILE="./config.cfg"
if [ ! -f "$CONFIG_FILE" ]; then
    log_error "Configuration file not found: $CONFIG_FILE"
fi

source "$CONFIG_FILE"

# ==============================================================================
# FOLDER STRUCTURE SETUP
# ==============================================================================
TREE_DIR="./OUTPUT/${BASENAME}/tree"
DIR_SUPERMATRIX="${TREE_DIR}/supermatrix"
DIR_ALIGNMENTS="${TREE_DIR}/alignments"
DIR_PHYLOGENY="${TREE_DIR}/phylogeny"
DIR_FASTANI="${TREE_DIR}/fastani"
DIR_HEATMAP="${TREE_DIR}/heatmap"

mkdir -p "${DIR_SUPERMATRIX}" "${DIR_ALIGNMENTS}" "${DIR_PHYLOGENY}" "${DIR_FASTANI}" "${DIR_HEATMAP}"

MAP_FILE_GENES="${DIR_SUPERMATRIX}/target_samples_genes.txt"
LIST_FILE_FASTANI="${DIR_FASTANI}/fastani_genomes_list.txt"

# Setup Global Logging system
LOG_FILE="${TREE_DIR}/log_tree_builder_${BASENAME}_$(date +'%Y%m%d_%H%M%S').log"
exec > >(tee -i "$LOG_FILE") 2>&1

log_info "=================================================="
log_info "Initializing Phylogenetic Tree & ANI Pipeline"
log_info "Output Directory: ${TREE_DIR}"
log_info "Full execution log saved to: ${LOG_FILE}"
log_info "=================================================="

# Setup CSV Tracking file for metrics
TRACKING_CSV="${TREE_DIR}/tools_usage_tree_builder_${BASENAME}_$(date +'%Y%m%d_%H%M%S').csv"
if [ ! -f "$TRACKING_CSV" ]; then
    echo "Tool_Name,Version,Parameters,Start_Time,End_Time,Duration_Seconds,Output_Path,Max_RAM_KB,CPU_Percent" > "$TRACKING_CSV"
fi
log_info "Tool performance metrics will be saved to: ${TRACKING_CSV}"

check_dependencies

# ==============================================================================
# CORE WRAPPER: COMMAND EXECUTION & RESOURCE TRACKING
# ==============================================================================
run_and_track() {
    local tool_name="$1"
    local output_path="$2"
    local cmd_string="$3"

    local start_time=$(date +'%Y-%m-%d %H:%M:%S')
    local start_sec=$(date +%s)
    local version=$(get_tool_version "$tool_name")
    
    local time_log=$(mktemp)

    log_info "Starting [${tool_name}] -> Target: $output_path"
    
    if /usr/bin/time -o "$time_log" -v bash -c "$cmd_string"; then
        
        local end_time=$(date +'%Y-%m-%d %H:%M:%S')
        local end_sec=$(date +%s)
        local duration=$((end_sec - start_sec))

        local max_ram=$(grep "Maximum resident set size" "$time_log" | awk '{print $6}')
        local cpu_percent=$(grep "Percent of CPU this job got" "$time_log" | awk '{print $8}')

        local safe_cmd=${cmd_string//\"/\"\"}

        echo "\"${tool_name}\",\"${version}\",\"${safe_cmd}\",\"${start_time}\",\"${end_time}\",\"${duration}s\",\"${output_path}\",\"${max_ram}\",\"${cpu_percent}\"" >> "$TRACKING_CSV"
        
        log_info "Finished [${tool_name}] successfully in ${duration} seconds."
        rm -f "$time_log"
    else
        log_error "Command failed: $cmd_string"
        rm -f "$time_log"
        exit 1
    fi
}

# ==============================================================================
# STAGE 1: UPDATE NCBI ASSEMBLIES
# ==============================================================================
log_info "Step 1: Calling NCBI downloader to ensure reference database is up to date."
bash "${SCRIPTS_DIR}/shell/download_NCBI_assemblys.sh"
log_info "NCBI references updated successfully."

# ==============================================================================
# STAGE 2: PREPARE TARGET SAMPLES MAPPING
# ==============================================================================
log_info "Step 2: Generating key-value mapping for target samples..."
> "${MAP_FILE_GENES}"

for i in "${!TARGET_NAMES[@]}"; do
    name="${TARGET_NAMES[$i]}"
    genes_path="${TARGET_SC_GENES[$i]}"
    
    if [ ! -d "${genes_path}" ]; then
        log_error "Single-copy genes folder not found for ${name}: ${genes_path}"
    fi
    
    echo -e "${name}\t${genes_path}" >> "${MAP_FILE_GENES}"
done
log_info "Target samples mapped: ${#TARGET_NAMES[@]} found."

# ==============================================================================
# STAGE 3: MAP & GROUP GENES (SUPERMATRIX PREP)
# ==============================================================================
JOINED_GENOMES=$(IFS=,; echo "${GENOME_LIST[*]}")
PYTHON_MAPPING_SCRIPT="${SCRIPTS_DIR}/python/mapping_and_group_genes.py"

if [[ -f "${DIR_SUPERMATRIX}/supermatrix.fasta" ]]; then
    log_info "[SKIP] Supermatrix and mapped genes already prepared."
else
    log_info "Step 3: Searching, mapping, and grouping single-copy genes..."
    
    cmd_mapping="python ${PYTHON_MAPPING_SCRIPT} ${REF_ASSEMBLYS_FOLDER} ${MAP_FILE_GENES} ${DIR_SUPERMATRIX} ${SEQ_TYPE} ${MIN_PRESENCE_THRESHOLD} ${JOINED_GENOMES} ${BUSCO_LINEAGE}"
    run_and_track "python" "${DIR_SUPERMATRIX}" "$cmd_mapping"
fi

# ==============================================================================
# STAGE 4: SEQUENCE ALIGNMENT (MAFFT)
# ==============================================================================
UNALIGNED_DIR="${DIR_SUPERMATRIX}/genes_unaligned"
ALIGNED_DIR="${DIR_SUPERMATRIX}/genes_aligned"

if [[ -d "${ALIGNED_DIR}" && -n "$(ls -A "${ALIGNED_DIR}" 2>/dev/null)" ]]; then
    log_info "[SKIP] Sequence alignments already completed."
else
    mkdir -p "${ALIGNED_DIR}"
    log_info "Step 4: Initiating sequence alignments with MAFFT..."
    
    for unaligned_gene_file in "${UNALIGNED_DIR}"/*.fasta; do
        if [ -f "$unaligned_gene_file" ]; then
            gene_id=$(basename "$unaligned_gene_file" .fasta)
            aligned_out="${ALIGNED_DIR}/${gene_id}_aligned.fasta"
            
            if [ ! -f "$aligned_out" ]; then
                cmd_mafft="mafft --auto --thread ${THREADS} ${unaligned_gene_file} > ${aligned_out}"
                run_and_track "mafft" "${aligned_out}" "$cmd_mafft"
            fi
        fi
    done
    log_info "All sequences aligned successfully."
fi

# ==============================================================================
# STAGE 5: BUILD SUPERMATRIX
# ==============================================================================
SUPERMATRIX_FASTA="${DIR_SUPERMATRIX}/supermatrix.fasta"
if [ -f "${SUPERMATRIX_FASTA}" ]; then
    log_info "[SKIP] Supermatrix file already constructed."
else
    log_info "Step 5: Concatenating alignments to build supermatrix..."
    cmd_concat="python ${SCRIPTS_DIR}/python/concatenate_alignments.py ${DIR_SUPERMATRIX} ${SEQ_TYPE}"
    run_and_track "python" "${SUPERMATRIX_FASTA}" "$cmd_concat"
fi

# ==============================================================================
# STAGE 6: PHYLOGENETIC TREE (IQ-TREE)
# ==============================================================================
TREEFILE="${DIR_PHYLOGENY}/${BASENAME}_tree.treefile"
if [ -f "${TREEFILE}" ]; then
    log_info "[SKIP] Phylogenetic tree already inferred."
else
    log_info "Step 6: Starting phylogenetic tree inference with IQ-TREE..."
    
    cmd_iqtree="iqtree -s ${SUPERMATRIX_FASTA} -spp ${DIR_SUPERMATRIX}/partitions.nex -m LG+G -bb 1000 -pre ${DIR_PHYLOGENY}/${BASENAME}_tree -nt ${THREADS}"
    # run_and_track "iqtree" "${TREEFILE}" "$cmd_iqtree"
    
    # log_info "Phylogenetic tree successfully generated: ${TREEFILE}"
    log_info "[SKIP] Phylogenetic tree for run outside of this server."
fi

# ==============================================================================
# STAGE 7: AVERAGE NUCLEOTIDE IDENTITY (FastANI)
# ==============================================================================
FASTANI_OUT="${DIR_FASTANI}/fastani.out"
if [ -f "${FASTANI_OUT}" ]; then
    log_info "[SKIP] FastANI matrix already calculated."
else
    log_info "Step 7: Evaluating Average Nucleotide Identity (FastANI)..."
    
    > "${LIST_FILE_FASTANI}"
    for fasta_path in "${TARGET_FASTAS[@]}"; do
        if [ ! -f "${fasta_path}" ]; then
            log_error "Target FASTA not found: ${fasta_path}"
        fi
        echo "${fasta_path}" >> "${LIST_FILE_FASTANI}"
    done
    
    for accession in "${GENOME_LIST[@]}"; do
        # find "${REF_ASSEMBLYS_FOLDER}" -type f -name "*${accession}*_genomic.fna" >> "${LIST_FILE_FASTANI}" 2>/dev/null || true
        
        clean_acc=$(echo "$accession" | tr -d '\r')
        
        
        found_file=$(find "${REF_ASSEMBLYS_FOLDER}" -type f -name "*${clean_acc}*_genomic.fna" | head -n 1)
        
        if [ -n "$found_file" ]; then
            echo "${found_file}" >> "${LIST_FILE_FASTANI}"
        else
            log_info "[WARNING] NCBI assembly for accession ${clean_acc} could not be found in ${REF_ASSEMBLYS_FOLDER}."
        fi
    done
    
    cmd_fastani="fastANI --ql ${LIST_FILE_FASTANI} --rl ${LIST_FILE_FASTANI} -o ${FASTANI_OUT} -t ${THREADS}"
    run_and_track "fastANI" "${FASTANI_OUT}" "$cmd_fastani"
    
    log_info "Nucleotide identity file available at: ${FASTANI_OUT}"
fi

# ==============================================================================
# STAGE 8: GENERATE HEATMAP
# ==============================================================================
log_info "Step 8: Generating FastANI Heatmap..."

log_info "Activating conda environment for python libraries: python_env"
conda activate python_env

cmd_heatmap="python ${SCRIPTS_DIR}/python/fastani_heatmap.py ${FASTANI_OUT} ${DIR_HEATMAP}"
run_and_track "python" "${DIR_HEATMAP}" "$cmd_heatmap"

log_info "=================================================="
log_info "Tree Builder Pipeline Completed Successfully!"
log_info "=================================================="