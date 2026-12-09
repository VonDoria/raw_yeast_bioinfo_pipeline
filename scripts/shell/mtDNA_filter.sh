#!/usr/bin/env bash
# chmod +x mtDNA_filter.sh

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
log_info() {
    echo -e "[$(date +'%Y-%m-%d %H:%M:%S')] [INFO] $*"
}

# Prints error messages to the console (stderr) and exits the script.
log_error() {
    echo -e "[$(date +'%Y-%m-%d %H:%M:%S')] [ERROR] $*" >&2
    exit 1
}

# Ensures all necessary commands are available in the system before starting.
check_dependencies() {
    local tools=("blastn" "seqtk" "python" "perl" "awk" "/usr/bin/time")
    for tool in "${tools[@]}"; do
        if ! command -v "$tool" &> /dev/null; then
            log_error "Required tool '$tool' is not installed or not in PATH."
        fi
    done
}

# Attempts to extract the version of a given tool.
get_tool_version() {
    local tool="$1"
    case "$tool" in
        ("blastn")       blastn -version | head -n 1 | awk '{print $2}' ;;
        ("seqtk")        seqtk 2>&1 | grep "Version" | awk '{print $2}' ;;
        ("python")       python --version 2>&1 | awk '{print $2}' ;;
        ("perl")         perl -e 'print $^V;' | sed 's/v//' ;;
        ("awk+seqtk")    echo "N/A" ;;
        (*)              echo "unknown" ;;
    esac
}

# ==============================================================================
# CONFIGURATION LOADING & GLOBAL LOGGING SETUP
# ==============================================================================

CONFIG_FILE="./config.cfg"
if [ ! -f "$CONFIG_FILE" ]; then
    log_error "Configuration file not found: $CONFIG_FILE"
fi

# Load variables from the .cfg file
source "$CONFIG_FILE"

# Define Paths based on the strict pipeline structure
ASSEMBLY_BASE_DIR="./OUTPUT/${BASENAME}/assembly"
MT_DIR="./OUTPUT/${BASENAME}/mtAssembly"
MT_CONTIGS_DIR="${MT_DIR}/mito_contig"
MT_RESULTS_DIR="${MT_DIR}/results"

mkdir -p "${MT_CONTIGS_DIR}" "${MT_RESULTS_DIR}"

# Setup Global Logging system
LOG_FILE="${MT_DIR}/log_mtDNA_filter_${BASENAME}_$(date +'%Y%m%d_%H%M%S').log"
exec > >(tee -i "$LOG_FILE") 2>&1

log_info "=================================================="
log_info "Initializing Mitochondrial DNA Filtering Pipeline"
log_info "Full execution log is being saved to: $LOG_FILE"
log_info "=================================================="

# Setup CSV Tracking file for metrics
TRACKING_CSV="${MT_DIR}/tools_usage_mtDNA_filter_${BASENAME}_$(date +'%Y%m%d_%H%M%S').csv"
if [ ! -f "$TRACKING_CSV" ]; then
    echo "Tool_Name,Version,Parameters,Start_Time,End_Time,Duration_Seconds,Output_Path,Max_RAM_KB,CPU_Percent" > "$TRACKING_CSV"
fi
log_info "Tool performance metrics will be saved to: $TRACKING_CSV"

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
# HELPER: FIND BEST ASSEMBLY
# ==============================================================================
find_best_assembly() {
    local found_path=""
    # Iterate through scenarios to find the first one that produced a clean assembly
    for scenario in "${SCENARIOS[@]}"; do
        IFS='|' read -r out_prefix read_type params <<< "${scenario}"
        
        # Searching inside the structured assembly directory
        local candidate="${ASSEMBLY_BASE_DIR}/SPAdes_results/${out_prefix}/clean_contigs.fasta"
        
        # Fallback in case assembly module wrote directly to OUTPUT_DIR
        local fallback="./OUTPUT/${BASENAME}/SPAdes_results/${out_prefix}/clean_contigs.fasta"

        if [[ -f "$candidate" ]]; then
            found_path="$candidate"
            break
        elif [[ -f "$fallback" ]]; then
            found_path="$fallback"
            break
        fi
    done

    if [[ -z "$found_path" ]]; then
        log_error "Could not find any 'clean_contigs.fasta' in SPAdes results. Ensure assembly.sh completed successfully."
    fi
    echo "$found_path"
}

# ==============================================================================
# PIPELINE STAGES FUNCTIONS
# ==============================================================================

prepare_assembly() {
    ASSEMBLY_ORIGINAL_PATH=$(find_best_assembly)
    ASSEMBLY_NAME="$(basename "$(dirname "${ASSEMBLY_ORIGINAL_PATH}")")"
    
    ASSEMBLY_PATH="${MT_CONTIGS_DIR}/${ASSEMBLY_NAME}.fasta"
    ASSEMBLY_RESULTS_PREFIX="${MT_RESULTS_DIR}/${ASSEMBLY_NAME}"

    if [[ -f "${ASSEMBLY_PATH}" ]]; then
        log_info "[SKIP] Assembly file already loaded and formatted in local directory."
    else
        log_info "Loading best assembly from: ${ASSEMBLY_ORIGINAL_PATH}"
        cp "${ASSEMBLY_ORIGINAL_PATH}" "${ASSEMBLY_PATH}"
        
        local cmd_python="python ${SCRIPTS_DIR}/python/fixContigs.1.py ${ASSEMBLY_PATH}"
        run_and_track "python" "${ASSEMBLY_PATH}" "$cmd_python"
    fi
}

run_mt_feature_query_blast() {
    local query_db="${DB_MITO_DIR}/select_mito_core_cds.fasta"
    local blast_out="${ASSEMBLY_RESULTS_PREFIX}.blast_1.mt_feature_query.tab"
    local filtered_out="${ASSEMBLY_RESULTS_PREFIX}.blast_1.mt_feature_query.cov_filtered.tab"
    local summary_out="${ASSEMBLY_RESULTS_PREFIX}.blast_1.mt_feature_query.cov_filtered.results_summary.txt"

    # Step 1: Blast 1
    if [[ -f "${blast_out}" ]]; then
        log_info "[SKIP] Mt Feature Query Blast (Blast 1) already executed."
    else
        local cmd_blast="blastn -query ${query_db} -subject ${ASSEMBLY_PATH} -outfmt '6 qseqid sseqid qcovs pident evalue score qstart qend sstart send' -out ${blast_out} -evalue 0.001 -word_size 16 -dust yes"
        run_and_track "blastn" "${blast_out}" "$cmd_blast"
    fi

    # Step 2: Coverage Filtering
    if [[ -f "${filtered_out}" ]]; then
        log_info "[SKIP] Blast 1 coverage filtering already completed."
    else
        local cmd_filter="python ${SCRIPTS_DIR}/python/find_mito_contigs.5.py ${blast_out} 70"
        run_and_track "python" "${filtered_out}" "$cmd_filter"
    fi

    # Step 3: Summarize
    if [[ -f "${summary_out}" ]]; then
        log_info "[SKIP] Blast 1 summarization already completed."
    else
        local cmd_summary="python ${SCRIPTS_DIR}/python/summarizeMtBlast.1.2.py ${ASSEMBLY_PATH} ${filtered_out}"
        run_and_track "python" "${summary_out}" "$cmd_summary"
    fi
}

run_contig_query_blast() {
    local query_db="${DB_MITO_DIR}/select_sources.fasta"
    local blast_out="${ASSEMBLY_RESULTS_PREFIX}.blast_2.contig_query.tab"
    local filtered_out="${ASSEMBLY_RESULTS_PREFIX}.blast_2.contig_query.cov_filtered.tab"
    local summary_out="${ASSEMBLY_RESULTS_PREFIX}.blast_2.contig_query.cov_filtered.results_summary.txt"

    # Step 1: Blast 2
    if [[ -f "${blast_out}" ]]; then
        log_info "[SKIP] Contig Query Blast (Blast 2) already executed."
    else
        local cmd_blast="blastn -query ${ASSEMBLY_PATH} -subject ${query_db} -outfmt '6 qseqid sseqid qcovs pident evalue score qstart qend sstart send' -out ${blast_out} -evalue 0.001 -word_size 16 -dust yes"
        run_and_track "blastn" "${blast_out}" "$cmd_blast"
    fi

    # Step 2: Coverage Filtering
    if [[ -f "${filtered_out}" ]]; then
        log_info "[SKIP] Blast 2 coverage filtering already completed."
    else
        local cmd_filter="python ${SCRIPTS_DIR}/python/find_mito_contigs.5.py ${blast_out} 25"
        run_and_track "python" "${filtered_out}" "$cmd_filter"
    fi

    # Step 3: Summarize
    if [[ -f "${summary_out}" ]]; then
        log_info "[SKIP] Blast 2 summarization already completed."
    else
        local cmd_summary="python ${SCRIPTS_DIR}/python/summarizeMtBlast.2.2.py ${ASSEMBLY_PATH} ${filtered_out}"
        run_and_track "python" "${summary_out}" "$cmd_summary"
    fi
}

extract_mito_contigs() {
    local summary_1="${ASSEMBLY_RESULTS_PREFIX}.blast_1.mt_feature_query.cov_filtered.results_summary.txt"
    local summary_2="${ASSEMBLY_RESULTS_PREFIX}.blast_2.contig_query.cov_filtered.results_summary.txt"
    local id_list="${MT_RESULTS_DIR}/mito_contigs_id_list.txt"
    local output_fasta="${MT_CONTIGS_DIR}/found_mito_contig.fasta"

    if [[ -f "${output_fasta}" ]]; then
        log_info "[SKIP] Mitochondrial contigs extraction already executed."
    else
        log_info "Generating mitochondrial contig list and extracting sequences."
        # Using bash -c inside run_and_track to parse awk and pipes without breaking variables
        local cmd_extract="awk 'NR > 1 {print \$1}' ${summary_1} ${summary_2} | sort | uniq > ${id_list} && seqtk subseq ${ASSEMBLY_PATH} ${id_list} > ${output_fasta}"
        
        run_and_track "awk+seqtk" "${output_fasta}" "$cmd_extract"
    fi
}

run_novoplasty() {
    local novoplasty_dir="${MT_RESULTS_DIR}/NOVOPlasty_results"
    local template_config="${SCRIPTS_DIR}/perl/config.txt"
    local run_config="${novoplasty_dir}/config_run.txt"
    local seed_file="${MT_CONTIGS_DIR}/found_mito_contig.fasta"

    if [[ -d "${novoplasty_dir}" && -n "$(ls -A ${novoplasty_dir} 2>/dev/null)" ]]; then
        log_info "[SKIP] NOVOPlasty assembly execution already completed in: ${novoplasty_dir}"
    else
        log_info "Generating dynamic configuration file for NOVOPlasty execution."
        
        mkdir -p "${novoplasty_dir}"

        local abs_seed=$(readlink -f "${seed_file}")
        local abs_r1=$(readlink -f "${R1_DIR}")
        local abs_r2=$(readlink -f "${R2_DIR}")
        local abs_outdir=$(readlink -f "${novoplasty_dir}")
        local abs_scripts=$(readlink -f "${SCRIPTS_DIR}")
        local abs_run_config="${abs_outdir}/config_run.txt"

        # Update and generate the config file via Python generator script
        python "${SCRIPTS_DIR}/python/generate_novoplasty_config.py" \
            "${template_config}" \
            "${run_config}" \
            "Project name=${BASENAME}_mito" \
            "Seed Input=${abs_seed}" \
            "Max memory=${MEMORY}" \
            "Read Length=151" \
            "Insert size=300" \
            "Forward reads=${abs_r1}" \
            "Reverse reads=${abs_r2}" \
            "Output path=${abs_outdir}/"

        log_info "Starting NOVOPlasty mitochondrial organelle assembly..."
        
        local cmd_novoplasty="perl ${abs_scripts}/perl/NOVOPlasty.pl -c ${abs_run_config}"
        run_and_track "perl" "${novoplasty_dir}" "$cmd_novoplasty"
    fi
}

# ==============================================================================
# MAIN WORKFLOW EXECUTION
# ==============================================================================

log_info "Step 1: Assembly Setup and Formatting"
prepare_assembly

log_info "Step 2: Mt Feature Query (Blast 1)"
run_mt_feature_query_blast

log_info "Step 3: Contig Query (Blast 2)"
run_contig_query_blast

log_info "Step 4: Mitochondrial Contig Extraction"
extract_mito_contigs

log_info "Step 5: Mitochondrial Genome Assembly (NOVOPlasty)"
run_novoplasty

log_info "=================================================="
log_info "Mitochondrial DNA filtering and assembly complete."
log_info "=================================================="