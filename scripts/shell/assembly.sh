#!/usr/bin/env bash
# chmod +x assembly.sh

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
    local tools=("fastqc" "fastp" "trimmomatic" "bwa" "samtools" "seqtk" "$SPADES_BIN" "$QUAST_BIN" "busco" "awk" "/usr/bin/time")
    for tool in "${tools[@]}"; do
        if ! command -v "$tool" &> /dev/null; then
            log_error "Required tool '$tool' is not installed or not in PATH."
        fi
    done
}

# Attempts to extract the version of a given tool.
# Since different tools output versions differently (stdout vs stderr),
# this function standardizes the extraction process.
get_tool_version() {
    local tool="$1"
    case "$tool" in
        ("fastqc")       fastqc --version | awk '{print $2}' ;;
        ("fastp")        fastp --version 2>&1 | awk '{print $2}' ;;
        ("trimmomatic")  trimmomatic -version 2>&1 || echo "unknown" ;;
        ("bwa")          bwa 2>&1 | grep "Version" | awk '{print $2}' ;;
        ("samtools")     samtools --version | head -n 1 | awk '{print $2}' ;;
        ("seqtk")        seqtk 2>&1 | grep "Version" | awk '{print $2}' ;;
        ("spades")       $SPADES_BIN --version | awk '{print $4}' ;;
        ("quast")        $QUAST_BIN --version | awk '{print $2}' ;;
        ("busco")        busco --version | awk '{print $2}' ;;
        ("bwa+samtools") echo "N/A" ;;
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

if [ ! -d "$ASSEMBLY_BASE_DIR" ]; then
    log_info "Creating output directory at: $ASSEMBLY_BASE_DIR"
    mkdir -p "${ASSEMBLY_BASE_DIR}"
else
    log_info "Output directory already exists at: $ASSEMBLY_BASE_DIR"
fi

# Setup Global Logging system:
# This command captures EVERYTHING printed to stdout and stderr from this point
# forward. It pipes it to 'tee', which prints it to the terminal AND saves it
# to our specified .log file simultaneously.
LOG_FILE="${ASSEMBLY_BASE_DIR}/log_${BASENAME}_$(date +'%Y%m%d_%H%M%S').log"
exec > >(tee -i "$LOG_FILE") 2>&1

log_info "=================================================="
log_info "Initializing Genome Assembly Pipeline"
log_info "Full execution log is being saved to: $LOG_FILE"
log_info "=================================================="

# Setup CSV Tracking file for metrics
TRACKING_CSV="${ASSEMBLY_BASE_DIR}/tools_usage_${BASENAME}_$(date +'%Y%m%d_%H%M%S').csv"
# Write the CSV Header
echo "Tool_Name,Version,Parameters,Start_Time,End_Time,Duration_Seconds,Output_Path,Max_RAM_KB,CPU_Percent" > "$TRACKING_CSV"
log_info "Tool performance metrics will be saved to: $TRACKING_CSV"

check_dependencies

# ==============================================================================
# CORE WRAPPER: COMMAND EXECUTION & RESOURCE TRACKING
# ==============================================================================
# This function wraps all heavy commands. It measures how long they take,
# tracks their RAM/CPU usage using GNU time, and logs the details to the CSV.
run_and_track() {
    local tool_name="$1"
    local output_path="$2"
    local cmd_string="$3"

    local start_time=$(date +'%Y-%m-%d %H:%M:%S')
    local start_sec=$(date +%s)
    local version=$(get_tool_version "$tool_name")
    
    # Temporary file to store the GNU 'time' output securely
    local time_log=$(mktemp)

    log_info "Starting [${tool_name}] -> Generating: $output_path"
    
    # We use 'bash -c' to properly handle pipes (e.g., bwa | samtools) 
    # without breaking the bash syntax natively.
    if /usr/bin/time -o "$time_log" -v bash -c "$cmd_string"; then
        
        local end_time=$(date +'%Y-%m-%d %H:%M:%S')
        local end_sec=$(date +%s)
        local duration=$((end_sec - start_sec))

        # Extract metrics parsing the verbose output from GNU 'time'
        local max_ram=$(grep "Maximum resident set size" "$time_log" | awk '{print $6}')
        local cpu_percent=$(grep "Percent of CPU this job got" "$time_log" | awk '{print $8}')

        # Escape double quotes inside parameters to avoid breaking the CSV format
        local safe_cmd=${cmd_string//\"/\"\"}

        # Append execution record to the CSV file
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
# PIPELINE STAGES FUNCTIONS
# ==============================================================================

run_fastqc() {
    local input_r1="$1"
    local input_r2="$2"
    local outdir="$3"

    local base_r1=$(basename "${input_r1}" | sed -E 's/\.fastq(\.gz)?$//')
    local base_r2=$(basename "${input_r2}" | sed -E 's/\.fastq(\.gz)?$//')

    if [[ -f "${outdir}/${base_r1}_fastqc.html" && -f "${outdir}/${base_r2}_fastqc.html" ]]; then
        log_info "[SKIP] FastQC for ${input_r1} already executed."
        return 0
    fi
    
    mkdir -p "$outdir"
    local cmd="fastqc --extract --threads ${THREADS} --outdir ${outdir} ${input_r1} ${input_r2}"
    run_and_track "fastqc" "${outdir}" "$cmd"
}

run_fastp() {
    local input_r1="$1"
    local input_r2="$2"
    local outdir="${ASSEMBLY_BASE_DIR}/fastp_results"
    
    FASTP_R1="${outdir}/${BASENAME}_fastp_R1.fastq.gz"
    FASTP_R2="${outdir}/${BASENAME}_fastp_R2.fastq.gz"

    if [[ -f "${FASTP_R1}" ]]; then
        log_info "[SKIP] Fastp for ${BASENAME} already executed."
        return 0
    fi

    mkdir -p "$outdir"
    local cmd="fastp -i ${input_r1} -I ${input_r2} -o ${FASTP_R1} -O ${FASTP_R2} --thread ${THREADS} --html ${outdir}/${BASENAME}_fastp.html --json ${outdir}/${BASENAME}_fastp.json"
    run_and_track "fastp" "${outdir}" "$cmd"
}

run_trimmomatic() {
    local input_r1="$1"
    local input_r2="$2"
    local outdir="${ASSEMBLY_BASE_DIR}/trimmomatic_results"

    TRIM_R1="${outdir}/${BASENAME}_trim_R1_paired.fastq.gz"
    TRIM_R2="${outdir}/${BASENAME}_trim_R2_paired.fastq.gz"

    if [[ -f "${TRIM_R1}" ]]; then
        log_info "[SKIP] Trimmomatic for ${BASENAME} already executed."
        return 0
    fi

    mkdir -p "$outdir"
    local cmd="trimmomatic -Xmx8g PE -threads ${THREADS} ${input_r1} ${input_r2} ${TRIM_R1} ${outdir}/${BASENAME}_trim_R1_unpaired.fastq.gz ${TRIM_R2} ${outdir}/${BASENAME}_trim_R2_unpaired.fastq.gz ILLUMINACLIP:${TRIMMOMATIC_ADAPTERS}:2:30:10:2:keepBothReads LEADING:3 TRAILING:3 MINLEN:36"
    run_and_track "trimmomatic" "${TRIM_R1}" "$cmd"
}

refine_contigs() {
    local input_r1="$1"
    local input_r2="$2"
    local spades_out="$3"

    local contigs="${spades_out}/contigs.fasta"
    local clean_contigs="${spades_out}/clean_contigs.fasta"
    local clean_bam="${spades_out}/clean_assemble_mapping.bam"
    local clean_report="${spades_out}/clean_assemble_coverage.txt"

    # 1. Filter out short contigs
    if [[ ! -f "${clean_contigs}" ]]; then
        local cmd_seqtk="seqtk seq -L ${CONTIG_MIN_LENGTH} ${contigs} > ${clean_contigs}"
        run_and_track "seqtk" "${clean_contigs}" "$cmd_seqtk"
    fi

    # 2. Map reads back to contigs to assess coverage
    if [[ -f "${clean_report}" ]]; then
        log_info "[SKIP] Mapping and coverage for ${spades_out} already completed."
    else
        # Index contigs
        run_and_track "bwa" "${clean_contigs}.bwt" "bwa index ${clean_contigs}"
        
        # BWA Pipe to Samtools (Mapping, Viewing as BAM, Sorting)
        local cmd_pipe="bwa mem -t ${THREADS} ${clean_contigs} ${input_r1} ${input_r2} | samtools view -@ ${THREADS} -b - | samtools sort -@ ${THREADS} -o ${clean_bam} -"
        run_and_track "bwa+samtools" "${clean_bam}" "$cmd_pipe"
        
        # Index BAM and calculate coverage
        run_and_track "samtools" "${clean_bam}.bai" "samtools index ${clean_bam}"
        run_and_track "samtools" "${clean_report}" "samtools coverage ${clean_bam} > ${clean_report}"
    fi
}

run_assembly_and_eval() {
    local input_r1="$1"
    local input_r2="$2"
    local out_prefix="$3"
    local params="$4"

    local spades_out="${ASSEMBLY_BASE_DIR}/SPAdes_results/${out_prefix}"
    local quast_out="${ASSEMBLY_BASE_DIR}/quast_results/${out_prefix}"

    # SPAdes Assembly
    if [[ -f "${spades_out}/contigs.fasta" ]]; then
        log_info "[SKIP] SPAdes assembly in ${spades_out} already completed."
    else
        mkdir -p "${spades_out}"
        local cmd_spades="$SPADES_BIN -1 ${input_r1} -2 ${input_r2} -o ${spades_out} -m ${MEMORY} -t ${THREADS} ${params}"
        run_and_track "spades" "${spades_out}" "$cmd_spades"
    fi
    
    # Filter and Map
    refine_contigs "${input_r1}" "${input_r2}" "${spades_out}"
    
    # QUAST Evaluation
    if [[ -f "${quast_out}/report.txt" ]]; then
        log_info "[SKIP] QUAST evaluation in ${quast_out} already completed."
    else
        mkdir -p "${quast_out}"
        local cmd_quast="$QUAST_BIN ${spades_out}/clean_contigs.fasta -o ${quast_out} -t ${THREADS}"
        run_and_track "quast" "${quast_out}" "$cmd_quast"
    fi
}

run_busco_assembly() {
    local input_fasta="$1"
    local busco_out="$2"
    local lineage="$3"

    if [[ -d "${busco_out}" && $(find "${busco_out}" -name "short_summary.*.txt" | wc -l) -gt 0 ]]; then
        log_info "[SKIP] BUSCO evaluation in ${busco_out} already completed."
    else
        # We enforce --force (-f) so BUSCO overrides the directory if it partially exists
        local cmd_busco="busco -i ${input_fasta} -o ${busco_out} -m genome -l ${lineage} -c ${THREADS} -f --download_path ${BUSCO_DOWNLOAD_PATH}"
        run_and_track "busco" "${busco_out}" "$cmd_busco"
    fi
}

get_busco_completeness() {
    local busco_dir="$1"
    local summary_file

    summary_file=$(find "${busco_dir}" -name "short_summary.*.txt" 2>/dev/null | head -n 1)

    if [[ -f "${summary_file}" ]]; then
        local c_val
        c_val=$(grep -o "C:[0-9.]*%" "${summary_file}" | head -n 1 | sed 's/C://;s/%//')
        echo "${c_val:-0}"
    else
        echo "0"
    fi
}

# ==============================================================================
# MAIN WORKFLOW EXECUTION
# ==============================================================================

log_info "Step 1: Quality Control & Trimming"
run_fastqc "${R1_DIR}" "${R2_DIR}" "${ASSEMBLY_BASE_DIR}/fastqc_results/raw_reads"

run_fastp "${R1_DIR}" "${R2_DIR}"
run_trimmomatic "${R1_DIR}" "${R2_DIR}"

log_info "Step 2: Post-Processing Quality Control"
run_fastqc "${FASTP_R1}" "${FASTP_R2}" "${ASSEMBLY_BASE_DIR}/fastqc_results/fastp_reads"
run_fastqc "${TRIM_R1}" "${TRIM_R2}" "${ASSEMBLY_BASE_DIR}/fastqc_results/trimmomatic_reads"

log_info "Step 3: Iterative Assembly & BUSCO Evaluation (Early Stopping Algorithm)"

# Dictionary-like mapping for read paths
declare -A READ_R1
declare -A READ_R2
READ_R1["raw"]="${R1_DIR}"          && READ_R2["raw"]="${R2_DIR}"
READ_R1["fastp"]="${FASTP_R1}"      && READ_R2["fastp"]="${FASTP_R2}"
READ_R1["trim"]="${TRIM_R1}"        && READ_R2["trim"]="${TRIM_R2}"

# Iterate over scenarios testing for success threshold
for scenario in "${SCENARIOS[@]}"; do
    IFS='|' read -r out_prefix read_type params <<< "${scenario}"
    
    echo "--------------------------------------------------"
    log_info "Evaluating Experimental Scenario: ${out_prefix}"
    echo "--------------------------------------------------"

    # 1. Assemble and Generate Metrics
    run_assembly_and_eval "${READ_R1[$read_type]}" "${READ_R2[$read_type]}" "${out_prefix}" "${params}"

    # 2. Run BUSCO Lineage Check
    clean_fasta="${ASSEMBLY_BASE_DIR}/SPAdes_results/${out_prefix}/clean_contigs.fasta"
    busco_dir="${ASSEMBLY_BASE_DIR}/BUSCO_results/${out_prefix}"
    run_busco_assembly "${clean_fasta}" "${busco_dir}" "${BUSCO_LINEAGE}"

    # 3. Assess Completeness against Threshold
    c_score=$(get_busco_completeness "${busco_dir}")
    log_info "Scenario '${out_prefix}' BUSCO Completeness (C): ${c_score}%"

    is_above_threshold=$(awk -v c="$c_score" -v t="$BUSCO_THRESHOLD" 'BEGIN {print (c >= t) ? 1 : 0}')

    if [[ "$is_above_threshold" -eq 1 ]]; then
        log_info "SUCCESS: BUSCO completeness (${c_score}%) met or exceeded threshold (${BUSCO_THRESHOLD}%)."
        log_info "Early stopping triggered. Best assembly found in: ${out_prefix}"
        log_info "=================================================="
        exit 0
    else
        log_info "BUSCO completeness (${c_score}%) is below threshold (${BUSCO_THRESHOLD}%). Moving to next scenario."
    fi
done

log_info "=================================================="
log_info "Pipeline finished all scenarios. No single assembly reached the threshold of ${BUSCO_THRESHOLD}%."
log_info "=================================================="