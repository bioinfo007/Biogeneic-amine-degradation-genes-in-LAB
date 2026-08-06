#!/bin/bash
set -euo pipefail  # Exit on error, undefined variable, and pipe failures

#######################################
# CONFIGURATION
#######################################

# Program paths
OPTROOT="./OptRoot.linux"
RANGER="./Ranger-DTL.linux"
AGGREGATE="./AggregateRanger.linux"

# Settings
REPLICATES=100
PARALLEL_JOBS=4  # Number of parallel Ranger jobs (adjust based on your CPU)

# Cost combinations: "D T L"
declare -a COSTS=(
    "2 3 1"
    "1 3 1"
    "2 4 1"
    "2 3 2"
    "3 4 1"
)

#######################################
# COMMAND-LINE ARGUMENTS
#######################################
# Usage: ./run_ranger_pipeline.sh <gene_prefix> <species_tree> <gene_tree>
#   gene_prefix   Used to name outputs, e.g. "cpd" -> cpd_rooted_tree_231.nk,
#                 cpd_aggregated_D2_T3_L1.txt (matches your manual naming convention).
#   species_tree  Path to the rooted species tree file.
#   gene_tree     Path to the gene tree file.

usage() {
    echo "Usage: $0 <gene_prefix> <species_tree> <gene_tree>"
    echo ""
    echo "  gene_prefix   Required. e.g. 'cpd' or 'patA'. Used to name output files:"
    echo "                  <gene_prefix>_rooted_tree_<DTL>.nk"
    echo "                  <gene_prefix>_aggregated_D<D>_T<T>_L<L>.txt"
    echo "  species_tree  Required. Path to rooted species tree file."
    echo "  gene_tree     Required. Path to gene tree file."
    echo ""
    echo "Example: $0 cpd specie_rooted_tree.txt cpd_iqtree.newick"
    echo "Example: $0 patA specie_rooted_tree.txt patA_iqtree.newick"
}

if [ $# -lt 3 ]; then
    echo "Error: gene_prefix, species_tree, and gene_tree are all required." >&2
    usage
    exit 1
fi

GENE_PREFIX="$1"
SPECIES_TREE="$2"
GENE_TREE="$3"

#######################################
# COLOR CODES FOR OUTPUT
#######################################

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

#######################################
# LOGGING FUNCTIONS
#######################################

log_info() {
    echo -e "${BLUE}[INFO]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1" >&2
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $(date '+%Y-%m-%d %H:%M:%S') - $1" >&2
}

#######################################
# VALIDATION FUNCTIONS
#######################################

validate_newick() {
    local file=$1
    local name=$2

    if [ ! -f "$file" ]; then
        log_error "File not found: $file"
        return 1
    fi

    if [ ! -s "$file" ]; then
        log_error "File is empty: $file"
        return 1
    fi

    if ! grep -q "(" "$file" || ! grep -q ";" "$file"; then
        log_warning "$name may not be in valid Newick format (missing parentheses or semicolon)"
    fi

    local open_paren=$(grep -o "(" "$file" | wc -l)
    local close_paren=$(grep -o ")" "$file" | wc -l)

    if [ "$open_paren" -ne "$close_paren" ]; then
        log_error "$name has unbalanced parentheses (open: $open_paren, close: $close_paren)"
        return 1
    fi

    return 0
}

validate_executable() {
    local prog=$1
    local name=$2

    if [ ! -f "$prog" ]; then
        log_error "Program not found: $prog"
        return 1
    fi

    if [ ! -x "$prog" ]; then
        log_warning "Making $name executable: $prog"
        chmod +x "$prog"
    fi

    return 0
}

#######################################
# TREE CLEANING FUNCTIONS
#######################################

extract_tree_from_optroot() {
    local input_file=$1
    local output_file=$2

    # Extract the first line that starts with '(' and ends with ';'
    grep -m 1 "^(" "$input_file" | grep ";$" > "$output_file"

    if [ ! -s "$output_file" ]; then
        grep "(" "$input_file" | grep ";" | head -1 > "$output_file"
    fi

    if [ -s "$output_file" ]; then
        if ! grep -q ";$" "$output_file"; then
            sed -i 's/$/;/' "$output_file"
        fi
        return 0
    else
        return 1
    fi
}

clean_tree_file() {
    local input_file=$1
    local output_file=$2

    tr -d '\n\r' < "$input_file" | sed 's/ *//g' > "$output_file.tmp"

    if ! grep -q ";$" "$output_file.tmp"; then
        echo ";" >> "$output_file.tmp"
    fi

    mv "$output_file.tmp" "$output_file"
}

#######################################
# MAIN PIPELINE FUNCTION
#######################################

run_ranger_pipeline() {
    local D=$1
    local T=$2
    local L=$3
    local RUNNAME="D${D}_T${T}_L${L}"
    local ROOTED_TREE_NAME="${GENE_PREFIX}_rooted_tree_${D}${T}${L}.nk"
    local AGGREGATED_NAME="${GENE_PREFIX}_aggregated_D${D}_T${T}_L${L}.txt"

    log_info "Starting cost set: $RUNNAME (D=$D, T=$T, L=$L)"

    mkdir -p "$RUNNAME"
    cd "$RUNNAME"

    # Step 1: Prepare OptRoot input (opt_input.nk = species tree + gene tree)
    log_info "Preparing OptRoot input..."

    clean_tree_file "../$SPECIES_TREE" "species.clean.newick"
    clean_tree_file "../$GENE_TREE" "gene.clean.newick"

    cat species.clean.newick > opt_input.nk
    cat gene.clean.newick >> opt_input.nk

    # Step 2: Run OptRoot (no -q, matches manual command exactly)
    log_info "Running OptRoot..."

    if ! "../$OPTROOT" \
        -i opt_input.nk \
        -o rootedGene.raw.nk \
        -D "$D" \
        -T "$T" \
        -L "$L" \
        -r 2> optroot.error; then

        log_error "OptRoot failed for $RUNNAME"
        cat optroot.error >&2
        cd ..
        return 1
    fi

    # Extract clean tree from OptRoot's output into cpd_rooted_tree_DTL.nk
    if ! extract_tree_from_optroot "rootedGene.raw.nk" "$ROOTED_TREE_NAME"; then
        log_error "Failed to extract tree from OptRoot output"
        log_error "OptRoot output was:"
        cat rootedGene.raw.nk >&2
        cd ..
        return 1
    fi

    log_success "Rooted tree: $(cat "$ROOTED_TREE_NAME")"

    # Step 3: Prepare Ranger input (ranger_input.nk = species tree + rooted gene tree)
    log_info "Preparing Ranger input..."
    cat species.clean.newick > ranger_input.nk
    cat "$ROOTED_TREE_NAME" >> ranger_input.nk

    # Step 4: Run Ranger replicates
    log_info "Running $REPLICATES Ranger replicates..."
    mkdir -p output_files
    mkdir -p status

    # Function to run a single Ranger replicate (no -q, matches manual command exactly)
    run_ranger_replicate() {
        local i=$1
        local D=$2
        local T=$3
        local L=$4

        if "../$RANGER" \
            --seed "$i" \
            -i ranger_input.nk \
            -o "output_files/rangerOutput_$i" \
            -D "$D" \
            -T "$T" \
            -L "$L" 2>/dev/null; then
            echo "success" > "status/run_$i.status"
        else
            echo "failed" > "status/run_$i.status"
        fi
    }

    if command -v parallel &> /dev/null && [ "$PARALLEL_JOBS" -gt 1 ]; then
        export -f run_ranger_replicate
        export RANGER
        seq 1 "$REPLICATES" | parallel -j "$PARALLEL_JOBS" run_ranger_replicate {} "$D" "$T" "$L"
    else
        for i in $(seq 1 "$REPLICATES"); do
            if [ $((i % 10)) -eq 0 ]; then
                log_info "  Progress: $i/$REPLICATES replicates"
            fi
            run_ranger_replicate "$i" "$D" "$T" "$L"
        done
    fi

    # Check results
    local successful_runs=0
    for status_file in status/run_*.status; do
        if [ -f "$status_file" ] && grep -q "success" "$status_file"; then
            successful_runs=$((successful_runs + 1))
        fi
    done

    if [ "$successful_runs" -eq 0 ]; then
        log_error "No successful Ranger runs for $RUNNAME"
        cd ..
        return 1
    fi

    log_success "Completed $successful_runs/$REPLICATES successful Ranger runs"

    # Step 5: Aggregate results (matches manual: AggregateRanger.linux output_files/rangerOutput_ > ...)
    log_info "Aggregating results..."

    if ! "../$AGGREGATE" output_files/rangerOutput_ > "$AGGREGATED_NAME" 2> aggregate.error; then
        log_warning "Aggregation may have failed for $RUNNAME"
        if [ -s aggregate.error ]; then
            cat aggregate.error >&2
        fi
    else
        log_success "Aggregation complete"
    fi

    # Step 6: Cleanup intermediate files (keep raw ranger outputs + the two named deliverables)
    rm -f opt_input.nk species.clean.newick gene.clean.newick rootedGene.raw.nk *.error

    cd ..
    log_success "Completed cost set: $RUNNAME"
    return 0
}

#######################################
# MAIN EXECUTION
#######################################

main() {
    log_info "Starting Ranger-DTL pipeline"
    log_info "========================"

    log_info "Validating input files..."
    validate_newick "$SPECIES_TREE" "Species tree" || exit 1
    validate_newick "$GENE_TREE" "Gene tree" || exit 1

    log_info "Validating executables..."
    validate_executable "$OPTROOT" "OptRoot" || exit 1
    validate_executable "$RANGER" "Ranger-DTL" || exit 1
    validate_executable "$AGGREGATE" "AggregateRanger" || exit 1

    log_info "Configuration:"
    log_info "  Species tree: $SPECIES_TREE"
    log_info "  Gene tree: $GENE_TREE"
    log_info "  Replicates: $REPLICATES"
    log_info "  Parallel jobs: $PARALLEL_JOBS"
    log_info "  Cost combinations: ${#COSTS[@]}"
    log_info "  Gene prefix: $GENE_PREFIX"

    TIMESTAMP=$(date '+%Y%m%d_%H%M%S')
    RESULTS_DIR="ranger_results_${GENE_PREFIX}_${TIMESTAMP}"
    mkdir -p "$RESULTS_DIR"

    log_info "Results will be saved in: $RESULTS_DIR"

    cp "$SPECIES_TREE" "$RESULTS_DIR/"
    cp "$GENE_TREE" "$RESULTS_DIR/"

    cat > "$RESULTS_DIR/README.txt" << EOF
Ranger-DTL Pipeline Run
=======================
Date: $(date)
Gene prefix: $GENE_PREFIX
Species tree: $SPECIES_TREE
Gene tree: $GENE_TREE
Replicates per cost set: $REPLICATES

Cost combinations tested:
$(for cost in "${COSTS[@]}"; do echo "  $cost"; done)

Results directories:
EOF

    local successful=0
    local failed=0

    for idx in "${!COSTS[@]}"; do
        read D T L <<< "${COSTS[$idx]}"
        RUNNAME="D${D}_T${T}_L${L}"

        log_info "========================"
        if run_ranger_pipeline "$D" "$T" "$L"; then
            successful=$((successful + 1))
            if [ -d "$RUNNAME" ]; then
                # Copy the two "keeper" deliverables up to the results dir with
                # the exact names your manual commands produce.
                cp "$RUNNAME/${GENE_PREFIX}_rooted_tree_${D}${T}${L}.nk" "$RESULTS_DIR/" 2>/dev/null || true
                cp "$RUNNAME/${GENE_PREFIX}_aggregated_D${D}_T${T}_L${L}.txt" "$RESULTS_DIR/" 2>/dev/null || true
                # Move the whole run folder too, so raw per-replicate outputs are kept.
                mv "$RUNNAME" "$RESULTS_DIR/"
                echo "  $RUNNAME - SUCCESS" >> "$RESULTS_DIR/README.txt"
            fi
        else
            failed=$((failed + 1))
            echo "  $RUNNAME - FAILED" >> "$RESULTS_DIR/README.txt"
        fi
    done

    log_info "========================"
    log_info "PIPELINE COMPLETE"
    log_info "========================"
    log_success "Successful: $successful"
    if [ "$failed" -gt 0 ]; then
        log_warning "Failed: $failed"
    fi
    log_info "Results saved in: $RESULTS_DIR"

    cat > "$RESULTS_DIR/summary.txt" << EOF
Ranger-DTL Pipeline Summary
===========================
Date: $(date)
Total cost combinations: ${#COSTS[@]}
Successful: $successful
Failed: $failed

Cost combinations:
$(for cost in "${COSTS[@]}"; do echo "  $cost"; done)

For detailed results, check individual run directories.
EOF

    log_info "Summary saved to: $RESULTS_DIR/summary.txt"
}

#######################################
# RUN MAIN FUNCTION
#######################################

trap 'log_error "Pipeline failed at line $LINENO"' ERR

main

exit 0
