#!/usr/bin/env bash
# Julia Raices, December 2026
# Checking qualities of FASTQ files from _O. nungara_


###################################################################################################
# This is always the same for all scripts, to make sure they run well and we know where/if        #
#   they fail                                                                                     #
###################################################################################################

## Part 0: Set up and log
section() { echo; echo "--- $* ---"; } # create a new command called section that does echo
now()     { date '+%H:%M:%S'; } # create a new command called now that tells the date in a human readable way

# stop the script if:
# -E            let's error messages work inside functions
# -e            stop on the first error message
# -u            treats unset variables as errors
# -o pipefail   catch failures inside pipes
# -x            prints each command before running
set -Eeuo pipefail
#set -x

LOG="qualities.log" # log file for this script

exec >> "$LOG" 2>&1 # prints outputs to log instead of std output

echo
echo "################################################################################"
echo "=== Run started: $(date '+%Y-%m-%d %H:%M:%S') ==="
echo "Script:   $(realpath "$0")"
echo "User:     $(whoami)@$(hostname)"
echo "Work dir: $(pwd)"

section "O: The Set Up"

START_SEC=$(date +%s)
TOOL_LOG=""   # the log file of the tool running right now (used on errors)

# If any command fails: report line + command, and show the end of the
# failing tool's own log (where the real error message usually is).
on_error() {
    echo "ERROR: command failed (exit code $1) at line $2: $3"
    if [[ -n "$TOOL_LOG" && -s "$TOOL_LOG" ]]; then
        echo "Last lines of ${TOOL_LOG}:"
        tail -n 20 "$TOOL_LOG" | sed 's/^/    | /'
    fi
}
trap 'on_error $? $LINENO "$BASH_COMMAND"' ERR

# Always runs when the script ends: status + duration close every log entry.
on_exit() {
    local code=$?
    local dur=$(( $(date +%s) - START_SEC ))
    echo
    if [[ $code -eq 0 ]]; then
        echo "STATUS: FINISHED OK"
    else
        echo "STATUS: FAILED (exit code ${code}) - see messages above"
    fi
    printf "Duration: %dh %02dm %02ds\n" $((dur/3600)) $((dur%3600/60)) $((dur%60))
    echo "=== Run ended: $(date '+%Y-%m-%d %H:%M:%S') ==="
    echo
    echo "################################################################################"
    echo
}
trap on_exit EXIT

# Describe an input file: full path, size and (optionally) MD5 checksum.
describe_file() {
    local label="$1" f="$2" md5="${3:-true}"
    if [[ ! -s "$f" ]]; then echo "${label}: ${f}  (MISSING OR EMPTY)"; return; fi
    local line="${label}: $(realpath "$f")  [$(du -h "$f" | cut -f1)"
    [[ "$md5" == true ]] && line+=", md5 $(md5sum "$f" | cut -d' ' -f1)"
    echo "${line}]"
}

##################################################################################################
#       End of set up, from here on it is cada um por si e deus por todos                        #
##################################################################################################


## Part 1: The Files and Parameters 
section "1: The Files and Parameters ($(now))"

# Reads: folder with the FASTQ files (.fastq, .fq, or compressed .gz all work)
HEADREADS_DIR="../Transcriptomes/Heads"
TAILREADS_DIR="../Transcriptomes/Tails"
PAIRED=true # true = paired-end (R1 + R2), false = single-end
THREADS=8

R1_SUFFIX="_R1.fastq"
R2_SUFFIX="_R2.fastq"
headsr1()  { echo "${HEADREADS_DIR}/${1}${R1_SUFFIX}"; }
headsr2()  { echo "${HEADREADS_DIR}/${1}${R2_SUFFIX}"; }

tailsr1()  { echo "${TAILREADS_DIR}/${1}${R1_SUFFIX}"; }
tailsr2()  { echo "${TAILREADS_DIR}/${1}${R2_SUFFIX}"; }

# Folder name FastQC gives a file: "x_1.fastq.gz" -> "x_1_fastqc"
fastqc_name() {
    local b
    b=$(basename "$1"); b="${b%.gz}"; b="${b%.fastq}"; b="${b%.fq}"
    echo "${b}_fastqc"
}

# Sample names, in the order you want them in the tables.
HEADSAMPLES=(
    Onun204_7_L3_clean
    Onun208_0_L6_clean
    Onun209_0_L1_clean
    Onun207_14_L3_clean
    Onun208_21_L3_clean
    Onun210_21_FKRN260163569-1A_23NCTNLT4_L3_clean
)

TAILSAMPLES=(
    Onun211_0_L1_clean
    Onun211_7_L1_clean
    Onun214_14_L1_clean
    Onun216_21_L1_clean
    Onun217_0_L1_clean
    Onun213_7_L1_clean
    Onun215_14_L1_clean
    Onun217_21_L1_clean
)

OUTBASE="../Queries/Qualities"
HEADSAMPLEDIR="${OUTBASE}/Heads"
TAILSAMPLEDIR="${OUTBASE}/Tails"
mkdir -p "$TAILSAMPLEDIR" "$HEADSAMPLEDIR" # -p makes parent directories too, when necessary

echo "Output:   $(realpath $OUTBASE)"



## Part 2: The Parameters
section "2: Quality checks with fastqc ($(now))"

# doing it for heads
TODO=()
for s in "${HEADSAMPLES[@]}"; do # for each sample listed in the sample list
    for f in "$(headsr1 "$s")" "$(headsr2 "$s")"; do # for paired genes
        if [[ -s "${HEADSAMPLEDIR}/$(fastqc_name "$f")/summary.txt" ]]; then
            # do nothing if there already is a file for it
            continue
        fi
        TODO+=( "$f" )
        # add file name to TODO if it was not skipped in the if above (ie if it was already done)
    done
done
if [[ ${#TODO[@]} -gt 0 ]]; then # if there are files that do not yet have a fastqc analysis
    TOOL_LOG="${HEADSAMPLEDIR}/fastqc.log" # this is just for us to know the error, if there's any
    fastqc -t "$THREADS" --extract -o "$HEADSAMPLEDIR" "${TODO[@]}" > "$TOOL_LOG" 2>&1 #does the quality check
    TOOL_LOG=""
    echo "FastQC done on ${#TODO[@]} files ($(now))"
else
    echo "All head raw reads already checked in a previous run, skipping."
fi

# make one file for all with multiqc
TOOL_LOG="${HEADSAMPLEDIR}/multiqc.log"
multiqc -f -q -o "$HEADSAMPLEDIR" "$HEADSAMPLEDIR" > "$TOOL_LOG" 2>&1 \
    && echo "MultiQC report: ${HEADSAMPLEDIR}/multiqc_report.html" \
    || echo "WARNING: MultiQC failed (see ${TOOL_LOG}), results are not affected."
TOOL_LOG=""

# noe for tails =]
TODO=()
for s in "${TAILSAMPLES[@]}"; do # for each sample listed in the sample list
    for f in "$(tailsr1 "$s")" "$(tailsr2 "$s")"; do # for paired genes
        if [[ -s "${TAILSAMPLEDIR}/$(fastqc_name "$f")/summary.txt" ]]; then
            # do nothing if there already is a file for it
            continue
        fi
        TODO+=( "$f" )
        # add file name to TODO if it was not skipped in the if above (ie if it was already done)
    done
done
if [[ ${#TODO[@]} -gt 0 ]]; then # if there are files that do not yet have a fastqc analysis
    TOOL_LOG="${TAILSAMPLEDIR}/fastqc.log" # this is just for us to know the error, if there's any
    fastqc -t "$THREADS" --extract -o "$TAILSAMPLEDIR" "${TODO[@]}" > "$TOOL_LOG" 2>&1 #does the quality check
    TOOL_LOG=""
    echo "FastQC done on ${#TODO[@]} files ($(now))"
else
    echo "All tail raw reads already checked in a previous run, skipping."
fi

# make one file for all with multiqc
TOOL_LOG="${TAILSAMPLEDIR}/multiqc.log"
multiqc -f -q -o "$TAILSAMPLEDIR" "$TAILSAMPLEDIR" > "$TOOL_LOG" 2>&1 \
    && echo "MultiQC report: ${TAILSAMPLEDIR}/multiqc_report.html" \
    || echo "WARNING: MultiQC failed (see ${TOOL_LOG}), results are not affected."
TOOL_LOG=""

# The end


