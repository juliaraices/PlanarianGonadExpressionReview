#!/usr/bin/env bash
# Julia Raices, December 2026
# Kallisto run for both creating the index 
#   (only if it doesn't exist), and expression values


################################################################################
# This is always the same for all scripts,                                     #
#   to make sure they run well and we know where/if they fail                  #
################################################################################

## Part 0: Set up and log
section() { echo; echo "--- $* ---"; }
# create a new command called section that does echo
now()     { date '+%H:%M:%S'; }
# create a new command called now that tells the date in a human readable way

# stop the script if:
# -E            let's error messages work inside functions
# -e            stop on the first error message
# -u            treats unset variables as errors
# -o pipefail   catch failures inside pipes
# -x            prints each command before running
set -Eeuo pipefail
#set -x

LOG="kallisto.log" # log file for this script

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

################################################################################
#    End of set up, from here on it is cada um por si e deus por todos         #
################################################################################


## Part 1: The Files and Parameters 
section "1: The Files and Parameters ($(now))"

# Reads: folder with the FASTQ files (.fastq, .fq, or compressed .gz all work)
HEADREADS_DIR="../Transcriptomes/Heads"
TAILREADS_DIR="../Transcriptomes/Tails"
PAIRED=true # true = paired-end (R1 + R2), false = single-end
THREADS=8
BOOTSTRAPS=0
STRAND="" # set as unstranded bc I don't know strandedness

R1_SUFFIX="_R1.fastq"
R2_SUFFIX="_R2.fastq"
headsr1()  { echo "${HEADREADS_DIR}/${1}${R1_SUFFIX}"; }
headsr2()  { echo "${HEADREADS_DIR}/${1}${R2_SUFFIX}"; }

tailsr1()  { echo "${TAILREADS_DIR}/${1}${R1_SUFFIX}"; }
tailsr2()  { echo "${TAILREADS_DIR}/${1}${R2_SUFFIX}"; }

echo "Versions: $(kallisto version) | gffread $(gffread --version 2>&1)"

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

GENOME="../GenomeObama_nungara/O.nungara_finalised.primAsm.fasta"
GFF3="../GenomeObama_nungara/Obama_nungara_Annotation_v6.ObaNung1.tidy.gff3"

OUTEXP="../Queries/Expression"
OUTINDEX="../Queries/GenomeIndex"
HEADSAMPLEDIR="${OUTEXP}/Heads"
TAILSAMPLEDIR="${OUTEXP}/Tails"
mkdir -p "$TAILSAMPLEDIR" "$HEADSAMPLEDIR" "$OUTINDEX"
# -p makes parent directories too, when necessary

echo "Output Genome Index:   $(realpath $OUTINDEX)"
echo "Output Expressions:   $(realpath $OUTEXP)"

## Part 2: Index
section "2: Index _O. nungara_ genome ($(now))"

# If there is an index in the output folder, it does no do a new one,
# so delete the old index if you want this part to run again
TX="${OUTINDEX}/transcripts.fa"
IDX="${OUTINDEX}/transcripts.idx"
if [[ ! -s "$IDX" ]]; then
    TOOL_LOG="${OUTINDEX}/build.log"
    # gffread joins the exons of each transcript
    # (reverse-complemented if on negative strain)
    gffread "$GFF3" -g "$GENOME" -w "$TX" 2> "$TOOL_LOG"
    echo "Transcripts extracted: $(awk '/^>/' "$TX" | wc -l)"
    kallisto index -i "$IDX" "$TX" >> "$TOOL_LOG" 2>&1
    echo "Index built: $IDX"
else
    echo "Index exists, reusing: $IDX ($(awk '/^>/' "$TX" | wc -l) transcripts)"
fi

## Part 3: Quantitfy and (pseudo)align reads
section "3: (Pseudo)Align and Quantify reads"

shopt -s nullglob # shopt sets bash options from elsewhere off
#   and nullglob sets makes so matching nothing to a pattern
#       gives a 0 not an empty

# first for heads:
HEADR1_FILES=( "${HEADREADS_DIR}"/*"${R1_SUFFIX}" )
[[ ${#HEADR1_FILES[@]} -gt 0 ]] || { echo "ERROR: no '*${R1_SUFFIX}' files in ${HEADREADS_DIR}/"; exit 1; }
echo "Head Samples: ${#HEADR1_FILES[@]}"

for R1 in "${HEADR1_FILES[@]}"; do
    SAMPLE=$(basename "$R1" "$R1_SUFFIX")
    R2="${HEADREADS_DIR}/${HEADSAMPLES}${R2_SUFFIX}"
    [[ -s "$R2" ]] || { echo "ERROR: $R2 missing (pair of $R1)"; exit 1; }

    TOOL_LOG="${HEADSAMPLEDIR}/${HEADSAMPLES}.quant.log"
    # $STRAND is unquoted on purpose: when empty it adds nothing
    kallisto quant -t "$THREADS" -i "$IDX" -b "$BOOTSTRAPS" $STRAND \
        -o "${HEADSAMPLEDIR}/${HEADSAMPLES}" "$R1" "$R2" > "$TOOL_LOG" 2>&1

    # "processed N reads, M reads pseudoaligned" from kallisto's own log
    NUMS=$(grep -o 'processed [0-9,]* reads, [0-9,]* reads pseudoaligned' "$TOOL_LOG" | tr -d ',')
    read -r _ N _ M _ <<< "$NUMS"
    printf "%-25s pairs: %10s  pseudoaligned: %10s  (%s%%)\n" "$SAMPLE" "$N" "$M" \
        "$(awk -v m="$M" -v n="$N" 'BEGIN { printf "%.1f", n ? 100 * m / n : 0 }')"
done
TOOL_LOG=""



# now for the tails:
TAILR1_FILES=( "${TAILREADS_DIR}"/*"${R1_SUFFIX}" )
[[ ${#TAILR1_FILES[@]} -gt 0 ]] || { echo "ERROR: no '*${R1_SUFFIX}' files in ${TAILREADS_DIR}/"; exit 1; }

echo "Head Samples: ${#TAILR1_FILES[@]}"


for R1 in "${TAILR1_FILES[@]}"; do
    SAMPLE=$(basename "$R1" "$R1_SUFFIX")
    R2="${TAILREADS_DIR}/${TAILSAMPLES}${R2_SUFFIX}"
    [[ -s "$R2" ]] || { echo "ERROR: $R2 missing (pair of $R1)"; exit 1; }

    TOOL_LOG="${TAILSAMPLEDIR}/${TAILSAMPLES}.quant.log"
    # $STRAND is unquoted on purpose: when empty it adds nothing
    kallisto quant -t "$THREADS" -i "$IDX" -b "$BOOTSTRAPS" $STRAND \
        -o "${TAILSAMPLEDIR}/${TAILSAMPLES}" "$R1" "$R2" > "$TOOL_LOG" 2>&1

    # "processed N reads, M reads pseudoaligned" from kallisto's own log
    NUMS=$(grep -o 'processed [0-9,]* reads, [0-9,]* reads pseudoaligned' "$TOOL_LOG" | tr -d ',')
    read -r _ N _ M _ <<< "$NUMS"
    printf "%-25s pairs: %10s  pseudoaligned: %10s  (%s%%)\n" "$SAMPLE" "$N" "$M" \
        "$(awk -v m="$M" -v n="$N" 'BEGIN { printf "%.1f", n ? 100 * m / n : 0 }')"
done
TOOL_LOG=""


# The end


