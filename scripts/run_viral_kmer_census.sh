#!/bin/bash
#SBATCH -J SHIV_kmer_census
#SBATCH -o /master/jlehle/WORKING/LOGS/shiv_kmer_census_%j.o.log
#SBATCH -e /master/jlehle/WORKING/LOGS/shiv_kmer_census_%j.e.log
#SBATCH -t 24:00:00
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem 64GB

###############################################################################
# 03d — alignment-free viral k-mer census of the raw FASTQs
#
#   sbatch /master/jlehle/WORKING/SC/fastq/Rhesus_SHIV/Rhesus_SHIV/scripts/run_viral_kmer_census.sh
#
# READ-ONLY on Zoey's raw FASTQs at /master/zwallis/WORKING/SC/10X_RAW.
# Writes only to pipeline_results/03d_viral_kmer_census.
#
# THIS IS THE FULL CENSUS. The shakedown ran on 2026-11-17 at 20M reads per
# library and mate with STRIDE 50 and returned a clean floor (A and B zero,
# C one hit per mate, G zero) alongside 161 R1 and 85 R2 hits in H. Two
# things changed on the back of it, both recorded in the script header:
#   STRIDE is now 1, because stride 50 was blind to partial viral reads,
#     which are exactly the population a length filter discards, and because
#     Q30 on RNA read 2 is 0.774 so exact 25-mers need every chance they get.
#   SAMPLE_READS is now 0.
#
# COST. This reads every base of every GEX FASTQ, 164G compressed across 8
# libraries and 2 mates. Decompression dominates, so the job is I/O bound and
# 16 cores with 8 concurrent workers is the sensible shape. The 24 hour wall
# time is headroom, not an estimate. If a library is still scanning after a
# few hours, raise STRIDE to 5 in Cell 1; the escape hatch is documented
# there and costs almost no sensitivity.
#
# WHY IT IS WORTH THE DISK READ. Every viral count in this project so far
# came through STAR, a GTF and a counting rule, and 03c could only ever
# examine reads the aligner had already placed on the contig. This is the
# only measurement that owes nothing to an aligner.
#
# One thing already settled, so nobody chases it again: the 270,489,440
# unmapped records in H's BAM are NOT failed GEX reads. GEX maps 64.4% to
# genome. The unmapped bulk is the 100,849,643 Antibody Capture reads sharing
# that BAM, which are feature barcodes and never align to a genome.
#
# Author: Jake Lehle
# Date:   November 2026
###############################################################################

set -uo pipefail       # deliberately NOT -e; warn and continue

WORKDIR="/master/jlehle/WORKING/SC/fastq/Rhesus_SHIV"
SCRIPTS="${WORKDIR}/Rhesus_SHIV/scripts"
RESULTS="${WORKDIR}/pipeline_results"
FASTQ_ROOT="/master/zwallis/WORKING/SC/10X_RAW"

hr() { echo; echo "============================================================"; echo "$1"; echo "============================================================"; }

hr "ENVIRONMENT"

source ~/anaconda3/bin/activate
conda activate sc_pre
export PATH="${CONDA_PREFIX}/bin:${PATH}"

echo "  host       : $(hostname)"
echo "  date       : $(date)"
echo "  job id     : ${SLURM_JOB_ID:-interactive}"
echo "  cores      : ${SLURM_CPUS_PER_TASK:-unknown}"
echo "  conda env  : ${CONDA_PREFIX}"
echo "  python     : $(which python)"
echo "  grep       : $(which grep)"
echo "  pigz       : $(which pigz 2>/dev/null || echo 'absent, using zcat')"

hr "INPUTS"
if [ -f "${RESULTS}/01_shiv_reference/SHIVAD8EO_V4fullN.fa" ]; then
    echo "  [OK  ] contig"
else
    echo "  [MISS] ${RESULTS}/01_shiv_reference/SHIVAD8EO_V4fullN.fa"
fi
if [ -f "${RESULTS}/01b_ltr_geometry/ltr_repeat_summary.csv" ]; then
    echo "  [OK  ] 01b geometry, k-mers will be labelled LTR against body"
else
    echo "  [MISS] 01b geometry; k-mers will all be labelled body"
fi
if [ -f "${RESULTS}/03c_viral_read_audit/viral_records.csv" ]; then
    echo "  [OK  ] 03c audit, the census can be compared against the aligner"
else
    echo "  [MISS] 03c audit; the gap table will be skipped"
fi

echo
echo "  raw FASTQ inventory:"
TOTAL_GB=0
for L in A B C D E F G H; do
    D="${FASTQ_ROOT}/GEX_LIBRARY_${L}"
    if [ -d "${D}" ]; then
        N=$(find "${D}" -name '*.fastq.gz' 2>/dev/null | wc -l)
        SZ=$(du -sBG "${D}" 2>/dev/null | cut -f1 | tr -d 'G')
        echo "    ${L}: ${N} file(s), ${SZ}G"
        TOTAL_GB=$((TOTAL_GB + ${SZ:-0}))
    else
        echo "    ${L}: MISSING (${D})"
    fi
done
echo "    total compressed: ${TOTAL_GB}G"

###############################################################################
hr "03d — K-MER CENSUS"
###############################################################################
S="${SCRIPTS}/03d_viral_kmer_census.py"
if [ -f "${S}" ]; then
    SAMP=$(grep -E '^SAMPLE_READS' "${S}" | head -1)
    STRD=$(grep -E '^STRIDE' "${S}" | head -1)
    echo "  ${SAMP}"
    echo "  ${STRD}"
    case "${SAMP}" in
        *"= 0"*) echo "  FULL census. This reads every base. Expect hours." ;;
        *)       echo "  SAMPLED pass. Shakedown only; set SAMPLE_READS = 0"
                 echo "  and resubmit once the paths and counts look right." ;;
    esac
    case "${STRD}" in
        *"= 50"*) echo "  WARN  STRIDE 50 is blind to partial viral reads."
                  echo "        That is the population this run is for." ;;
    esac
    echo
    python "${S}"
    RC=$?
    echo "  03d exit code: ${RC}"
else
    echo "  WARN  ${S} not found"
fi

###############################################################################
hr "DONE"
###############################################################################
echo "  outputs: ${RESULTS}/03d_viral_kmer_census"
echo
echo "  Read in this order:"
echo "    1. ${RESULTS}/03d_viral_kmer_census/kmer_census_by_library.csv"
echo "    2. ${RESULTS}/03d_viral_kmer_census/kmer_excess_over_floor.csv"
echo "    3. ${RESULTS}/03d_viral_kmer_census/census_vs_aligner.csv"
echo
echo "  The ratio in census_vs_aligner.csv is the whole point. Near 1 means"
echo "  the aligner found what is there. Large means it did not."
echo
echo "  finished: $(date)"
exit 0
