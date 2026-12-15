#!/bin/bash
#SBATCH -J SHIV_viral_align_diag
#SBATCH -o /master/jlehle/WORKING/LOGS/shiv_viral_align_diag_%j.o.log
#SBATCH -e /master/jlehle/WORKING/LOGS/shiv_viral_align_diag_%j.e.log
#SBATCH -t 04:00:00
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem 64GB

###############################################################################
# Viral alignment diagnostics, phases 0 and 1
#
#   scripts/01b_ltr_geometry.py      sequence only, seconds, no BAM
#   scripts/03c_viral_read_audit.py  the BAM audit, reads 01b's output
#
# Both are READ-ONLY. Neither writes outside its own pipeline_results
# directory and neither modifies the reference, a BAM or the object.
#
#   sbatch /master/jlehle/WORKING/SC/fastq/Rhesus_SHIV/Rhesus_SHIV/scripts/run_viral_alignment_diagnostics.sh
#
# 03c is run even when 01b fails, because most of its tables (MAPQ, xf, NH,
# TLEN, molecules) do not depend on the repeat coordinates. It warns and
# continues rather than stopping, per the standing convention.
#
# samtools: the system build at /usr/local/bin is a broken ancient version and
# must never be used. The conda PATH export below is what keeps it out, and
# this script verifies the result rather than assuming it.
#
# Author: Jake Lehle
# Date:   November 2026
###############################################################################

set -uo pipefail       # deliberately NOT -e; see the warn-and-continue note

WORKDIR="/master/jlehle/WORKING/SC/fastq/Rhesus_SHIV"
SCRIPTS="${WORKDIR}/Rhesus_SHIV/scripts"
RESULTS="${WORKDIR}/pipeline_results"

hr() { echo; echo "============================================================"; echo "$1"; echo "============================================================"; }

hr "ENVIRONMENT"

source ~/anaconda3/bin/activate
conda activate sc_pre
export PATH="${CONDA_PREFIX}/bin:${PATH}"

echo "  host        : $(hostname)"
echo "  date        : $(date)"
echo "  job id      : ${SLURM_JOB_ID:-interactive}"
echo "  conda env   : ${CONDA_PREFIX}"
echo "  python      : $(which python)"
echo "  python ver  : $(python --version 2>&1)"

SAMTOOLS="$(which samtools || true)"
echo "  samtools    : ${SAMTOOLS:-NOT FOUND}"
if [ -z "${SAMTOOLS}" ]; then
    echo "  WARN  no samtools on PATH. 01b still runs; 03c will stop."
elif [[ "${SAMTOOLS}" == /usr/local/bin/* ]]; then
    echo "  WARN  that is the known-broken system build. The PATH export"
    echo "        above should have prevented this. Check the sc_pre env."
else
    echo "  samtools ver: $(samtools --version 2>&1 | head -1)"
fi

hr "INPUTS"
for f in "${RESULTS}/01_shiv_reference/SHIVAD8EO_V4fullN.fa" \
         "${RESULTS}/03_cellranger_multi" \
         "${RESULTS}/05_embed_annotate/adata_annotated.h5ad"; do
    if [ -e "${f}" ]; then echo "  [OK  ] ${f}"; else echo "  [MISS] ${f}"; fi
done

###############################################################################
hr "01b — LTR GEOMETRY (sequence only)"
###############################################################################
S1="${SCRIPTS}/01b_ltr_geometry.py"
if [ -f "${S1}" ]; then
    python "${S1}"
    RC1=$?
    echo "  01b exit code: ${RC1}"
else
    RC1=127
    echo "  WARN  ${S1} not found; skipping"
fi

###############################################################################
hr "03c — VIRAL READ AUDIT (BAMs)"
###############################################################################
S2="${SCRIPTS}/03c_viral_read_audit.py"
if [ -f "${S2}" ]; then
    if [ "${RC1:-1}" -ne 0 ]; then
        echo "  NOTE  01b did not exit cleanly. 03c runs anyway; the tables"
        echo "        that need repeat coordinates will be skipped and the"
        echo "        rest are unaffected."
    fi
    python "${S2}"
    RC2=$?
    echo "  03c exit code: ${RC2}"
else
    RC2=127
    echo "  WARN  ${S2} not found; skipping"
fi

###############################################################################
hr "DONE"
###############################################################################
echo "  01b outputs : ${RESULTS}/01b_ltr_geometry"
echo "  03c outputs : ${RESULTS}/03c_viral_read_audit"
echo
echo "  Read in this order:"
echo "    1. ${RESULTS}/01b_ltr_geometry/ltr_repeat_summary.csv"
echo "    2. ${RESULTS}/01b_ltr_geometry/escape_by_read_length.csv"
echo "    3. ${RESULTS}/03c_viral_read_audit/rescue_ceiling.csv"
echo "    4. ${RESULTS}/03c_viral_read_audit/tlen_by_mapq.csv"
echo "    5. ${RESULTS}/03c_viral_read_audit/xf_by_mapq.csv"
echo "    6. ${RESULTS}/03c_viral_read_audit/gain_by_lineage.csv"
echo
echo "  finished: $(date)"
exit 0
