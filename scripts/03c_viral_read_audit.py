#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
03c — Mate-split audit of every viral read in the v11 BAMs (READ-ONLY)
=======================================================================

    in   pipeline_results/03_cellranger_multi/<SAMPLE>/outs/**/*.bam
         pipeline_results/01b_ltr_geometry/ltr_repeat_summary.csv
         pipeline_results/05_embed_annotate/adata_annotated.h5ad   (optional)
    out  pipeline_results/03c_viral_read_audit/

Nothing is written outside OUT_DIR. The object is opened backed='r' and only
obs is touched, so it cannot be modified.


WHY THIS IS MATE-SPLIT, WHICH IS THE WHOLE POINT
-------------------------------------------------
R1 begins at the template switch. For a normally capped viral molecule that is
the first base of R, inside the 5' LTR, and R1 carries only 150 - 41 = 109
bases of transcript after the barcode, UMI and TSO. 01b measures R + U5, the
distance from the cap to the end of the duplicated block. If R + U5 exceeds
109, and in HIV-1 it is 179 with SIV larger still, then R1 can NEVER reach
unique sequence. Not usually. Structurally.

R2 reads the far end of the fragment, so whether it clears the repeat is set
by fragmentation, not by the sequencer. That makes R2 the only mate that can
anchor a pair, cross a splice junction, or reach a viral gene.

So R1 and R2 answer different questions and every table below is split on
mate. Pooling them averages a structural impossibility together with a
fragment-length lottery and tells you nothing.


THE FIVE QUESTIONS
------------------
  1. INTERNAL TEMPLATE SWITCHING. Where do R1 alignments START? A capped
     molecule puts every R1 at the same base. A spike at the cap plus a thin
     scatter elsewhere means the TSO annealed internally on those molecules,
     which is a known 10x artifact. It is also the only explanation for the
     R1-only barcode core stage 06 reported at position 5862, roughly 5.4 kb
     from the cap. Internal switching cannot be raised by any analysis choice.

  2. ESCAPE FRACTION. What share of R2 alignments clear the repeat into
     unique sequence? This is the recoverable fraction, measured rather than
     predicted.

  3. THE SHORT-FRAGMENT PREDICTION. If the mechanism is right, MAPQ 3 pairs
     should be systematically SHORTER than MAPQ 255 pairs, because a pair
     escapes only when R2 reaches past the repeat. TLEN split by MAPQ is a
     direct test, and a null result here would falsify the whole model.

  4. WHICH GATE FIRES. xf crossed with MAPQ says whether reads are being
     dropped at mapping quality or somewhere else. xf:i:25 is counted; under
     the v11 collapsed GTF both LTR copies sit inside ONE gene feature, so
     gene-level ambiguity cannot be the cause and MAPQ is the suspect.

  5. THE RESCUE CEILING. Distinct (CB, UB) molecules that Cell Ranger did not
     count, and which cells they belong to. If the gained cells land in
     erythrocytes and platelets, the gain is ambient and worth nothing.


WHAT THIS DOES NOT DO
---------------------
It cannot see reads that never reached the viral contig, whether lost to a
host endogenous retroviral locus, to STAR's multimap cap, or to the length
filters. That channel needs a viral-only STARsolo pass and a BLAST of the
repeat against Mmul10, both of which are separate scripts. The ceiling
reported here is therefore a floor on the true loss.


DROPPED, RECORDED SO IT IS NOT RELITIGATED
------------------------------------------
* Treating R1's transcript sequence as evidence of position. See above.
* The barcode arm. Across all libraries the cassette was reached in a
  handful of molecules by fragment-length chance, which is not a yield that
  any reference or counting change improves. The target of this work is
  total viral read recovery, not the barcode.
* Soft-clip projection through the cassette. Measured at zero recovery in
  06 and it can only ever have applied to R1, which is now understood to be
  trapped in the LTR.

Environment
-----------
  source ~/anaconda3/bin/activate && conda activate sc_pre
  export PATH="${CONDA_PREFIX}/bin:${PATH}"     # the system samtools is broken

Author: Jake Lehle
Date:   November 2026
"""

# %% ============================================================
# CELL 1 — CONFIGURATION (every tunable lives here)
# ============================================================
import os
import re
import glob
import shutil
import subprocess
from collections import Counter

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

WORKDIR = '/master/jlehle/WORKING/SC/fastq/Rhesus_SHIV'
MULTI_DIR = os.path.join(WORKDIR, 'pipeline_results', '03_cellranger_multi')
GEOM_CSV = os.path.join(WORKDIR, 'pipeline_results', '01b_ltr_geometry',
                        'ltr_repeat_summary.csv')
ADATA = os.path.join(WORKDIR, 'pipeline_results', '05_embed_annotate',
                     'adata_annotated.h5ad')

OUT_DIR = os.path.join(WORKDIR, 'pipeline_results', '03c_viral_read_audit')
FIG_DIR = os.path.join(OUT_DIR, 'figures')

CONTIG = 'SHIVAD8EO_V4fullN'

# --- library map, same as 03 and 06 ---------------------------------------
LIB_NAME = {
    'A': 'SHIV_Pre_PBMC',             'B': 'SHIV_Pre_LN',
    'C': 'SHIV_Pre_PBMC_IndianMixed', 'D': 'SHIV_21DPI_Pre_LN_Mixed',
    'E': 'SHIV_21DPI_PBMC',           'F': 'SHIV_21DPI_NonInf_LN_Mixed',
    'G': 'SHIV_Necropsy_PBMC',        'H': 'SHIV_Necropsy_LN',
}

# --- SAM flags -------------------------------------------------------------
F_PAIRED = 0x1
F_PROPER = 0x2
F_UNMAPPED = 0x4
F_REVERSE = 0x10
F_READ1 = 0x40
F_READ2 = 0x80
F_SECONDARY = 0x100
F_SUPPLEMENTARY = 0x800
# Supplementary only. SECONDARY IS KEPT DELIBERATELY, unlike 06, because the
# second locus of a multimapper is exactly what this script is looking for.
EXCLUDE_FLAGS = F_SUPPLEMENTARY

# --- read geometry ---------------------------------------------------------
R1_TECHNICAL = 41
READ_LEN = 150

# --- fallbacks, used only when 01b has not been run ------------------------
# These are NOT measurements. If they are used the log says so loudly.
FALLBACK_REPEAT_LEN = 0
FALLBACK_R_PLUS_U5 = None

# --- the cap, and what counts as "at the cap" ------------------------------
# A capped R1 lands within CAP_TOLERANCE of the transcription start. Anything
# further is counted as an internal template switch.
CAP_TOLERANCE = 25
# Resolution of the position histograms along the contig.
POS_BIN = 50

# --- Cell Ranger counting rule --------------------------------------------
# xf:i:25 == CONF_MAPPED + UMI_COUNT + CONF_FEATURE. Established in
# scripts/shiv_mapping_diagnostic.py and used unchanged here.
XF_COUNTED = 25
MAPQ_UNIQUE = 255

# --- lineages that cannot be infected, the ambient calibration -------------
IMPOSSIBLE_LINEAGES = ['Erythrocytes', 'Platelets', 'Mast cells']
CONTROL_ANIMALS = ['34315', '41903']

# --- figure conventions ----------------------------------------------------
FIG_DPI = 300
HEX = {
    'r1': '#2C6E9B', 'r2': '#C4453C', 'shade': '#DDE6EC',
    'grid': '#D8D8D8', 'acc': '#E8A33D', 'text': '#222222',
}
plt.rcParams.update({
    'font.size': 28, 'axes.titlesize': 34, 'axes.labelsize': 30,
    'xtick.labelsize': 24, 'ytick.labelsize': 24, 'legend.fontsize': 24,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
pd.set_option('display.width', 240)
pd.set_option('display.max_columns', 60)
pd.set_option('display.max_rows', 400)

_notes = []


def hr(t):
    print('\n' + '=' * 92)
    print(t)
    print('=' * 92)


def sub(t):
    print(f'\n  --- {t} ' + '-' * max(4, 80 - len(t)))


def note(msg):
    print(f'  NOTE  {msg}')
    _notes.append(msg)


def warn(msg):
    print(f'  WARN  {msg}')
    _notes.append('WARN: ' + msg)


def save_csv(df, name, index=True):
    p = os.path.join(OUT_DIR, name)
    try:
        df.to_csv(p, index=index, lineterminator='\n')
        print(f'    wrote {p}')
    except Exception as e:                                      # noqa: BLE001
        warn(f'could not write {p} ({type(e).__name__}: {e})')


def save_fig(fig, stem):
    for ext in ('pdf', 'png'):
        p = os.path.join(FIG_DIR, f'{stem}.{ext}')
        try:
            fig.savefig(p, dpi=FIG_DPI, bbox_inches='tight', facecolor='white')
            print(f'    wrote {p}')
        except Exception as e:                                  # noqa: BLE001
            warn(f'could not write {p} ({type(e).__name__}: {e})')
    plt.close(fig)


def find_samtools():
    """The system build at /usr/local/bin is broken and must never be used."""
    cp = os.environ.get('CONDA_PREFIX', '')
    cand = os.path.join(cp, 'bin', 'samtools') if cp else ''
    if cand and os.path.exists(cand):
        return cand
    w = shutil.which('samtools')
    if w and '/usr/local/bin' not in w:
        return w
    if w:
        warn(f'only samtools on PATH is {w}, which is the known-broken '
             'system build. Activate sc_pre and re-export PATH.')
        return w
    return None


SAMTOOLS = find_samtools()


def sh(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True,
                          text=True).stdout


_CIG = re.compile(r'(\d+)([MIDNSHP=X])')
_TAG = re.compile(r'\t([A-Za-z][A-Za-z0-9]):[AifZHB]:([^\t\n]*)')


def parse_cigar(c):
    return [(int(n), op) for n, op in _CIG.findall(c)] if c != '*' else []


# %% ============================================================
# CELL 2 — REPEAT GEOMETRY FROM 01b
# ============================================================
hr('CELL 2 — repeat geometry')

REP_LEN = FALLBACK_REPEAT_LEN
REP5 = (0, 0)
REP3 = (0, 0)
R_PLUS_U5 = FALLBACK_R_PLUS_U5
TSS = None
CONTIG_LEN = None

if os.path.exists(GEOM_CSV):
    g = pd.read_csv(GEOM_CSV).iloc[0]
    REP_LEN = int(g.get('repeat_length') or 0)
    REP5 = (int(g.get('repeat5_start') or 0), int(g.get('repeat5_end') or 0))
    REP3 = (int(g.get('repeat3_start') or 0), int(g.get('repeat3_end') or 0))
    CONTIG_LEN = int(g.get('contig_length') or 0) or None
    v = g.get('R_plus_U5_heuristic')
    R_PLUS_U5 = int(v) if pd.notna(v) else None
    v = g.get('tss_contig_pos_heuristic')
    TSS = int(v) if pd.notna(v) else None
    print(f'  from {GEOM_CSV}')
    print(f'  repeat length : {REP_LEN:,} bp')
    print(f'  5\' copy       : [{REP5[0]}, {REP5[1]})')
    print(f'  3\' copy       : [{REP3[0]}, {REP3[1]})')
    print(f'  R + U5        : {R_PLUS_U5}  (motif heuristic from 01b)')
    print(f'  TSS           : {TSS}  (motif heuristic from 01b)')
    print(f'  diagnostic bases in the repeat: '
          f'{int(g.get("n_diagnostic_bases") or 0)}')
else:
    warn(f'{GEOM_CSV} not found. Run scripts/01b_ltr_geometry.py first. '
         'Repeat-dependent tables will be skipped; the mate, MAPQ, xf and '
         'molecule tables still run.')


def in_rep5(s, e):
    return REP_LEN and s >= REP5[0] and e <= REP5[1]


def in_rep3(s, e):
    return REP_LEN and s >= REP3[0] and e <= REP3[1]


# %% ============================================================
# CELL 3 — DISCOVER BAMS
# ============================================================
hr('CELL 3 — BAMs')

if SAMTOOLS is None:
    raise SystemExit(
        '  STOP: no samtools at all. This is the one hard stop in this '
        'script, because every table below is built from SAM records.\n'
        '  source ~/anaconda3/bin/activate && conda activate sc_pre\n'
        '  export PATH="${CONDA_PREFIX}/bin:${PATH}"')
print(f'  samtools: {SAMTOOLS}')

rows = []
for lib, sample in sorted(LIB_NAME.items()):
    base = os.path.join(MULTI_DIR, sample, 'outs')
    per = glob.glob(os.path.join(base, 'per_sample_outs', '*',
                                 'sample_alignments.bam'))
    una = glob.glob(os.path.join(base, 'unassigned_alignments.bam'))
    for kind, paths in (('per_sample', per), ('unassigned', una)):
        for p in paths:
            rows.append({'library': lib, 'sample': sample, 'kind': kind,
                         'bam': p})
    if not per and not una:
        warn(f'library {lib} ({sample}): no BAM found under {base}')

BAMS = pd.DataFrame(rows)
if BAMS.empty:
    raise SystemExit(f'  STOP: no BAMs found under {MULTI_DIR}')
print(BAMS[['library', 'kind', 'bam']].to_string(index=False))
save_csv(BAMS, 'bams_used.csv', index=False)


# %% ============================================================
# CELL 4 — HARVEST, KEEPING SECONDARY ALIGNMENTS
# ============================================================
hr('CELL 4 — harvest')
print(f'  samtools view -F 0x{EXCLUDE_FLAGS:X}  (secondary alignments KEPT, '
      'unlike 06)')

recs = []
for r in BAMS.itertuples():
    out = sh(f'{SAMTOOLS} view -F 0x{EXCLUDE_FLAGS:X} {r.bam!r} {CONTIG}')
    n = 0
    for line in out.split('\n'):
        if not line:
            continue
        f = line.split('\t')
        if len(f) < 11:
            continue
        tags = dict(_TAG.findall(line))
        flag = int(f[1])
        cig = f[5]
        ops = parse_cigar(cig)
        start = int(f[3]) - 1
        ref_span = sum(ln for ln, op in ops if op in 'M=XDN')
        recs.append({
            'library': r.library, 'bam_kind': r.kind,
            'qname': f[0], 'flag': flag,
            'ref_start': start, 'ref_end': start + ref_span,
            'mapq': int(f[4]), 'cigar': cig,
            'tlen': int(f[8]) if f[8].lstrip('-').isdigit() else 0,
            'mate': 1 if flag & F_READ1 else (2 if flag & F_READ2 else 0),
            'reverse': bool(flag & F_REVERSE),
            'secondary': bool(flag & F_SECONDARY),
            'proper_pair': bool(flag & F_PROPER),
            'spliced': any(op == 'N' for _, op in ops),
            'softclip': sum(ln for ln, op in ops if op == 'S'),
            'CB': tags.get('CB', ''), 'UB': tags.get('UB', ''),
            'NH': int(tags.get('NH', 0) or 0),
            'xf': int(tags.get('xf', -1) or -1),
            'NM': int(tags.get('NM', -1) or -1),
            'GX': tags.get('GX', ''), 'RE': tags.get('RE', ''),
            'AN': tags.get('AN', ''),
        })
        n += 1
    print(f'  {r.library} {r.kind:<11} {n:>7} records')

READS = pd.DataFrame(recs)
if READS.empty:
    print('\n  No records on the contig anywhere. Nothing to audit.')
    raise SystemExit(0)

print(f'\n  {len(READS):,} records, {READS.qname.nunique():,} distinct query '
      'names')
n_sec = int(READS.secondary.sum())
print(f'  secondary alignments present: {n_sec:,}')
if n_sec == 0:
    note('Cell Ranger wrote no secondary alignments, so the SECOND locus of '
         'a multimapper is not visible here. NH is then the only evidence '
         'that a read multimapped, and whether its partner locus is the '
         'other LTR or a host ERV cannot be settled from this BAM. The '
         'repeat-vs-host question needs the BLAST and the viral-only '
         'STARsolo pass.')

if REP_LEN:
    READS['zone'] = np.where(
        [in_rep5(s, e) for s, e in zip(READS.ref_start, READS.ref_end)],
        'repeat_5prime',
        np.where([in_rep3(s, e) for s, e in zip(READS.ref_start,
                                                READS.ref_end)],
                 'repeat_3prime', 'unique_body'))
else:
    READS['zone'] = 'unknown'

save_csv(READS.drop(columns=['cigar']), 'viral_records.csv', index=False)


# %% ============================================================
# CELL 5 — THE BASIC SPLIT
# ============================================================
hr('CELL 5 — records by library, mate and mapping quality')

prim = READS[~READS.secondary].copy()
print(f'  primary records: {len(prim):,}')

t = pd.crosstab([prim.library, prim.mate], prim.mapq)
print('\n  MAPQ by library and mate (255 = unique; 3 = exactly two loci):')
print(t.to_string())
save_csv(t, 'mapq_by_library_mate.csv')

t2 = pd.crosstab(prim.mate, prim.zone)
print('\n  zone by mate:')
print(t2.to_string())
save_csv(t2, 'zone_by_mate.csv')

if 3 in prim.mapq.values:
    n3 = int((prim.mapq == 3).sum())
    print(f'\n  MAPQ 3 records: {n3:,} ({100 * n3 / len(prim):.1f}% of '
          'primary). STAR writes 3 for exactly two loci, which is the '
          'fingerprint of a two-copy repeat.')


# %% ============================================================
# CELL 6 — R1 START POSITIONS: THE INTERNAL TEMPLATE SWITCH TEST
# ============================================================
hr('CELL 6 — where R1 alignments start')

r1 = prim[prim.mate == 1]
if r1.empty:
    warn('no R1 records on the contig. Either the run was single-end or R1 '
         'was not aligned, and the internal-switch test cannot run.')
else:
    h = (r1.assign(bin=(r1.ref_start // POS_BIN) * POS_BIN)
         .groupby('bin').size().rename('n_R1').reset_index())
    print(f'  {len(r1):,} R1 records, start positions binned at {POS_BIN} bp:')
    print(h.sort_values('n_R1', ascending=False).head(15).to_string(index=False))
    save_csv(h, 'r1_start_histogram.csv', index=False)

    if TSS is not None:
        at_cap = (r1.ref_start - TSS).abs() <= CAP_TOLERANCE
        n_cap, n_int = int(at_cap.sum()), int((~at_cap).sum())
        print(f'\n  within {CAP_TOLERANCE} bp of the heuristic cap '
              f'({TSS}): {n_cap:,}')
        print(f'  elsewhere (internal template switch): {n_int:,} '
              f'({100 * n_int / len(r1):.1f}%)')
        isw = r1[~at_cap]
        if len(isw):
            save_csv(isw.drop(columns=['cigar']),
                     'r1_internal_switch_records.csv', index=False)
            note('these R1 records began at an internal position, so the TSO '
                 'annealed there rather than at the cap. They are real '
                 'molecules with real barcodes, but their 5\' end is an '
                 'artifact of library chemistry and their rate cannot be '
                 'raised by any analysis choice. This is the only mechanism '
                 'by which an R1 can reach the cassette at 5862.')
    else:
        warn('no cap estimate from 01b, so R1 starts cannot be split into '
             'capped against internal. Read the histogram directly; a single '
             'dominant bin is the cap.')


# %% ============================================================
# CELL 7 — R2 GEOMETRY: THE ESCAPE FRACTION
# ============================================================
hr('CELL 7 — does R2 clear the repeat?')

r2 = prim[prim.mate == 2]
if r2.empty:
    warn('no R2 records on the contig.')
elif not REP_LEN:
    warn('no repeat geometry, so the escape fraction cannot be computed.')
else:
    esc = r2.ref_end > REP5[1]
    inside = r2.zone == 'repeat_5prime'
    print(f'  {len(r2):,} R2 records')
    print(f'  wholly inside the 5\' repeat : {int(inside.sum()):,} '
          f'({100 * inside.mean():.1f}%)')
    print(f'  reaching past the repeat end: {int(esc.sum()):,} '
          f'({100 * esc.mean():.1f}%)')
    byl = (r2.assign(escaped=esc).groupby('library')
           .agg(n_R2=('escaped', 'size'), escaped=('escaped', 'sum')))
    byl['pct_escaped'] = (100 * byl.escaped / byl.n_R2).round(1)
    print('\n  by library:')
    print(byl.to_string())
    save_csv(byl, 'r2_escape_by_library.csv')

    h2 = (r2.assign(bin=(r2.ref_start // POS_BIN) * POS_BIN)
          .groupby('bin').size().rename('n_R2').reset_index())
    save_csv(h2, 'r2_start_histogram.csv', index=False)

    # Symmetry between the two repeat copies is the signature of arbitrary
    # placement among equally good alignments, not of real 3' coverage.
    n5 = int((prim.zone == 'repeat_5prime').sum())
    n3z = int((prim.zone == 'repeat_3prime').sum())
    print(f'\n  primary records in the 5\' repeat: {n5:,}')
    print(f'  primary records in the 3\' repeat: {n3z:,}')
    if n5 + n3z > 0:
        bal = min(n5, n3z) / max(n5, n3z, 1)
        print(f'  balance: {bal:.2f}  (1.00 = even split)')
        if bal > 0.6:
            note('coverage is close to even across the two copies. In a 5\' '
                 'library almost nothing should genuinely come from the 3\' '
                 'LTR, so an even split is suggesting STAR is scattering one '
                 'population of capped reads arbitrarily between two equally '
                 'good placements. Those reads are recoverable.')


# %% ============================================================
# CELL 8 — TLEN BY MAPQ: THE SHORT-FRAGMENT PREDICTION
# ============================================================
hr('CELL 8 — fragment length against mapping quality')

pp = prim[(prim.proper_pair) & (prim.tlen != 0)].copy()
if pp.empty:
    warn('no properly paired records with a non-zero TLEN. If the run was '
         'single-end this test cannot be made, and the fragment size '
         'distribution has to come from the library prep trace instead.')
else:
    pp['abs_tlen'] = pp.tlen.abs()
    pp['mapq_class'] = np.where(pp.mapq >= MAPQ_UNIQUE, 'unique_255',
                                'multi_' + pp.mapq.astype(str))
    g = (pp.groupby('mapq_class')['abs_tlen']
         .describe(percentiles=[0.25, 0.5, 0.75])
         .round(1))
    print(g.to_string())
    save_csv(g, 'tlen_by_mapq.csv')
    save_csv(pp[['library', 'mate', 'mapq', 'mapq_class', 'abs_tlen']],
             'tlen_records.csv', index=False)

    uq = pp.loc[pp.mapq >= MAPQ_UNIQUE, 'abs_tlen']
    mm = pp.loc[pp.mapq < MAPQ_UNIQUE, 'abs_tlen']
    if len(uq) and len(mm):
        print(f'\n  median insert, unique pairs     : {uq.median():.0f} bp')
        print(f'  median insert, multimapped pairs: {mm.median():.0f} bp')
        if mm.median() < uq.median():
            note('multimapped pairs are SHORTER, which is what the model '
                 'predicts: a pair escapes the repeat only when the fragment '
                 'is long enough for R2 to reach unique sequence.')
        else:
            warn('multimapped pairs are NOT shorter than unique pairs. That '
                 'contradicts the fragment-length model and the explanation '
                 'needs rethinking before any reference change is made.')


# %% ============================================================
# CELL 9 — WHICH GATE FIRES
# ============================================================
hr('CELL 9 — xf, RE, NH and gene assignment')

if (prim.xf >= 0).any():
    t = pd.crosstab(prim.mapq, prim.xf)
    print('  xf by MAPQ (xf 25 = counted by Cell Ranger):')
    print(t.to_string())
    save_csv(t, 'xf_by_mapq.csv')
    t = pd.crosstab(prim.mate, prim.xf)
    print('\n  xf by mate:')
    print(t.to_string())
    save_csv(t, 'xf_by_mate.csv')
    counted = prim.xf == XF_COUNTED
    print(f'\n  counted records   : {int(counted.sum()):,}')
    print(f'  uncounted records : {int((~counted).sum()):,}')
    if counted.any():
        mq = prim.loc[counted, 'mapq'].unique()
        print(f'  MAPQ values among counted records: {sorted(mq)}')
        if set(mq) <= {MAPQ_UNIQUE}:
            note('every counted record is MAPQ 255, so mapping quality IS '
                 'the gate. A multimapped viral read is in the BAM and is '
                 'not in the matrix.')
        else:
            note('some counted records are below MAPQ 255, so Cell Ranger is '
                 'already rescuing part of the multimapped population. The '
                 'recoverable ceiling is smaller than the raw MAPQ 3 count '
                 'suggests.')
else:
    warn('no xf tag found on any record. Without it the counting gate cannot '
         'be shown directly, and MAPQ is the proxy.')

if (prim.NH > 0).any():
    print('\n  NH distribution (loci per read):')
    print(prim.NH.value_counts().sort_index().to_string())
    save_csv(prim.NH.value_counts().sort_index().rename('n_records'),
             'nh_distribution.csv')

if prim.RE.ne('').any():
    print('\n  RE region tag (E exonic, N intronic, I intergenic):')
    print(prim.RE.value_counts().to_string())
if prim.GX.ne('').any():
    print('\n  GX gene assignment (top 8):')
    print(prim.GX.value_counts().head(8).to_string())
if prim.AN.ne('').any():
    n_an = int(prim.AN.ne('').sum())
    print(f'\n  records with an ANTISENSE gene call: {n_an:,}')
    note('an antisense call means the read matched the feature on the wrong '
         'strand. The collapsed GTF is plus-strand only, so a large '
         'antisense population would be a strand problem rather than a '
         'repeat problem.')


# %% ============================================================
# CELL 10 — SPLICED READS (R2 only; R1 cannot reach a junction)
# ============================================================
hr('CELL 10 — spliced alignments')

sp = prim[prim.spliced]
print(f'  records with an N operation: {len(sp):,}')
if len(sp):
    print('\n  by mate:')
    print(sp.mate.value_counts().to_string())
    if (sp.xf >= 0).any():
        print('\n  xf among spliced records:')
        print(sp.xf.value_counts().to_string())
        n_lost = int((sp.xf != XF_COUNTED).sum())
        if n_lost:
            note(f'{n_lost} spliced viral record(s) were NOT counted. The '
                 'v11 GTF declares ONE exon spanning the whole contig, so a '
                 'gapped alignment is incompatible with that transcript '
                 'model and the splice junction database holds nothing '
                 'viral. If this count is material, the fix is one gene_id '
                 'carrying SEVERAL transcripts with real exon structures, '
                 'which Cell Ranger handles because it discards multi-GENE '
                 'rather than multi-transcript reads. The join() coordinates '
                 'needed are already in MN816822.1 and were discarded when '
                 'the old converter took min and max of each join.')
    junc = (sp.assign(j=sp.cigar).groupby(['mate', 'j']).size()
            .rename('n').reset_index().sort_values('n', ascending=False))
    save_csv(junc.head(50), 'spliced_cigars.csv', index=False)
    save_csv(sp.drop(columns=['cigar']), 'spliced_records.csv', index=False)
else:
    note('no spliced viral alignments at all. With no viral junctions in the '
         'splice database STAR would have to find them de novo, so zero is '
         'consistent with the single-exon GTF suppressing them rather than '
         'with the virus not splicing.')


# %% ============================================================
# CELL 11 — THE RESCUE CEILING
# ============================================================
hr('CELL 11 — molecules Cell Ranger did not count')

mol = prim[(prim.CB != '') & (prim.UB != '')].copy()
print(f'  records carrying both CB and UB: {len(mol):,}')
if mol.empty:
    warn('no records carry both CB and UB, so no molecule count is possible.')
    CEIL = pd.DataFrame()
else:
    mol['cell'] = mol.CB + '-' + mol.library
    mol['counted'] = (mol.xf == XF_COUNTED) if (mol.xf >= 0).any() \
        else (mol.mapq >= MAPQ_UNIQUE)
    all_mol = mol.groupby(['cell', 'UB']).size().rename('n').reset_index()
    cnt_mol = (mol[mol.counted].groupby(['cell', 'UB']).size()
               .rename('n').reset_index())
    CEIL = pd.DataFrame([{
        'molecules_total': len(all_mol),
        'molecules_counted': len(cnt_mol),
        'molecules_recoverable': len(all_mol) - len(cnt_mol),
        'cells_total': all_mol.cell.nunique(),
        'cells_counted': cnt_mol.cell.nunique() if len(cnt_mol) else 0,
        'cells_gained': all_mol.cell.nunique() -
                        (cnt_mol.cell.nunique() if len(cnt_mol) else 0),
    }])
    print(CEIL.T.to_string(header=False))
    save_csv(CEIL, 'rescue_ceiling.csv', index=False)

    percell = (all_mol.groupby('cell').size().rename('molecules_all')
               .to_frame())
    if len(cnt_mol):
        percell['molecules_counted'] = (cnt_mol.groupby('cell').size()
                                        .reindex(percell.index, fill_value=0))
    else:
        percell['molecules_counted'] = 0
    percell['molecules_gained'] = (percell.molecules_all -
                                   percell.molecules_counted)
    percell = percell.sort_values('molecules_gained', ascending=False)
    save_csv(percell, 'per_cell_viral_molecules.csv')
    print(f'\n  top cells by gain:')
    print(percell.head(12).to_string())
    note('this ceiling counts only reads ALREADY on the contig. Reads lost '
         'to a host ERV locus, to the multimap cap or to STAR length filters '
         'are invisible here, so the true loss is larger.')


# %% ============================================================
# CELL 12 — DO THE GAINED CELLS LOOK REAL? (ambient preview)
# ============================================================
hr('CELL 12 — lineage of the gained cells')

if CEIL.empty or not os.path.exists(ADATA):
    warn('no object or no molecules, so the lineage check is skipped. This '
         'check is NOT optional before any claim is made; run it once '
         f'{ADATA} is available.')
else:
    try:
        import anndata as ad
        a = ad.read_h5ad(ADATA, backed='r')
        obs = a.obs
        keep = [c for c in ('tier1_celltype', 'animal_id', 'timepoint',
                            'tissue', 'library', 'qc_exclude')
                if c in obs.columns]
        meta = obs[keep].copy()
        hit = percell.index.intersection(meta.index)
        print(f'  gained-molecule cells matched to the object: '
              f'{len(hit):,} of {len(percell):,}')
        if len(hit) == 0:
            warn('no barcode matched. The object uses <bare>-1-<library> and '
                 'the BAM CB is <bare>-1, so the suffix join is what this '
                 'script builds; if it still misses, check the CB format.')
        else:
            m = meta.loc[hit].join(percell.loc[hit])
            if 'tier1_celltype' in m.columns:
                byl = (m.groupby('tier1_celltype')
                       .agg(cells=('molecules_gained', 'size'),
                            molecules_gained=('molecules_gained', 'sum'))
                       .sort_values('molecules_gained', ascending=False))
                print('\n  gain by lineage:')
                print(byl.to_string())
                save_csv(byl, 'gain_by_lineage.csv')
                imp = byl.index.intersection(IMPOSSIBLE_LINEAGES)
                if len(imp):
                    n_imp = int(byl.loc[imp, 'molecules_gained'].sum())
                    tot = int(byl.molecules_gained.sum())
                    print(f'\n  in lineages that CANNOT be infected '
                          f'({list(imp)}): {n_imp:,} of {tot:,} '
                          f'({100 * n_imp / max(tot, 1):.1f}%)')
                    note('that percentage is the ambient floor on the '
                         'rescued signal. It has to be read before any '
                         'statement about more infected cells.')
            if 'animal_id' in m.columns:
                bya = (m.groupby('animal_id')
                       .agg(cells=('molecules_gained', 'size'),
                            molecules_gained=('molecules_gained', 'sum'))
                       .sort_values('molecules_gained', ascending=False))
                print('\n  gain by animal:')
                print(bya.to_string())
                save_csv(bya, 'gain_by_animal.csv')
                ctrl = bya.index.intersection(CONTROL_ANIMALS)
                if len(ctrl):
                    n_c = int(bya.loc[ctrl, 'molecules_gained'].sum())
                    print(f'\n  in the uninfected Indian controls '
                          f'{CONTROL_ANIMALS}: {n_c:,}')
                    if n_c > 0:
                        warn('the controls gained viral molecules. Any '
                             'rescue that lifts them is lifting ambient, '
                             'and the headline cannot rest on it.')
        del a
    except Exception as e:                                      # noqa: BLE001
        warn(f'lineage check failed ({type(e).__name__}: {e}); every other '
             'table is unaffected')


# %% ============================================================
# CELL 13 — FIGURES
# ============================================================
hr('CELL 13 — figures')

try:
    fig, axes = plt.subplots(2, 1, figsize=(22, 13), sharex=True)
    for ax, mate, col in ((axes[0], 1, HEX['r1']), (axes[1], 2, HEX['r2'])):
        d = prim[prim.mate == mate]
        if REP_LEN:
            ax.axvspan(REP5[0], REP5[1], color=HEX['shade'])
            ax.axvspan(REP3[0], REP3[1], color=HEX['shade'])
        if len(d):
            ax.hist(d.ref_start, bins=np.arange(
                0, (CONTIG_LEN or int(READS.ref_end.max()) + POS_BIN) + POS_BIN,
                POS_BIN), color=col)
        ax.set_ylabel(f'R{mate}')
        ax.grid(color=HEX['grid'], lw=1.0)
        ax.set_axisbelow(True)
        for sp_ in ('top', 'right'):
            ax.spines[sp_].set_visible(False)
        ax.text(0.98, 0.9, f'{len(d):,} records', transform=ax.transAxes,
                ha='right', va='top', fontsize=32, color=HEX['text'])
    axes[1].set_xlabel('position on the contig (bp)')
    fig.tight_layout()
    save_fig(fig, 'F03c_read_starts_by_mate')
except Exception as e:                                          # noqa: BLE001
    warn(f'start-position figure failed ({type(e).__name__}: {e})')

try:
    if not pp.empty:
        fig, ax = plt.subplots(figsize=(20, 11))
        bins = np.linspace(0, float(pp.abs_tlen.quantile(0.99)) or 1000, 60)
        for lab, col in (('unique_255', HEX['r2']),):
            d = pp.loc[pp.mapq >= MAPQ_UNIQUE, 'abs_tlen']
            if len(d):
                ax.hist(d, bins=bins, alpha=0.75, color=col, label='MAPQ 255')
        d = pp.loc[pp.mapq < MAPQ_UNIQUE, 'abs_tlen']
        if len(d):
            ax.hist(d, bins=bins, alpha=0.75, color=HEX['r1'],
                    label='MAPQ < 255')
        ax.set_xlabel('insert size (bp)')
        ax.set_ylabel('pairs')
        ax.legend(frameon=False)
        ax.grid(color=HEX['grid'], lw=1.0)
        ax.set_axisbelow(True)
        for sp_ in ('top', 'right'):
            ax.spines[sp_].set_visible(False)
        if R_PLUS_U5:
            ax.axvline(R_PLUS_U5, color=HEX['acc'], lw=4)
            ax.text(0.98, 0.9, f'R+U5 = {R_PLUS_U5}', transform=ax.transAxes,
                    ha='right', va='top', fontsize=32, color=HEX['text'])
        fig.tight_layout()
        save_fig(fig, 'F03c_tlen_by_mapq')
except Exception as e:                                          # noqa: BLE001
    warn(f'TLEN figure failed ({type(e).__name__}: {e})')


# %% ============================================================
# CELL 14 — VERDICT
# ============================================================
hr('CELL 14 — verdict')

with open(os.path.join(OUT_DIR, 'notes.txt'), 'w') as fh:
    fh.write('\n'.join(_notes) + '\n')

if not CEIL.empty:
    c = CEIL.iloc[0]
    print(f'  molecules on the contig     : {c.molecules_total:,}')
    print(f'  counted by Cell Ranger      : {c.molecules_counted:,}')
    print(f'  recoverable from these BAMs : {c.molecules_recoverable:,}')
    print(f'  cells gained                : {c.cells_gained:,}')
    print()
    if c.molecules_recoverable == 0:
        print('  Nothing is being lost at counting. The loss, if any, is '
              'upstream')
        print('  at alignment, which needs the viral-only STARsolo pass and '
              'the')
        print('  host ERV BLAST rather than a counting change.')
    else:
        print('  A BAM-level rescue is worth building. It needs no '
              'realignment and')
        print('  no mkref, because the collapsed GTF already places both '
              'repeat')
        print('  copies inside one feature, so a molecule ambiguous in '
              'POSITION is')
        print('  unambiguous in GENE.')

print('\n  STILL UNMEASURED, and the reason this ceiling is a floor:')
print('    reads that never reached the contig at all. Run the viral-only')
print('    STARsolo pass and BLAST the repeat against Mmul10 before '
      'concluding')
print('    that the BAM holds everything there is.')

print(f'\n  outputs: {OUT_DIR}')
print('    rescue_ceiling.csv            read this first')
print('    mapq_by_library_mate.csv      the fingerprint')
print('    xf_by_mapq.csv                which gate fires')
print('    tlen_by_mapq.csv              the short-fragment test')
print('    r1_start_histogram.csv        internal template switching')
print('    r2_escape_by_library.csv      the recoverable fraction')
print('    spliced_records.csv           the single-exon GTF question')
print('    gain_by_lineage.csv           ambient floor on the rescue')
hr('DONE — 03c_viral_read_audit.py')
