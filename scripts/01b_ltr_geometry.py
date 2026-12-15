#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
01b — Terminal repeat geometry of the SHIV contig (READ-ONLY, sequence only)
=============================================================================

    in   pipeline_results/01_shiv_reference/SHIVAD8EO_V4fullN.fa
    out  pipeline_results/01b_ltr_geometry/

No BAM, no cluster, no network. Runs in seconds. Nothing is written outside
OUT_DIR and the input FASTA is never modified.


WHY THIS EXISTS
---------------
Lentiviruses run ONE transcription unit. One promoter in the U3 of the 5' LTR,
one transcription start site at the first base of R, one polyadenylation site
in the R of the 3' LTR. Every viral mRNA, unspliced genomic through to the
multiply spliced class, begins with the identical leader. So in a 5' assay
every capped viral molecule starts at the SAME base of the contig, and template
switching attaches the cell barcode there.

That base sits inside the 5' LTR. And a full-length provirus carries U3-R-U5 at
BOTH ends, so the block containing the cap is DUPLICATED within the contig. A
read lying wholly inside that block aligns equally well to both copies, STAR
gives it MAPQ 3 rather than 255, and Cell Ranger will not count it.

This script measures the duplication exactly instead of assuming it:

  1. Where the terminal repeat starts and ends, and how long it is.
  2. How identical the two copies really are, and WHERE they differ. Those
     differing bases are the only thing that can ever place a read inside the
     repeat, so their number and spacing set a hard ceiling on what any
     analysis can recover positionally.
  3. A heuristic U3 / R / U5 split from the TATA box and the polyA signal,
     which gives R + U5, the distance from the cap to the end of the repeat.
  4. The escape arithmetic. A capped read escapes the repeat only if it is
     LONGER than R + U5. R1 carries 150 - 41 = 109 bases of transcript after
     the barcode, UMI and TSO, so if R + U5 exceeds 109 then R1 can never
     reach unique sequence and only R2 can, with the fragment size
     distribution deciding how often.


WHAT THIS DOES NOT DO
---------------------
It does not touch a BAM, so it cannot say how many reads are actually affected.
That is 03c_viral_read_audit.py, which reads the repeat coordinates written
here. It also does not propose a reference change; the escape table is the
input to that decision, not the decision.

The U3 / R / U5 split is a MOTIF HEURISTIC and is labelled as such in every
output. The authoritative cap position is the 5' pileup edge measured from real
reads in 03c. If the two disagree, believe the reads.


DROPPED, RECORDED SO IT IS NOT RELITIGATED
------------------------------------------
* Using R1's transcript sequence to place a read, or to reach the cassette at
  5862. R1 begins at the template switch, which for a capped molecule is the
  first base of R, roughly 5.4 kb away from the cassette. An R1 alignment at
  the cassette can only mean the TSO annealed internally, which is a known 10x
  artifact rather than a capped molecule. Internal template switching cannot be
  increased by any analysis choice, so R1 is treated here as a carrier of CB
  and UMI only.
* Pairwise aligners (nucmer, blastn) for the self-comparison. The repeat is
  terminal and ungapped by construction, both copies descend from the same
  template during reverse transcription, so a seed-and-extend on exact
  coordinates is both sufficient and easier to audit than a dotplot.

Environment
-----------
  conda activate sc_pre

Author: Jake Lehle
Date:   November 2026
"""

# %% ============================================================
# CELL 1 — CONFIGURATION (every tunable lives here)
# ============================================================
import os
import re

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

WORKDIR = '/master/jlehle/WORKING/SC/fastq/Rhesus_SHIV'

# --- input: the production contig, first match wins ------------------------
FASTA_CANDIDATES = [
    os.path.join(WORKDIR, 'pipeline_results', '01_shiv_reference',
                 'SHIVAD8EO_V4fullN.fa'),
    os.path.join(WORKDIR, 'shiv_bc_reference', 'SHIVAD8EO_V4fullN.fa'),
    '/master/jlehle/WORKING/SC/REF/SHIVAD8EO.fna',
]

OUT_DIR = os.path.join(WORKDIR, 'pipeline_results', '01b_ltr_geometry')
FIG_DIR = os.path.join(OUT_DIR, 'figures')

# --- seed and extend -------------------------------------------------------
# The 5' copy is seeded against the 3' end of the contig. SEED_LEN is long
# enough to be unique in a 10 kb contig and short enough to survive a few
# mismatches between the copies.
SEED_LEN = 40
SEED_OFFSETS = [0, 10, 25, 50, 100]   # tried in order if the first misses
SEED_MAX_MISMATCH = 4
SEARCH_TAIL = 2500        # look for the seed within the last N bases

# Extension stops at the first sliding window that falls below MIN_IDENTITY.
WINDOW = 50
MIN_IDENTITY = 0.90

# --- identity curve, for the figure and as an independent check ------------
MAX_REPEAT = 1500         # LTRs run ~500-700 bp; this is a generous ceiling
CURVE_MIN = 50

# --- read geometry ---------------------------------------------------------
# 16 bp CB + 12 bp UMI + 13 bp TSO, measured by SHIV_R1_Structure_Check.py.
R1_TECHNICAL = 41
READ_LEN = 150
# R1 usable transcript, R2 full. Both are reported in the escape table.
READ_LENGTHS_TO_TEST = [READ_LEN - R1_TECHNICAL, READ_LEN]

# --- cassette, carried from 01 so the report can state the distance --------
CASSETTE = (5862, 5896)   # half-open, 0-based
CORE = (5874, 5884)

# --- U3 / R / U5 motif heuristic -------------------------------------------
# TATA sits ~25-30 bp upstream of the transcription start in a lentiviral U3.
# The polyA signal AATAAA sits in R, with cleavage ~15-25 bp downstream.
# Both are reported as HEURISTIC and are superseded by the 5' pileup in 03c.
TATA_MOTIFS = ['TATAAA', 'TATATAA', 'TATAA', 'TATA']
TSS_OFFSET_FROM_TATA = 27
POLYA_MOTIF = 'AATAAA'
POLYA_CLEAVAGE_OFFSET = 19

# --- figure conventions ----------------------------------------------------
FIG_DPI = 300
HEX = {
    'copy5': '#2C6E9B', 'copy3': '#C4453C', 'mm': '#E8A33D',
    'grid': '#D8D8D8', 'shade': '#DDE6EC', 'text': '#222222',
}
plt.rcParams.update({
    'font.size': 28, 'axes.titlesize': 34, 'axes.labelsize': 30,
    'xtick.labelsize': 24, 'ytick.labelsize': 24, 'legend.fontsize': 24,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
pd.set_option('display.width', 220)
pd.set_option('display.max_columns', 40)
pd.set_option('display.max_rows', 300)

_notes = []


def hr(t):
    print('\n' + '=' * 92)
    print(t)
    print('=' * 92)


def note(msg):
    print(f'  NOTE  {msg}')
    _notes.append(msg)


def warn(msg):
    print(f'  WARN  {msg}')
    _notes.append('WARN: ' + msg)


def save_csv(df, name, index=True):
    p = os.path.join(OUT_DIR, name)
    df.to_csv(p, index=index, lineterminator='\n')
    print(f'    wrote {p}')


def save_fig(fig, stem):
    for ext in ('pdf', 'png'):
        p = os.path.join(FIG_DIR, f'{stem}.{ext}')
        fig.savefig(p, dpi=FIG_DPI, bbox_inches='tight', facecolor='white')
        print(f'    wrote {p}')
    plt.close(fig)


# %% ============================================================
# CELL 2 — READ THE CONTIG
# ============================================================
hr('CELL 2 — contig')

FASTA = next((p for p in FASTA_CANDIDATES if os.path.exists(p)), None)
if FASTA is None:
    raise SystemExit(
        'No contig found. Looked for:\n  ' + '\n  '.join(FASTA_CANDIDATES))


def read_fasta_one(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    break
                name = line[1:].split()[0]
            else:
                chunks.append(line.upper())
    return name, ''.join(chunks)


CONTIG_NAME, SEQ = read_fasta_one(FASTA)
L_TOTAL = len(SEQ)
print(f'  file          : {FASTA}')
print(f'  contig        : {CONTIG_NAME}')
print(f'  length        : {L_TOTAL:,} bp')
n_amb = sum(1 for c in SEQ if c not in 'ACGT')
print(f'  non-ACGT bases: {n_amb}')
if CASSETTE[1] <= L_TOTAL:
    win = SEQ[CASSETTE[0]:CASSETTE[1]]
    print(f'  cassette window [{CASSETTE[0]}, {CASSETTE[1]}): '
          f'{win[:12]}...{win[-12:]}  ({sum(1 for c in win if c == "N")} N)')
else:
    warn(f'cassette {CASSETTE} runs past the contig; coordinates may be stale')


# %% ============================================================
# CELL 3 — FIND THE TERMINAL REPEAT (seed and extend)
# ============================================================
hr('CELL 3 — terminal repeat, seed and extend')


def hamming(a, b):
    return sum(1 for x, y in zip(a, b) if x != y)


def find_seed(seq, seed, tail_start):
    """Exact hit first, then the best fuzzy hit inside the tail."""
    hits = []
    start = tail_start
    while True:
        i = seq.find(seed, start)
        if i == -1:
            break
        hits.append((0, i))
        start = i + 1
    if hits:
        return hits[0], 'exact'
    best, best_mm = None, SEED_MAX_MISMATCH + 1
    for i in range(tail_start, len(seq) - len(seed) + 1):
        mm = hamming(seq[i:i + len(seed)], seed)
        if mm < best_mm:
            best_mm, best = mm, i
            if mm == 0:
                break
    if best is not None and best_mm <= SEED_MAX_MISMATCH:
        return (best_mm, best), f'fuzzy({best_mm}mm)'
    return None, 'miss'


tail_start = max(0, L_TOTAL - SEARCH_TAIL)
seed_off, hit, how = None, None, 'miss'
for off in SEED_OFFSETS:
    if off + SEED_LEN > L_TOTAL:
        continue
    seed = SEQ[off:off + SEED_LEN]
    if 'N' in seed:
        continue
    res, how_try = find_seed(SEQ, seed, tail_start)
    print(f'  seed at 5\' offset {off:>4}: {how_try}')
    if res is not None:
        seed_off, hit, how = off, res, how_try
        break

REPEAT_FOUND = hit is not None
if not REPEAT_FOUND:
    warn('no terminal repeat seed found. Either this contig is not a '
         'full-length provirus, or the two LTRs have diverged past '
         f'SEED_MAX_MISMATCH={SEED_MAX_MISMATCH}. The identity curve in '
         'CELL 4 still runs and is the fallback evidence.')
    rep5_start = rep3_start = 0
    REP_LEN = 0
else:
    _, p3 = hit
    rep5_start = seed_off
    rep3_start = p3
    # The copies are compared base by base from their aligned starts; the
    # comparison naturally runs out at the end of the contig.
    span = min(L_TOTAL - rep3_start, rep3_start - rep5_start)
    a = SEQ[rep5_start:rep5_start + span]
    b = SEQ[rep3_start:rep3_start + span]
    match = np.fromiter(((x == y) for x, y in zip(a, b)), dtype=bool,
                        count=span)
    # extend while a sliding window stays above MIN_IDENTITY
    REP_LEN = span
    if span > WINDOW:
        csum = np.concatenate([[0], np.cumsum(match)])
        for i in range(0, span - WINDOW + 1):
            ident = (csum[i + WINDOW] - csum[i]) / WINDOW
            if ident < MIN_IDENTITY:
                REP_LEN = i
                break
    print(f'\n  seed anchored  : 5\' offset {rep5_start}, 3\' position '
          f'{rep3_start} ({how})')
    print(f'  repeat length  : {REP_LEN:,} bp')
    print(f'  5\' copy        : [{rep5_start}, {rep5_start + REP_LEN})')
    print(f'  3\' copy        : [{rep3_start}, {rep3_start + REP_LEN})')
    print(f'  3\' copy ends   : {rep3_start + REP_LEN:,} of {L_TOTAL:,} '
          f'({L_TOTAL - rep3_start - REP_LEN} bp short of the contig end)')


# %% ============================================================
# CELL 4 — IDENTITY CURVE (independent of the seed)
# ============================================================
hr('CELL 4 — identity of prefix against suffix, by length')

curve = []
for Lc in range(CURVE_MIN, min(MAX_REPEAT, L_TOTAL // 3) + 1):
    a, b = SEQ[:Lc], SEQ[-Lc:]
    m = sum(1 for x, y in zip(a, b) if x == y)
    curve.append({'length': Lc, 'identity': m / Lc})
CURVE = pd.DataFrame(curve)
save_csv(CURVE.round(5), 'ltr_identity_curve.csv', index=False)

if len(CURVE):
    hi = CURVE[CURVE.identity >= MIN_IDENTITY]
    curve_len = int(hi.length.max()) if len(hi) else 0
    print(f'  longest prefix/suffix at identity >= {MIN_IDENTITY}: '
          f'{curve_len:,} bp')
    if REPEAT_FOUND and curve_len and abs(curve_len - REP_LEN) > 25:
        warn(f'the curve ({curve_len}) and the seed extension ({REP_LEN}) '
             'disagree by more than 25 bp. Read the curve CSV before '
             'trusting either.')
    if not REPEAT_FOUND and curve_len:
        REP_LEN = curve_len
        rep5_start, rep3_start = 0, L_TOTAL - curve_len
        note(f'falling back to the curve: repeat length {REP_LEN}')


# %% ============================================================
# CELL 5 — WHERE THE TWO COPIES DIFFER
# ============================================================
hr('CELL 5 — diagnostic bases')

MM = pd.DataFrame(columns=['offset_in_repeat', 'pos_5prime', 'pos_3prime',
                           'base_5prime', 'base_3prime'])
IDENTICAL = None
if REP_LEN:
    rows = []
    for i in range(REP_LEN):
        x, y = SEQ[rep5_start + i], SEQ[rep3_start + i]
        if x == y:
            continue
        if x not in 'ACGT' or y not in 'ACGT':
            continue           # masked or ambiguous, not a usable difference
        rows.append({'offset_in_repeat': i,
                     'pos_5prime': rep5_start + i,
                     'pos_3prime': rep3_start + i,
                     'base_5prime': x, 'base_3prime': y})
    MM = pd.DataFrame(rows)
    IDENTICAL = len(MM) == 0
    pct = 100 * (1 - len(MM) / REP_LEN)
    print(f'  repeat length        : {REP_LEN:,} bp')
    print(f'  usable differences   : {len(MM)}')
    print(f'  identity             : {pct:.3f}%')
    save_csv(MM, 'ltr_mismatch_positions.csv', index=False)
    if IDENTICAL:
        note('the two copies are IDENTICAL over the repeat. No read lying '
             'wholly inside it can ever be placed to one copy, by any '
             'method. Position is unrecoverable; only gene-level counting '
             'is available, which the collapsed GTF already supports since '
             'both copies sit inside one feature.')
    else:
        print('\n  first differences:')
        print(MM.head(12).to_string(index=False))


# %% ============================================================
# CELL 6 — HOW MUCH OF THE REPEAT IS PLACEABLE BY A READ
# ============================================================
hr('CELL 6 — placeability inside the repeat')

place_rows = []
if REP_LEN:
    mm_off = MM.offset_in_repeat.to_numpy() if len(MM) else np.array([], int)
    for rl in READ_LENGTHS_TO_TEST:
        if rl >= REP_LEN:
            place_rows.append({'read_len': rl, 'starts_tested': 0,
                               'placeable': 0, 'pct_placeable': 100.0,
                               'longest_blind_run': 0,
                               'comment': 'read is longer than the repeat'})
            continue
        n_start = REP_LEN - rl + 1
        flags = np.zeros(n_start, dtype=bool)
        if mm_off.size:
            for s in range(n_start):
                lo, hi = s, s + rl
                flags[s] = bool(((mm_off >= lo) & (mm_off < hi)).any())
        blind, run, best = ~flags, 0, 0
        for v in blind:
            run = run + 1 if v else 0
            best = max(best, run)
        place_rows.append({
            'read_len': rl, 'starts_tested': int(n_start),
            'placeable': int(flags.sum()),
            'pct_placeable': round(100 * flags.mean(), 2),
            'longest_blind_run': int(best),
            'comment': 'a read is placeable when its window covers at least '
                       'one diagnostic base'})
PLACE = pd.DataFrame(place_rows)
if len(PLACE):
    print(PLACE.to_string(index=False))
    save_csv(PLACE, 'ltr_placeability_by_read_length.csv', index=False)


# %% ============================================================
# CELL 7 — U3 / R / U5 BY MOTIF (HEURISTIC, superseded by the pileup)
# ============================================================
hr('CELL 7 — U3 / R / U5 split, motif heuristic')

ltr5 = SEQ[rep5_start:rep5_start + REP_LEN] if REP_LEN else ''
tss_rel = polya_rel = None
tata_used = None

if ltr5:
    # TATA: take the LAST occurrence in the first two thirds of the LTR, which
    # is where the core promoter sits; earlier hits are usually enhancer noise.
    limit = int(len(ltr5) * 0.75)
    for motif in TATA_MOTIFS:
        idx = [m.start() for m in re.finditer(motif, ltr5[:limit])]
        if idx:
            tata_used = (motif, idx[-1])
            tss_rel = idx[-1] + TSS_OFFSET_FROM_TATA
            break
    pidx = [m.start() for m in re.finditer(POLYA_MOTIF, ltr5)]
    if tss_rel is not None:
        pidx = [i for i in pidx if i > tss_rel]
    if pidx:
        polya_rel = pidx[0] + POLYA_CLEAVAGE_OFFSET

if tata_used:
    print(f'  TATA motif       : {tata_used[0]} at offset {tata_used[1]} '
          f'in the LTR')
    print(f'  TSS (heuristic)  : LTR offset {tss_rel}, contig position '
          f'{rep5_start + tss_rel}')
else:
    warn('no TATA motif found in the 5\' LTR. U3 cannot be split here; take '
         'the cap from the 5\' pileup in 03c instead.')

if polya_rel is not None:
    print(f'  polyA signal     : {POLYA_MOTIF}, cleavage at LTR offset '
          f'{polya_rel}')
else:
    warn('no polyA signal found downstream of the TSS estimate.')

U3 = tss_rel if tss_rel is not None else None
R = (polya_rel - tss_rel) if (tss_rel is not None and polya_rel is not None) \
    else None
U5 = (REP_LEN - polya_rel) if polya_rel is not None else None
R_PLUS_U5 = (REP_LEN - U3) if U3 is not None else None

seg = pd.DataFrame([
    {'segment': 'LTR total', 'length': REP_LEN, 'basis': 'measured'},
    {'segment': 'U3', 'length': U3, 'basis': 'heuristic, TATA'},
    {'segment': 'R', 'length': R, 'basis': 'heuristic, TATA to polyA'},
    {'segment': 'U5', 'length': U5, 'basis': 'heuristic, polyA to LTR end'},
    {'segment': 'R + U5 (cap to repeat end)', 'length': R_PLUS_U5,
     'basis': 'heuristic, THE escape threshold'},
])
print()
print(seg.to_string(index=False))
save_csv(seg, 'ltr_segments_heuristic.csv', index=False)
note('the U3 / R / U5 split above is a motif heuristic. The authoritative '
     'cap position is the 5\' pileup edge measured in 03c. If they disagree, '
     'believe the reads.')


# %% ============================================================
# CELL 8 — THE ESCAPE ARITHMETIC
# ============================================================
hr('CELL 8 — can a capped read reach unique sequence?')

esc_rows = []
if R_PLUS_U5:
    for rl in READ_LENGTHS_TO_TEST:
        which = 'R1 transcript (150 - 41 technical)' if rl == READ_LEN - \
            R1_TECHNICAL else 'R2 full read'
        esc_rows.append({
            'read': which, 'read_len': rl, 'R_plus_U5': R_PLUS_U5,
            'escapes_from_cap': bool(rl > R_PLUS_U5),
            'bases_short': max(0, R_PLUS_U5 - rl) + 1 if rl <= R_PLUS_U5 else 0,
        })
    ESC = pd.DataFrame(esc_rows)
    print(ESC.to_string(index=False))
    save_csv(ESC, 'escape_by_read_length.csv', index=False)

    # Fragment-length thresholds. R2 reads the far end of the fragment, so
    # what matters is total insert, not read length.
    frag = pd.DataFrame([
        {'requirement': 'R2 touches unique sequence',
         'min_cDNA_insert_bp': R_PLUS_U5 + 1},
        {'requirement': 'R2 lies wholly in unique sequence',
         'min_cDNA_insert_bp': R_PLUS_U5 + READ_LEN},
    ])
    print()
    print(frag.to_string(index=False))
    save_csv(frag, 'fragment_length_requirements.csv', index=False)
    note('cross these two numbers against the library fragment size '
         'distribution to get the recoverable fraction BEFORE writing any '
         'rescue code. The TapeStation or Bioanalyzer trace from library '
         'prep is the direct source; TLEN on properly paired viral reads in '
         '03c is the fallback.')
else:
    warn('R + U5 is unknown, so the escape table cannot be built here. '
         '03c recomputes it from the measured cap.')

if REP_LEN and CASSETTE[1] <= L_TOTAL:
    print(f'\n  cassette starts {CASSETTE[0] - (rep5_start + REP_LEN):,} bp '
          f'downstream of the 5\' repeat end, in contig coordinates.')
    print('  In a spliced vpr mRNA the transcript distance is far shorter, '
          'leader plus acceptor, which is why a long fragment occasionally '
          'reaches it. That arm is not the target of this work.')


# %% ============================================================
# CELL 9 — FIGURE
# ============================================================
hr('CELL 9 — figure')

try:
    fig, axes = plt.subplots(2, 1, figsize=(20, 14),
                             gridspec_kw={'height_ratios': [2, 1]})

    ax = axes[0]
    ax.plot(CURVE.length, 100 * CURVE.identity, color=HEX['copy5'], lw=4)
    ax.axhline(100 * MIN_IDENTITY, color=HEX['grid'], lw=2.5, ls='--')
    if REP_LEN:
        ax.axvline(REP_LEN, color=HEX['copy3'], lw=4)
    ax.set_xlabel('prefix / suffix length compared (bp)')
    ax.set_ylabel('identity (%)')
    ax.grid(color=HEX['grid'], lw=1.0)
    ax.set_axisbelow(True)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    if REP_LEN:
        ax.text(0.98, 0.95, f'repeat {REP_LEN:,} bp', transform=ax.transAxes,
                ha='right', va='top', fontsize=34, color=HEX['text'])

    ax = axes[1]
    if REP_LEN:
        ax.axhspan(0, 1, xmin=0, xmax=1, color=HEX['shade'])
        if len(MM):
            ax.vlines(MM.offset_in_repeat, 0, 1, color=HEX['mm'], lw=2.5)
        ax.set_xlim(0, REP_LEN)
        if U3 is not None:
            ax.axvline(U3, color=HEX['copy3'], lw=4)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xlabel('position within the repeat (bp)')
    for sp in ('top', 'right', 'left'):
        ax.spines[sp].set_visible(False)
    lab = 'identical' if IDENTICAL else f'{len(MM)} diagnostic bases'
    ax.text(0.98, 0.88, lab, transform=ax.transAxes, ha='right', va='top',
            fontsize=34, color=HEX['text'])

    fig.tight_layout()
    save_fig(fig, 'F01b_ltr_repeat')
except Exception as e:                                          # noqa: BLE001
    warn(f'figure failed ({type(e).__name__}: {e}); tables are unaffected')


# %% ============================================================
# CELL 10 — SUMMARY
# ============================================================
hr('CELL 10 — summary')

summary = pd.DataFrame([{
    'contig': CONTIG_NAME,
    'contig_length': L_TOTAL,
    'repeat_found': bool(REP_LEN),
    'repeat_length': REP_LEN,
    'repeat5_start': rep5_start,
    'repeat5_end': rep5_start + REP_LEN,
    'repeat3_start': rep3_start,
    'repeat3_end': rep3_start + REP_LEN,
    'n_diagnostic_bases': int(len(MM)),
    'identity_pct': round(100 * (1 - len(MM) / REP_LEN), 4) if REP_LEN else None,
    'U3_heuristic': U3,
    'R_heuristic': R,
    'U5_heuristic': U5,
    'R_plus_U5_heuristic': R_PLUS_U5,
    'tss_contig_pos_heuristic': (rep5_start + tss_rel) if tss_rel is not None
                                else None,
    'r1_usable_transcript_bp': READ_LEN - R1_TECHNICAL,
    'read_len': READ_LEN,
}])
print(summary.T.to_string(header=False))
save_csv(summary, 'ltr_repeat_summary.csv', index=False)

with open(os.path.join(OUT_DIR, 'notes.txt'), 'w') as fh:
    fh.write('\n'.join(_notes) + '\n')

print()
if REP_LEN and R_PLUS_U5 and (READ_LEN - R1_TECHNICAL) <= R_PLUS_U5:
    print('  R1 CANNOT reach unique sequence from the cap. Only R2 can, and')
    print('  only when the fragment is long enough. Everything downstream')
    print('  should be mate-split on that basis.')
elif REP_LEN:
    print('  R1 may reach unique sequence. Check this against the measured')
    print('  cap in 03c before relying on it; the motif heuristic is weak.')

print(f'\n  outputs: {OUT_DIR}')
print('    ltr_repeat_summary.csv            read this first')
print('    ltr_mismatch_positions.csv        the only bases that can place a read')
print('    ltr_placeability_by_read_length.csv')
print('    ltr_segments_heuristic.csv        U3 / R / U5, motif based')
print('    escape_by_read_length.csv         the arithmetic')
print('    fragment_length_requirements.csv  what the library needs to deliver')
print('    ltr_identity_curve.csv            independent check on the length')
print('\n  Next: scripts/03c_viral_read_audit.py, which reads '
      'ltr_repeat_summary.csv')
hr('DONE — 01b_ltr_geometry.py')
