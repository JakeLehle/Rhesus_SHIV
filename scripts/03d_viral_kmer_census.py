#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
03d — Alignment-free viral k-mer census of the RAW FASTQs (READ-ONLY)
======================================================================

    in   /master/zwallis/WORKING/SC/10X_RAW/GEX_LIBRARY_{A..H}/*.fastq.gz
         pipeline_results/01_shiv_reference/SHIVAD8EO_V4fullN.fa
         pipeline_results/03c_viral_read_audit/viral_records.csv   (optional)
    out  pipeline_results/03d_viral_kmer_census/

Zoey's FASTQs are read-only and are only ever read. Nothing is written
outside OUT_DIR.


WHY THIS EXISTS, AND WHY IT USES NO ALIGNER
--------------------------------------------
Every viral count this project has ever produced came through Cell Ranger,
which means through STAR, a GTF, a MAPQ rule and a counting rule. 03c then
audited those counts with `samtools view <bam> <contig>`, which is a REGION
query and can only ever return reads that already carry a coordinate on the
viral contig. It could not see an unmapped read, a read sent to a host locus,
or a read STAR dropped before writing. So every number we have is conditional
on the aligner having already agreed the read was viral.

Library H holds 401,455,814 records of which 270,489,440 are unmapped, which
is 67.4%. Against that pool, 952 records on the viral contig is roughly two
per million in a necropsy lymph node from four infected animals. That is not
a plausible biological number for the reservoir compartment, and this
project's own learnings already record that STAR's length filters discard a
large fraction of genuine short viral reads in a combined host and viral
reference.

This script answers the only question that settles it. How much viral
sequence is PRESENT in the raw data, before any aligner has an opinion.

It greps the raw FASTQs for exact k-mers taken from the contig itself. No
alignment, no reference index, no GTF, no MAPQ, no counting rule. The result
is a hard upper bound on viral reads present, and the gap between that bound
and the 877 pairs 03c found is the size of what the pipeline is losing.


THE FALSE-POSITIVE FLOOR IS BUILT IN
-------------------------------------
Libraries A, B and C hold only pre-infection and uninfected-control material,
so a viral k-mer hit in them is noise by construction. They are carried at
full depth for exactly that reason and they calibrate everything else.

Two sources of expected low-level signal there, neither of which is
contamination of the biology:
  * index hopping. All eight libraries ran on flowcell 23552KLT4, so a small
    number of H reads land in A.
  * a 25-mer matching by chance. At k=25 the expectation across 4e8 reads is
    far below one, so chance is not a real channel; it is reported anyway.

Library G is NOT a negative. It is necropsy PBMC from four infected animals.
It has been used as one elsewhere in this pipeline and that is a separate
correction.


WHAT THE SAMPLED PASS OF 2026-11-17 ESTABLISHED, AND WHY STRIDE IS NOW 1
-------------------------------------------------------------------------
A shakedown at 20M reads per library and mate, k=25 STRIDE=50, returned a
floor of essentially zero (A and B at 0, C at 1 hit per mate in 20M reads),
library G at 0, and H at 161 R1 and 85 R2 hits. Three things came out of it.

1. STRIDE 50 IS BLIND TO EXACTLY THE READS WE ARE HUNTING. A read that is
   entirely viral contains two or three grid k-mers and is caught reliably.
   A read carrying only 40 bases of viral sequence, which is what a short
   alignment dropped by STAR's length filter looks like, contains a complete
   grid 25-mer roughly 30% of the time. The census was least sensitive to
   the population the whole exercise is about. STRIDE is now 1.

2. STRIDE 1 ALSO FIXES THE SEQUENCING-ERROR LOSS. metrics_summary.csv for
   library H reports Q30 of 0.774 on RNA read 2 against 0.924 on read 1. An
   exact 25-mer needs 25 consecutive correct bases, so R2's lower quality
   suppresses matches, which is the likeliest reason R2 returned 85 hits to
   R1's 161 despite carrying 150 bases of transcript to R1's 109. At stride
   1 a read needs only ONE error-free 25-mer window anywhere along it.

3. THE SCALING IN CELL 8 WAS WRONG TWICE. It first divided sampled hits by
   full-depth placed records, which is why library H printed a ratio of 0.3,
   below 1, which is impossible: you cannot place more reads on a contig
   than contain the sequence. The correction then used the BAM record count
   (401,455,814), which is also wrong, because that BAM carries the Antibody
   Capture library as well. The GEX library is 110,582,204 reads. Cell 3 now
   reads the true per-library depth out of metrics_summary.csv and Cell 8
   scales against it.

Also settled, so it is not chased again: the 270,489,440 unmapped records in
library H's BAM are not failed GEX reads. GEX maps 64.4% to genome and 51.7%
confidently to transcriptome. The unmapped bulk is the 100,849,643 Antibody
Capture reads in the same BAM, which are feature barcodes and never align to
a genome. That is expected and is not a pipeline defect.

Worth carrying forward although this script cannot act on it: GEX sequencing
saturation in H is 0.284, so the existing library is far from exhausted and
deeper sequencing of material already in hand would raise viral molecule
counts close to linearly.


WHAT THIS DOES NOT DO
---------------------
A k-mer hit says the read CONTAINS viral sequence. It does not say the read
is countable, that it carries a usable cell barcode, or that the molecule
came from an infected cell rather than from ambient RNA. Those are the next
questions and they are not this script's job. This script sizes the prize.

It also cannot distinguish a genuine SHIV read from a read of a macaque
endogenous retroviral locus that happens to share a 25-mer. The per-k-mer
table exists so that any k-mer behaving differently from its neighbours can
be spotted and checked, and the host homology BLAST settles it properly.


DROPPED, RECORDED SO IT IS NOT RELITIGATED
------------------------------------------
* Pure-Python scanning of the FASTQs. At 4e8 reads per library that is hours
  per library. grep -F builds an Aho-Corasick automaton over all patterns and
  makes ONE pass in C. Python only ever sees the matched lines, which is a
  small set.
* Counting k-mer hits in R1's first 41 bases. Those are cell barcode, UMI and
  TSO, not transcript. R1 is scanned whole because trimming per read costs
  more than it saves, but a hit inside the technical region would be a 25-mer
  coincidence and the per-position table would show it.

Environment
-----------
  source ~/anaconda3/bin/activate && conda activate sc_pre

Author: Jake Lehle
Date:   November 2026
"""

# %% ============================================================
# CELL 1 — CONFIGURATION (every tunable lives here)
# ============================================================
import os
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
FASTQ_ROOT = '/master/zwallis/WORKING/SC/10X_RAW'
FASTQ_DIR_FMT = os.path.join(FASTQ_ROOT, 'GEX_LIBRARY_{lib}')

FASTA_CANDIDATES = [
    os.path.join(WORKDIR, 'pipeline_results', '01_shiv_reference',
                 'SHIVAD8EO_V4fullN.fa'),
    '/master/jlehle/WORKING/SC/REF/SHIVAD8EO.fna',
]
AUDIT_CSV = os.path.join(WORKDIR, 'pipeline_results', '03c_viral_read_audit',
                         'viral_records.csv')
MULTI_DIR = os.path.join(WORKDIR, 'pipeline_results', '03_cellranger_multi')
# Used only to read the true GEX depth per library out of metrics_summary.csv.
LIB_NAME = {
    'A': 'SHIV_Pre_PBMC',             'B': 'SHIV_Pre_LN',
    'C': 'SHIV_Pre_PBMC_IndianMixed', 'D': 'SHIV_21DPI_Pre_LN_Mixed',
    'E': 'SHIV_21DPI_PBMC',           'F': 'SHIV_21DPI_NonInf_LN_Mixed',
    'G': 'SHIV_Necropsy_PBMC',        'H': 'SHIV_Necropsy_LN',
}
GEOM_CSV = os.path.join(WORKDIR, 'pipeline_results', '01b_ltr_geometry',
                        'ltr_repeat_summary.csv')

OUT_DIR = os.path.join(WORKDIR, 'pipeline_results', '03d_viral_kmer_census')
HIT_DIR = os.path.join(OUT_DIR, 'hits')
FIG_DIR = os.path.join(OUT_DIR, 'figures')

LIBRARIES = list('ABCDEFGH')
NEGATIVE_LIBS = ['A', 'B', 'C']        # pre-infection / uninfected only
# G is necropsy PBMC from infected animals. It is NOT a negative.

# --- k-mer design ----------------------------------------------------------
K = 25            # 4^25 ~ 1.1e15
# STRIDE 1 means a read is caught if it holds ANY 25 contiguous viral bases,
# wherever they sit and however the rest of the read is mangled. That is the
# whole point: partial viral reads and error-bearing reads both survive it.
# Chance arithmetic at stride 1: ~7.6e11 k-mer positions across the dataset
# against ~20,500 patterns over a 1.1e15 space gives roughly 14 expected
# random hits in total, against a measured floor of ~0. The negative
# libraries measure this directly rather than relying on the estimate.
STRIDE = 1
# ESCAPE HATCH. Stride 1 gives ~20,400 patterns and GNU grep's multi-pattern
# matcher can slow down on a set that size. If Cell 4 is still running after
# a few hours per library, raise STRIDE to 5. That cuts the pattern set
# fivefold and costs almost nothing: a read then needs 29 contiguous viral
# bases instead of 25 to be caught. Do NOT go back to 50.
SKIP_AMBIGUOUS = True     # drop any k-mer overlapping the 34 N cassette

# --- which mates to scan ---------------------------------------------------
# R2 is the full 150 bp of transcript and is the sensitive read. R1 carries
# 41 bases of CB, UMI and TSO first, so it is scanned second.
SCAN_R2 = True
SCAN_R1 = True

# --- sampling --------------------------------------------------------------
# The shakedown is done (2026-11-17, see the header). This is now the full
# census. Set to a number only to re-shake after changing paths or patterns;
# a sampled run scales its numbers against the GEX depth read from
# metrics_summary.csv and flags every row as sampled.
SAMPLE_READS = 0                   # 0 = every read

# --- parallelism -----------------------------------------------------------
# One worker per library. Each worker is one zcat piped into one grep, so the
# cost is mostly decompression. Do not exceed the cores requested in SLURM.
MAX_WORKERS = 8
PREFER_PIGZ = True                 # falls back to zcat when absent

# --- figure conventions ----------------------------------------------------
FIG_DPI = 300
HEX = {
    'r1': '#2C6E9B', 'r2': '#C4453C', 'neg': '#B8B8B8',
    'grid': '#D8D8D8', 'acc': '#E8A33D', 'text': '#222222',
}
plt.rcParams.update({
    'font.size': 28, 'axes.titlesize': 34, 'axes.labelsize': 30,
    'xtick.labelsize': 24, 'ytick.labelsize': 24, 'legend.fontsize': 24,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

for d in (OUT_DIR, HIT_DIR, FIG_DIR):
    os.makedirs(d, exist_ok=True)
pd.set_option('display.width', 240)
pd.set_option('display.max_columns', 60)
pd.set_option('display.max_rows', 400)

_notes = []


def hr(t):
    print('\n' + '=' * 92)
    print(t)
    print('=' * 92, flush=True)


def note(msg):
    print(f'  NOTE  {msg}', flush=True)
    _notes.append(msg)


def warn(msg):
    print(f'  WARN  {msg}', flush=True)
    _notes.append('WARN: ' + msg)


def save_csv(df, name, index=True):
    p = os.path.join(OUT_DIR, name)
    try:
        df.to_csv(p, index=index, lineterminator='\n')
        print(f'    wrote {p}', flush=True)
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


_COMP = str.maketrans('ACGTN', 'TGCAN')


def revcomp(s):
    return s.translate(_COMP)[::-1]


# %% ============================================================
# CELL 2 — BUILD THE K-MER SET FROM THE CONTIG
# ============================================================
hr('CELL 2 — k-mers')

FASTA = next((p for p in FASTA_CANDIDATES if os.path.exists(p)), None)
if FASTA is None:
    raise SystemExit('No contig found. Looked for:\n  ' +
                     '\n  '.join(FASTA_CANDIDATES))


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
print(f'  contig : {CONTIG_NAME}  ({len(SEQ):,} bp)  from {FASTA}')

REP5 = REP3 = None
if os.path.exists(GEOM_CSV):
    g = pd.read_csv(GEOM_CSV).iloc[0]
    if int(g.get('repeat_length') or 0):
        REP5 = (int(g['repeat5_start']), int(g['repeat5_end']))
        REP3 = (int(g['repeat3_start']), int(g['repeat3_end']))
        print(f'  repeat : [{REP5[0]}, {REP5[1]}) and [{REP3[0]}, {REP3[1]}) '
              'from 01b')
else:
    warn('no 01b geometry, so k-mers cannot be labelled LTR against body')

rows = []
for pos in range(0, len(SEQ) - K + 1, STRIDE):
    kmer = SEQ[pos:pos + K]
    if SKIP_AMBIGUOUS and any(c not in 'ACGT' for c in kmer):
        continue
    zone = 'body'
    if REP5 and REP5[0] <= pos and pos + K <= REP5[1]:
        zone = 'repeat_5prime'
    elif REP3 and REP3[0] <= pos and pos + K <= REP3[1]:
        zone = 'repeat_3prime'
    rows.append({'kmer_id': f'K{pos:05d}', 'pos': pos, 'zone': zone,
                 'fwd': kmer, 'rev': revcomp(kmer)})
KMERS = pd.DataFrame(rows)

# A k-mer occurring twice in the contig is an LTR k-mer and cannot localise a
# hit. It still counts the read as viral, which is all this script claims.
KMERS['occurrences_in_contig'] = [SEQ.count(k) for k in KMERS.fwd]
dup = int((KMERS.occurrences_in_contig > 1).sum())

print(f'  k = {K}, stride = {STRIDE}')
print(f'  k-mers built : {len(KMERS):,}')
print(f'  by zone      : {dict(Counter(KMERS.zone))}')
print(f'  occurring twice in the contig (LTR): {dup}')
save_csv(KMERS, 'kmers.csv', index=False)

PATTERN_FILE = os.path.join(OUT_DIR, 'kmer_patterns.txt')
with open(PATTERN_FILE, 'w') as fh:
    for r in KMERS.itertuples():
        fh.write(r.fwd + '\n')
        fh.write(r.rev + '\n')
print(f'  patterns (forward + reverse complement): {2 * len(KMERS):,}')
print(f'    wrote {PATTERN_FILE}')

LOOKUP = {}
for r in KMERS.itertuples():
    LOOKUP[r.fwd] = (r.kmer_id, r.pos, r.zone, 'fwd')
    LOOKUP[r.rev] = (r.kmer_id, r.pos, r.zone, 'rev')


# %% ============================================================
# CELL 3 — DISCOVER THE RAW FASTQs
# ============================================================
hr('CELL 3 — raw FASTQs')

DECOMP = 'zcat'
if PREFER_PIGZ and shutil.which('pigz'):
    DECOMP = 'pigz -dc'
print(f'  decompressor: {DECOMP}')
if shutil.which('grep') is None:
    raise SystemExit('  STOP: no grep on PATH.')

jobs = []
for lib in LIBRARIES:
    d = FASTQ_DIR_FMT.format(lib=lib)
    if not os.path.isdir(d):
        warn(f'library {lib}: {d} not found')
        continue
    for mate, want in (('R1', SCAN_R1), ('R2', SCAN_R2)):
        if not want:
            continue
        files = sorted(glob.glob(os.path.join(d, f'*_{mate}_*.fastq.gz')))
        if not files:
            warn(f'library {lib} {mate}: no FASTQs under {d}')
            continue
        jobs.append({'library': lib, 'mate': mate, 'n_files': len(files),
                     'files': files})

if not jobs:
    raise SystemExit(f'  STOP: no FASTQs found under {FASTQ_ROOT}')

JOBS = pd.DataFrame([{k: v for k, v in j.items() if k != 'files'}
                     for j in jobs])
print(JOBS.to_string(index=False))
save_csv(JOBS, 'fastq_inventory.csv', index=False)

# --- true GEX depth per library -------------------------------------------
# NOT the BAM record count. That BAM also carries the Antibody Capture
# library, which is ~100M feature-barcode reads that never align to a genome,
# so using it inflates the denominator by roughly 3.6x and makes a sampled
# run look as though the aligner found more than exists.
print('\n  GEX depth from metrics_summary.csv:')
DEPTH = {}
for lib, sample in LIB_NAME.items():
    p = os.path.join(MULTI_DIR, sample, 'outs', 'per_sample_outs', sample,
                     'metrics_summary.csv')
    if not os.path.exists(p):
        warn(f'library {lib}: {p} not found; depth unknown')
        continue
    try:
        m = pd.read_csv(p)
        sel = m[(m['Library Type'] == 'Gene Expression') &
                (m['Metric Name'] == 'Number of reads')]
        if len(sel):
            v = str(sel['Metric Value'].iloc[0]).replace(',', '')
            DEPTH[lib] = int(float(v))
            print(f'    {lib}: {DEPTH[lib]:,} GEX reads per mate')
        else:
            warn(f'library {lib}: no Gene Expression read count in metrics')
    except Exception as e:                                      # noqa: BLE001
        warn(f'library {lib}: metrics unreadable ({type(e).__name__}: {e})')
if not DEPTH:
    warn('no library depths recovered. A sampled run cannot be scaled to '
         'full depth and Cell 8 will say so rather than printing a ratio.')

if SAMPLE_READS:
    note(f'SAMPLE_READS = {SAMPLE_READS:,}. This is a shakedown run, not the '
         'census. Counts are scaled in the report and flagged as sampled. '
         'Set SAMPLE_READS = 0 for the real pass.')


# %% ============================================================
# CELL 4 — ONE PASS PER LIBRARY AND MATE
# ============================================================
hr('CELL 4 — scanning')

# Sequence lines only (NR % 4 == 2), then one Aho-Corasick pass in C.
#
# awk does the counting in its own END block rather than through a
# `tee >(wc -l)` process substitution. The substitution version races: the
# parent can exit before wc has flushed, which silently yields a zero or
# truncated read count. awk's END runs even on an early `exit`, so the
# sampled and full paths both report honestly.
def build_cmd(files, hit_path, count_path):
    cat = ' '.join(f'{DECOMP} {f!r};' for f in files)
    prog = ('NR % 4 == 2 { n++; print; if (LIM > 0 && n >= LIM) exit } '
            'END { print n+0 > CF }')
    return (
        f"( {cat} ) 2>/dev/null"
        f" | awk -v LIM={int(SAMPLE_READS)} -v CF={count_path!r} {prog!r}"
        f" | grep -F -f {PATTERN_FILE!r} > {hit_path!r}; exit 0"
    )


procs = []
for j in jobs:
    hit = os.path.join(HIT_DIR, f'{j["library"]}_{j["mate"]}_hits.txt')
    cnt = os.path.join(HIT_DIR, f'{j["library"]}_{j["mate"]}_nreads.txt')
    cmd = build_cmd(j['files'], hit, cnt)
    j['hit_path'], j['count_path'] = hit, cnt
    while len([p for p in procs if p.poll() is None]) >= MAX_WORKERS:
        for p in procs:
            if p.poll() is None:
                p.wait()
                break
    print(f'  launch {j["library"]} {j["mate"]} ({j["n_files"]} file(s))',
          flush=True)
    procs.append(subprocess.Popen(['bash', '-c', cmd]))

for p in procs:
    p.wait()
print('\n  all scans finished', flush=True)


# %% ============================================================
# CELL 5 — COUNT THE HITS
# ============================================================
hr('CELL 5 — hits per library')

res = []
for j in jobs:
    n_reads = 0
    try:
        with open(j['count_path']) as fh:
            n_reads = int(fh.read().strip() or 0)
    except Exception:                                           # noqa: BLE001
        warn(f'{j["library"]} {j["mate"]}: read count unavailable')
    n_hits = 0
    if os.path.exists(j['hit_path']):
        with open(j['hit_path']) as fh:
            for n_hits, _ in enumerate(fh, 1):
                pass
    res.append({'library': j['library'], 'mate': j['mate'],
                'reads_scanned': n_reads, 'kmer_hits': n_hits,
                'hits_per_million': round(1e6 * n_hits / n_reads, 3)
                if n_reads else np.nan,
                'is_negative_lib': j['library'] in NEGATIVE_LIBS,
                'sampled': bool(SAMPLE_READS)})

CENSUS = pd.DataFrame(res).sort_values(['library', 'mate'])
print(CENSUS.to_string(index=False))
save_csv(CENSUS, 'kmer_census_by_library.csv', index=False)


# %% ============================================================
# CELL 6 — THE FALSE-POSITIVE FLOOR
# ============================================================
hr('CELL 6 — floor from the uninfected libraries')

neg = CENSUS[CENSUS.is_negative_lib]
pos = CENSUS[~CENSUS.is_negative_lib]
FLOOR = float(neg.hits_per_million.max()) if len(neg) else np.nan

if len(neg):
    print(f'  negatives {NEGATIVE_LIBS}, pre-infection and control only:')
    print(neg[['library', 'mate', 'reads_scanned', 'kmer_hits',
               'hits_per_million']].to_string(index=False))
    print(f'\n  floor, worst negative: {FLOOR:.3f} hits per million')
    note('a hit in a negative is index hopping off flowcell 23552KLT4 or a '
         'chance 25-mer, not biology. Subtract this floor before quoting any '
         'recovery figure.')
else:
    warn('no negative libraries scanned, so there is no floor and no '
         'recovery figure should be quoted')

if len(pos) and np.isfinite(FLOOR):
    e = pos.copy()
    e['excess_per_million'] = (e.hits_per_million - FLOOR).round(3)
    e['excess_reads'] = (e.excess_per_million * e.reads_scanned / 1e6).round(0)
    e.loc[e.excess_reads < 0, 'excess_reads'] = 0
    print('\n  above the floor:')
    print(e[['library', 'mate', 'hits_per_million', 'excess_per_million',
             'excess_reads']].to_string(index=False))
    save_csv(e, 'kmer_excess_over_floor.csv', index=False)
    G = e[e.library == 'G']
    if len(G) and (G.excess_reads > 0).any():
        note('library G shows viral k-mers above the floor. G is necropsy '
             'PBMC from four infected animals and 03c found ZERO records on '
             'the contig there, so any excess is sequence the aligner never '
             'placed.')


# %% ============================================================
# CELL 7 — WHERE ON THE CONTIG DO THE HITS COME FROM
# ============================================================
hr('CELL 7 — hits by contig position')

# Attribution runs through `grep -o` rather than a Python substring loop.
# The loop was 410 patterns against every hit line, which is fine on a few
# hundred hits and quadratic misery on a few million. grep -o does the same
# work with one automaton in C, and it only ever reads the (small) hits file,
# never the FASTQs again.
KMETA = {r.kmer_id: (int(r.pos), r.zone) for r in KMERS.itertuples()}

per_kmer = []
for j in jobs:
    hp = j['hit_path']
    if not os.path.exists(hp) or os.path.getsize(hp) == 0:
        continue
    out = subprocess.run(
        ['bash', '-c',
         f'grep -o -F -f {PATTERN_FILE!r} {hp!r} | sort | uniq -c'],
        capture_output=True, text=True).stdout
    c = Counter()
    for line in out.split('\n'):
        line = line.strip()
        if not line:
            continue
        n, _, kmer = line.partition(' ')
        meta = LOOKUP.get(kmer.strip())
        if meta is None:
            continue
        try:
            c[meta[0]] += int(n)
        except ValueError:
            continue
    for kid, n in c.items():
        pos, zone = KMETA[kid]
        per_kmer.append({'library': j['library'], 'mate': j['mate'],
                         'kmer_id': kid, 'pos': pos, 'zone': zone,
                         'hits': n})

PERK = pd.DataFrame(per_kmer)
if PERK.empty:
    note('no k-mer hits anywhere. If this holds on a full, unsampled run then '
         'the viral sequence genuinely is not in the raw data and the assay, '
         'not the pipeline, is the limit. That would be a real result and it '
         'closes the recovery question.')
else:
    save_csv(PERK, 'kmer_hits_by_position.csv', index=False)
    note('at STRIDE 1 these are k-mer OCCURRENCES, not reads. One 150 bp '
         'viral read contributes several non-overlapping 25-mers, so this '
         'table is a coverage profile along the contig and its totals are '
         'larger than the read counts in Cell 5. Read it for shape, not '
         'for magnitude.')
    byzone = PERK.groupby(['library', 'zone']).hits.sum().unstack(fill_value=0)
    print('  k-mer occurrences by zone:')
    print(byzone.to_string())
    save_csv(byzone, 'kmer_hits_by_zone.csv')

    # Binned profile. At stride 1 the per-k-mer table is 10k rows of mostly
    # ones, so the readable summary is a coverage track.
    PROF_BIN = 100
    prof = (PERK.assign(bin=(PERK.pos // PROF_BIN) * PROF_BIN)
            .groupby(['library', 'bin']).hits.sum().reset_index())
    save_csv(prof, 'kmer_coverage_profile.csv', index=False)
    tot_prof = (prof.groupby('bin').hits.sum().reset_index()
                .sort_values('hits', ascending=False))
    print(f'\n  top 15 contig bins ({PROF_BIN} bp) by k-mer occurrences:')
    print(tot_prof.head(15).to_string(index=False))

    top = (PERK.groupby(['kmer_id', 'pos', 'zone']).hits.sum()
           .reset_index().sort_values('hits', ascending=False))
    save_csv(top, 'kmer_hits_total.csv', index=False)
    note('a single k-mer far above its neighbours is suspect. It may sit in a '
         'region shared with a macaque endogenous retroviral locus rather '
         'than being more abundant. The host homology BLAST settles that; '
         'until then treat an outlier k-mer as unproven.')


# %% ============================================================
# CELL 8 — THE GAP AGAINST WHAT THE PIPELINE PLACED
# ============================================================
hr('CELL 8 — census against the aligner')

placed = None
if os.path.exists(AUDIT_CSV):
    a = pd.read_csv(AUDIT_CSV)
    placed = (a[~a.secondary].groupby('library').size()
              .rename('records_on_contig'))
    print('  records Cell Ranger placed on the contig (03c):')
    print(placed.to_string())
else:
    warn(f'{AUDIT_CSV} not found, so the gap cannot be computed here')

if placed is not None and not CENSUS.empty:
    k = (CENSUS.groupby('library')
         .agg(kmer_hits=('kmer_hits', 'sum'),
              reads_scanned=('reads_scanned', 'sum')))
    # Both mates were scanned, so full depth for the comparison is twice the
    # per-mate GEX read count, matching records_on_contig which also counts
    # each mate separately.
    k['gex_reads_per_mate'] = [DEPTH.get(i, np.nan) for i in k.index]
    k['full_depth_records'] = 2 * k.gex_reads_per_mate
    k['scale_factor'] = (k.full_depth_records /
                         k.reads_scanned.replace(0, np.nan)).round(3)
    # A full run has already scanned everything, so the factor is ~1 and the
    # scaling is a no-op. It only bites on a sampled run.
    k['kmer_hits_full_depth'] = (k.kmer_hits * k.scale_factor).round(0)
    cmp_ = k.join(placed, how='left').fillna({'records_on_contig': 0})
    cmp_['ratio_kmer_to_placed'] = (
        cmp_.kmer_hits_full_depth /
        cmp_.records_on_contig.replace(0, np.nan)).round(2)
    print('\n  k-mer hits against records placed, both scaled to full depth:')
    print(cmp_.to_string())
    save_csv(cmp_, 'census_vs_aligner.csv')
    note('ratio_kmer_to_placed is the headline and BOTH sides are now at '
         'full depth. Near 1 means the aligner found essentially everything '
         'present and the low viral count is real biology. Above 1 is the '
         'size of what the pipeline is discarding. It is an upper bound on '
         'recovery rather than an estimate of it, because a read containing '
         'viral sequence still has to carry a usable barcode and still has '
         'to be told apart from ambient.')
    bad = cmp_[cmp_.ratio_kmer_to_placed < 0.9]
    if len(bad):
        warn('a ratio below 1 is impossible, since a read cannot be placed '
             'on the contig without containing the sequence. If it appears '
             f'for {list(bad.index)}, the depth or the scan is wrong, not '
             'the biology. Check gex_reads_per_mate against '
             'metrics_summary.csv before reading anything else in this '
             'table.')


# %% ============================================================
# CELL 9 — FIGURE
# ============================================================
hr('CELL 9 — figure')

try:
    if not CENSUS.empty:
        fig, ax = plt.subplots(figsize=(20, 11))
        w = 0.38
        libs = sorted(CENSUS.library.unique())
        idx = np.arange(len(libs))
        for i, (mate, col) in enumerate((('R1', HEX['r1']),
                                         ('R2', HEX['r2']))):
            d = (CENSUS[CENSUS.mate == mate]
                 .set_index('library').reindex(libs))
            if d.hits_per_million.notna().any():
                ax.bar(idx + (i - 0.5) * w, d.hits_per_million.fillna(0),
                       w, color=col, label=mate, edgecolor='white', lw=2)
        if np.isfinite(FLOOR):
            ax.axhline(FLOOR, color=HEX['acc'], lw=4, ls='--')
        ax.set_xticks(idx)
        ax.set_xticklabels(libs)
        ax.set_ylabel('viral k-mer hits per million reads')
        ax.legend(frameon=False)
        ax.grid(axis='y', color=HEX['grid'], lw=1.0)
        ax.set_axisbelow(True)
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
        tag = 'sampled' if SAMPLE_READS else 'full'
        ax.text(0.98, 0.95, tag, transform=ax.transAxes, ha='right',
                va='top', fontsize=34, color=HEX['text'])
        fig.tight_layout()
        save_fig(fig, 'F03d_kmer_census')
except Exception as e:                                          # noqa: BLE001
    warn(f'figure failed ({type(e).__name__}: {e}); tables are unaffected')


# %% ============================================================
# CELL 10 — VERDICT
# ============================================================
hr('CELL 10 — verdict')

with open(os.path.join(OUT_DIR, 'notes.txt'), 'w') as fh:
    fh.write('\n'.join(_notes) + '\n')

if SAMPLE_READS:
    print(f'  SAMPLED RUN, {SAMPLE_READS:,} reads per library and mate.')
    print('  Treat every number above as a shakedown. Set SAMPLE_READS = 0')
    print('  and resubmit for the census.')
    print()

tot = int(CENSUS.kmer_hits.sum()) if not CENSUS.empty else 0
print(f'  total viral k-mer hits across all scans: {tot:,}')
if placed is not None:
    print(f'  records Cell Ranger placed on the contig: '
          f'{int(placed.sum()):,}')

print()
print('  Reading this result:')
print('    hits at or near the floor in every library  -> the virus is not')
print('      in the raw data, the assay is the limit, and the recovery line')
print('      closes. That is a real finding and it is publishable as one.')
print('    hits far above the floor in D, E, F, H      -> the sequence is')
print('      present and the pipeline is discarding it. The uT reason codes')
print('      on the unmapped records say which filter, and the viral-only')
print('      STARsolo pass recovers it.')
print()
print('  Either way this is the first viral number in this project that owes')
print('  nothing to an aligner.')

print(f'\n  outputs: {OUT_DIR}')
print('    census_vs_aligner.csv         read this first')
print('    kmer_census_by_library.csv    hits per library and mate')
print('    kmer_excess_over_floor.csv    after the negative-library floor')
print('    kmer_hits_by_position.csv     which part of the contig')
print('    hits/                         the matched sequences themselves')
hr('DONE — 03d_viral_kmer_census.py')
