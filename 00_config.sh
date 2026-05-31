#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# 00_config.sh
# Global configuration for ONT ITS amplicon pipeline
# Intended usage:
#   source /path/to/00_config.sh
###############################################################################

# ----------------------------
# Required inputs
# ----------------------------
RUN_ID="${RUN_ID:-margAUGSNE}"

# Contains either:
#   - barcodeXX subfolders (each with fastq.gz), OR
#   - directly fastq.gz files
IN_FASTQ_DIR="${IN_FASTQ_DIR:-/mnt/c/Users/marga/OneDrive/Dators/SENES/seq/test-updated}"

# TSV mapping (must contain at least: file_name, long_sample_id_208, long_sample_id_232)
INDEX_TSV="${INDEX_TSV:-/mnt/c/Users/marga/OneDrive/Dators/SENES/seq/test-updated/index.tsv}"

# ----------------------------
# Output
# ----------------------------
OUTDIR="${OUTDIR:-${IN_FASTQ_DIR}/${RUN_ID}}"
LOGDIR="${LOGDIR:-${OUTDIR}/logs}"

# ----------------------------
# Compute
# ----------------------------
# New workstation: 8 logical threads available. Default to 6 for balanced I/O + CPU.
THREADS="${THREADS:-6}"

# ----------------------------
# Step 2: Chopper filters
# ----------------------------
CHOPPER_MINLEN="${CHOPPER_MINLEN:-250}"
CHOPPER_MAXLEN="${CHOPPER_MAXLEN:-1100}"

# Based on your run QC (median Q~19.5; only 9.5% >Q30), Q30 is usually too strict for ONT amplicons.
CHOPPER_Q="${CHOPPER_Q:-30}"

# ----------------------------
# Step 3: tag families (13–14 bp)
# ----------------------------
# Forward tags (5' start)
F208="ACAGTGCGTCCTG"
F208T="TACAGTGCGTCCTG"
F232="ACGATATGGTCAG"
F232T="TACGATATGGTCAG"

# Reverse tags (3' end)
R208="CGAGGACGCACTGT"
R208T="CGAGGACGCACTGTA"
R232="CGTGACCATATCGT"
R232T="CGTGACCATATCGTA"

# Cutadapt sensitivity:
#  - error rate ~0.15 approximates <=2 mismatches for 13–14 bp tags
#  - keep overlap high enough to avoid spurious matches
CUTADAPT_ERR="${CUTADAPT_ERR:-0.15}"
CUTADAPT_OVERLAP="${CUTADAPT_OVERLAP:-13}"

# cutadapt internal threads; keep <= THREADS
CUTADAPT_CORES="${CUTADAPT_CORES:-$THREADS}"

# no-indels is strongly recommended for barcode/tag matching
NO_INDELS="${NO_INDELS:-true}"
if [[ "$NO_INDELS" == "true" ]]; then
  CUTADAPT_NO_INDELS_FLAG="--no-indels"
else
  CUTADAPT_NO_INDELS_FLAG=""
fi

# ----------------------------
# Step 4: internal-primer chimera screen heuristic
# ----------------------------
INTERNAL_PRIMER_POS_CUTOFF="${INTERNAL_PRIMER_POS_CUTOFF:-35}"

# Primers (no tags/linkers)
ITS9="TACACACCGCCCGTCG"
# ITS4ngsUni (IUPAC, 5'->3' as used in PCR)
ITS4_IUPAC="CCTSCSCTTANTDATATGC"

# mismatches for fqgrep in reorient (if you still use fqgrep-like logic)
FQGREP_MISMATCHES="${FQGREP_MISMATCHES:-2}"

# ----------------------------
# NanoPlot (optional; scripts should skip if NanoPlot not found)
# ----------------------------
# NanoPlot >=1.46 deprecates "hex" under --plots. If you want hex bins, use --legacy hex.
NANOPLOT_OPTS="${NANOPLOT_OPTS:---N50 --loglength --plots dot kde}"
# For hex bins (legacy):
# NANOPLOT_LEGACY_HEX="${NANOPLOT_LEGACY_HEX:---legacy hex}"

###############################################################################
# Derived convenience paths (used by step scripts)
###############################################################################
mkdir -p "$OUTDIR" "$LOGDIR"