#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# 02_tag_demux_its_tags_minimal.sh
#
# Minimal-disk demultiplexing of ONT ITS amplicons by internal PCR tags (208/232).
# Keeps ONLY:
#   - OUTDIR/demux/*.fastq.gz
#   - OUTDIR/summary_demux_tags.txt
#
# No tmp/, no unknown/, no logs/ unless you explicitly enable them.
###############################################################################

#####################################
# User-configurable parameters
#####################################

INDIR="/mnt/c/Users/marga/OneDrive/Dators/SENES/seq/test-updated/margAUGSNE/1_QC"
INDEX_TSV="/mnt/c/Users/marga/OneDrive/Dators/SENES/scripts/test-updated/index.tsv"
OUTDIR="/mnt/c/Users/marga/OneDrive/Dators/SENES/seq/test-updated/2_QC_demultiplexed"

THREADS=6

ERROR_RATE="0.15"
NO_INDELS="--no-indels"
OVERLAP="13"

# Restart behavior
SKIP_EXISTING="${SKIP_EXISTING:-true}"   # if true: skip when expected outputs already exist

# Disk behavior
KEEP_DEBUG_ARTIFACTS="${KEEP_DEBUG_ARTIFACTS:-false}"  # if true: keep tmp + unknown + logs
KEEP_UNKNOWN_FWD="${KEEP_UNKNOWN_FWD:-false}"          # if true: keep unknown_fwd outputs (requires KEEP_DEBUG_ARTIFACTS=true)

#####################################
# Tag definitions
#####################################

F208="ACAGTGCGTCCTG"
F208T="TACAGTGCGTCCTG"
F232="ACGATATGGTCAG"
F232T="TACGATATGGTCAG"

R208="CGAGGACGCACTGT"
R208T="CGAGGACGCACTGTA"
R232="CGTGACCATATCGT"
R232T="CGTGACCATATCGTA"

#####################################
# Helpers
#####################################

log() { printf "[%s] %s\n" "$(date '+%F %T')" "$*" >&2; }
die() { printf "ERROR: %s\n" "$*" >&2; exit 1; }
need_cmd() { command -v "$1" >/dev/null 2>&1 || die "Missing required command: $1"; }

# Count reads in gz FASTQ
count_fastq_gz_reads() {
  local f="$1"
  [[ -s "$f" ]] || { echo 0; return; }
  if command -v pigz >/dev/null 2>&1; then
    pigz -dc -p "$THREADS" "$f" | awk 'END{print NR/4}'
  else
    gzip -dc "$f" | awk 'END{print NR/4}'
  fi
}

# Concatenate gz members safely (multi-member gzip stream)
gz_cat() {
  local out="$1"; shift
  : > "$out"
  for f in "$@"; do
    [[ -s "$f" ]] && cat "$f" >> "$out"
  done
}

# Write valid empty gzip
make_empty_gz() {
  local out="$1"
  if command -v pigz >/dev/null 2>&1; then
    printf "" | pigz -c > "$out"
  else
    printf "" | gzip -c > "$out"
  fi
}

#####################################
# Main
#####################################

need_cmd cutadapt

[[ -d "$INDIR" ]] || die "INDIR not found: $INDIR"
[[ -f "$INDEX_TSV" ]] || die "INDEX_TSV not found: $INDEX_TSV"

mkdir -p "$OUTDIR/demux"

# Optional debug dirs (only if enabled)
if [[ "$KEEP_DEBUG_ARTIFACTS" == "true" ]]; then
  mkdir -p "$OUTDIR"/{logs,tmp}
  if [[ "$KEEP_UNKNOWN_FWD" == "true" ]]; then
    mkdir -p "$OUTDIR/unknown"
  fi
fi

# Load mapping: file_name -> long_sample_id_208 / long_sample_id_232
declare -A MAP_208
declare -A MAP_232

log "Reading index TSV: $INDEX_TSV"
header_line="$(head -n 1 "$INDEX_TSV")"
header_line="${header_line%\"}"; header_line="${header_line#\"}"

col_file=$(printf "%s\n" "$header_line" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="file_name") print i}')
col_208=$(printf "%s\n" "$header_line" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="long_sample_id_208") print i}')
col_232=$(printf "%s\n" "$header_line" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="long_sample_id_232") print i}')

[[ -n "${col_file:-}" ]] || die "Could not find column 'file_name' in INDEX_TSV header"
[[ -n "${col_208:-}"  ]] || die "Could not find column 'long_sample_id_208' in INDEX_TSV header"
# long_sample_id_232 may be absent for some rows -> handled per row

while IFS=$'\t' read -r -a F; do
  [[ "${#F[@]}" -ge "$col_208" ]] || continue

  fn="${F[$((col_file-1))]:-}"
  s208="${F[$((col_208-1))]:-}"

  if [[ -n "${col_232:-}" ]] && [[ "${#F[@]}" -ge "$col_232" ]]; then
    s232="${F[$((col_232-1))]:-}"
  else
    s232=""
  fi

  fn="${fn%\"}"; fn="${fn#\"}"
  s208="${s208%\"}"; s208="${s208#\"}"
  s232="${s232%\"}"; s232="${s232#\"}"

  [[ -z "$fn" || -z "$s208" ]] && continue

  MAP_208["$fn"]="$s208"
  MAP_232["$fn"]="$s232"
done < <(tail -n +2 "$INDEX_TSV")

SUMMARY_TXT="$OUTDIR/summary_demux_tags.txt"
{
  echo -e "timestamp\tfile_name\tinput_reads\tfwd_hits_208\tfwd_hits_232\tunknown_fwd\tfinal_208\tfinal_232\tseconds"
} > "$SUMMARY_TXT"

start_all=$(date +%s)

shopt -s nullglob
inputs=( "$INDIR"/*.fastq.gz )
[[ "${#inputs[@]}" -gt 0 ]] || die "No *.fastq.gz found in INDIR: $INDIR"

for in_fq in "${inputs[@]}"; do
  bn="$(basename "$in_fq")"
  stub="${bn%.fastq.gz}"

  out208_name="${MAP_208[$bn]:-}"
  out232_name="${MAP_232[$bn]:-}"  # may be empty

  [[ -n "$out208_name" ]] || die "No long_sample_id_208 mapping found for file_name=$bn"

  out208="$OUTDIR/demux/${out208_name}.fastq.gz"
  out232=""
  [[ -n "$out232_name" ]] && out232="$OUTDIR/demux/${out232_name}.fastq.gz"

  # Skip if already done
  if [[ "$SKIP_EXISTING" == "true" ]] && [[ -s "$out208" ]] && { [[ -z "$out232" ]] || [[ -s "$out232" ]]; }; then
    log "SKIP: $bn (outputs already exist)"
    continue
  fi

  log "Processing: $bn  (208 -> $out208_name, 232 -> ${out232_name:-<absent>})"
  t0=$(date +%s)

  # Working location: /tmp (RAM/disk) + auto cleanup
  wdir="$(mktemp -d -p "${TMPDIR:-/tmp}" "demux_${stub}.XXXXXX")"
  cleanup() {
    if [[ "$KEEP_DEBUG_ARTIFACTS" == "true" ]]; then
      rm -rf "$OUTDIR/tmp/$stub"
      mkdir -p "$OUTDIR/tmp"
      mv "$wdir" "$OUTDIR/tmp/$stub"
    else
      rm -rf "$wdir"
    fi
  }
  trap cleanup EXIT

  input_reads="$(count_fastq_gz_reads "$in_fq")"

  # PASS 1: forward-tag demux, no trimming, --revcomp
  fwd_fa="$wdir/fwd_tags.fasta"
  cat > "$fwd_fa" <<EOF
>tag208
^$F208
>tag208_T
^$F208T
>tag232
^$F232
>tag232_T
^$F232T
EOF

  unknown_arg=()
  if [[ "$KEEP_DEBUG_ARTIFACTS" == "true" && "$KEEP_UNKNOWN_FWD" == "true" ]]; then
    unknown_arg=( --untrimmed-output "$wdir/unknown_fwd.fastq.gz" )
  else
    # discard unknowns (do not write them anywhere)
    unknown_arg=( --discard-untrimmed )
  fi

  pass1_log="$wdir/pass1.log"
  cutadapt \
    -g "file:$fwd_fa" \
    -e "$ERROR_RATE" \
    $NO_INDELS \
    --overlap "$OVERLAP" \
    --action=none \
    --revcomp \
    --cores "$THREADS" \
    "${unknown_arg[@]}" \
    -o "$wdir/{name}.fastq.gz" \
    "$in_fq" \
    > "$pass1_log" 2>&1

  # Merge forward hits by family
  gz_cat "$wdir/fwd208.fastq.gz" "$wdir/tag208.fastq.gz" "$wdir/tag208_T.fastq.gz"
  gz_cat "$wdir/fwd232.fastq.gz" "$wdir/tag232.fastq.gz" "$wdir/tag232_T.fastq.gz"

  fwd_hits_208="$(count_fastq_gz_reads "$wdir/fwd208.fastq.gz")"
  fwd_hits_232="$(count_fastq_gz_reads "$wdir/fwd232.fastq.gz")"

  if [[ "$KEEP_DEBUG_ARTIFACTS" == "true" && "$KEEP_UNKNOWN_FWD" == "true" && -s "$wdir/unknown_fwd.fastq.gz" ]]; then
    unknown_fwd="$(count_fastq_gz_reads "$wdir/unknown_fwd.fastq.gz")"
  else
    unknown_fwd="NA"
  fi

  # PASS 2: require reverse tags at end and trim both ends
  final_208=0
  if [[ -s "$wdir/fwd208.fastq.gz" ]]; then
    pass2_208_log="$wdir/pass2_208.log"
    cutadapt \
      -g "^${F208}...${R208}\$" \
      -g "^${F208}...${R208T}\$" \
      -g "^${F208T}...${R208}\$" \
      -g "^${F208T}...${R208T}\$" \
      -e "$ERROR_RATE" \
      $NO_INDELS \
      --overlap "$OVERLAP" \
      --cores "$THREADS" \
      --discard-untrimmed \
      -o "$out208" \
      "$wdir/fwd208.fastq.gz" \
      > "$pass2_208_log" 2>&1
    final_208="$(count_fastq_gz_reads "$out208")"
  else
    make_empty_gz "$out208"
  fi

  final_232=0
  if [[ -n "$out232" ]]; then
    if [[ -s "$wdir/fwd232.fastq.gz" ]]; then
      pass2_232_log="$wdir/pass2_232.log"
      cutadapt \
        -g "^${F232}...${R232}\$" \
        -g "^${F232}...${R232T}\$" \
        -g "^${F232T}...${R232}\$" \
        -g "^${F232T}...${R232T}\$" \
        -e "$ERROR_RATE" \
        $NO_INDELS \
        --overlap "$OVERLAP" \
        --cores "$THREADS" \
        --discard-untrimmed \
        -o "$out232" \
        "$wdir/fwd232.fastq.gz" \
        > "$pass2_232_log" 2>&1
      final_232="$(count_fastq_gz_reads "$out232")"
    else
      make_empty_gz "$out232"
    fi
  fi

  # If keeping debug artifacts, move logs out (otherwise they vanish with tmp)
  if [[ "$KEEP_DEBUG_ARTIFACTS" == "true" ]]; then
    mkdir -p "$OUTDIR/logs"
    cp -f "$wdir/pass1.log" "$OUTDIR/logs/${stub}.pass1.log" || true
    cp -f "$wdir/pass2_208.log" "$OUTDIR/logs/${stub}.pass2_208.log" || true
    [[ -f "$wdir/pass2_232.log" ]] && cp -f "$wdir/pass2_232.log" "$OUTDIR/logs/${stub}.pass2_232.log" || true
    if [[ "$KEEP_UNKNOWN_FWD" == "true" && -s "$wdir/unknown_fwd.fastq.gz" ]]; then
      mkdir -p "$OUTDIR/unknown"
      cp -f "$wdir/unknown_fwd.fastq.gz" "$OUTDIR/unknown/${stub}.unknown_fwd.fastq.gz" || true
    fi
  fi

  t1=$(date +%s)
  sec=$((t1 - t0))

  # Append summary line immediately (space-light, progress-safe)
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$(date '+%F %T')" "$bn" "$input_reads" "$fwd_hits_208" "$fwd_hits_232" "$unknown_fwd" "$final_208" "$final_232" "$sec" \
    >> "$SUMMARY_TXT"

  log "Done: $bn  input=$input_reads  final208=$final_208  final232=$final_232  time=${sec}s"

  # Cleanup wdir now (trap still set; we reset to avoid double-run)
  trap - EXIT
  cleanup
done

end_all=$(date +%s)
total_sec=$((end_all - start_all))
log "ALL DONE. Summary: $SUMMARY_TXT  wall_time=${total_sec}s"