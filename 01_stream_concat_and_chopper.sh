#!/usr/bin/env bash
set -euo pipefail
source ./00_config.sh

###############################################################################
# 01_stream_concat_and_chopper.sh
# Combine per-ONT-barcode fastq.gz (MinKNOW demux folders) and filter with chopper.
# Rename each combined output to INDEX_TSV:file_name using INDEX_TSV:barcode mapping.
#
# Expected input structure:
#   IN_FASTQ_DIR/barcodeXX/*.fastq.gz   (your folders like "barcode96")
#
# INDEX_TSV must contain columns:
#   - barcode     (e.g. "barcode_96" OR "barcode96")
#   - file_name   (e.g. "comb_sample_1_1--9_1.fastq.gz")
#
# Output (IMPORTANT): EXACTLY matches file_name:
#   OUTDIR/01_QC/<file_name>
#
# Notes:
# - Restart-safe: skips existing non-empty outputs.
# - Atomic outputs: writes to tmp then mv.
# - Avoids duplicate decompression by default (COUNT_INPUT_READS=false).
###############################################################################

STEPDIR="${OUTDIR}/1_QC"
mkdir -p "$STEPDIR" "$LOGDIR"

log="${LOGDIR}/01_stream_concat_and_chopper.log"
exec > >(tee -a "$log") 2>&1

ts() { date '+%F %T'; }
die() { echo "[$(ts)] ERROR: $*" >&2; exit 1; }
need_cmd() { command -v "$1" >/dev/null 2>&1 || die "Missing required command: $1"; }

need_cmd chopper
need_cmd gzip

# Optional: set to true for debugging/sanity checks (costly; decompresses inputs once to count).
COUNT_INPUT_READS="${COUNT_INPUT_READS:-true}"

# Prefer pigz if available
if command -v pigz >/dev/null 2>&1; then
  echo "[$(ts)] Using pigz for (de)compression with $THREADS threads."
  DECOMP_FASTQ() { pigz -dc -p "$THREADS" "$@"; }
  COMP_FASTQ() { pigz -c -p "$THREADS"; }
else
  echo "[$(ts)] Using gzip for (de)compression (pigz not found)."
  DECOMP_FASTQ() { gzip -dc "$@"; }
  COMP_FASTQ() { gzip -c; }
fi

# Count reads in gz FASTQ (decompresses the file)
count_reads_gz() {
  local f="$1"
  [[ -s "$f" ]] || { echo 0; return; }
  DECOMP_FASTQ "$f" | awk 'END{print NR/4}'
}

echo "[$(ts)] START step 1+2: stream-concat + chopper + rename via index.tsv"
echo "[$(ts)] IN_FASTQ_DIR=$IN_FASTQ_DIR"
echo "[$(ts)] OUTDIR=$OUTDIR"
echo "[$(ts)] THREADS=$THREADS  CHOPPER_Q=$CHOPPER_Q  MINLEN=$CHOPPER_MINLEN  MAXLEN=$CHOPPER_MAXLEN"
echo "[$(ts)] INDEX_TSV=$INDEX_TSV"
echo "[$(ts)] COUNT_INPUT_READS=$COUNT_INPUT_READS"

[[ -f "$INDEX_TSV" ]] || die "INDEX_TSV not found: $INDEX_TSV"
[[ -d "$IN_FASTQ_DIR" ]] || die "IN_FASTQ_DIR not found: $IN_FASTQ_DIR"

start_all=$(date +%s)
shopt -s nullglob

# Build mapping: barcode -> file_name
# We store BOTH keys:
#   - as-is (e.g. barcode_57)
#   - underscore-free (e.g. barcode57)
declare -A BC2FNAME

header_line="$(head -n 1 "$INDEX_TSV")"
header_line="${header_line%\"}"; header_line="${header_line#\"}"

col_bc=$(printf "%s\n" "$header_line" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="barcode") print i}')
col_fn=$(printf "%s\n" "$header_line" | awk -F'\t' '{for(i=1;i<=NF;i++) if($i=="file_name") print i}')
[[ -n "${col_bc:-}" ]] || die "Could not find column 'barcode' in INDEX_TSV header"
[[ -n "${col_fn:-}" ]] || die "Could not find column 'file_name' in INDEX_TSV header"

while IFS=$'\t' read -r -a F; do
  [[ "${#F[@]}" -lt "$col_fn" ]] && continue
  bc="${F[$((col_bc-1))]}"
  fn="${F[$((col_fn-1))]}"

  bc="${bc%\"}"; bc="${bc#\"}"
  fn="${fn%\"}"; fn="${fn#\"}"

  [[ -z "$bc" || -z "$fn" ]] && continue

  BC2FNAME["$bc"]="$fn"
  bc_nounder="${bc//_/}"
  BC2FNAME["$bc_nounder"]="$fn"
done < <(tail -n +2 "$INDEX_TSV")

# Summary TSV (append-safe)
summary_tsv="${STEPDIR}/chopper_by_ont_barcode_summary.tsv"
if [[ ! -f "$summary_tsv" ]]; then
  printf "barcode\tfile_name\tinput_files\tinput_reads\toutput_reads\tseconds\toutput_path\n" > "$summary_tsv"
fi

process_one_dir() {
  local dir="$1"
  local bc fname files out tmp t0 t1 sec input_reads output_reads

  bc="$(basename "$dir")" # e.g. barcode57
  fname="${BC2FNAME[$bc]:-}"
  if [[ -z "$fname" ]]; then
    die "No mapping in INDEX_TSV for barcode=$bc (also checked underscore variants). Fix index.tsv."
  fi

  [[ "$fname" == *.fastq.gz ]] || die "INDEX_TSV file_name must end with .fastq.gz (got: $fname) for barcode=$bc"

  files=( "$dir"/*.fastq.gz )
  if (( ${#files[@]} == 0 )); then
    echo "[$(ts)] WARN ${bc}: no *.fastq.gz files found; skipping"
    return 0
  fi

  # Output EXACTLY matches file_name
  out="${STEPDIR}/${fname}"
  tmp="${out}.tmp.$$"

  if [[ -s "$out" ]]; then
    echo "[$(ts)] SKIP ${bc} -> ${fname}: output exists: $out"
    return 0
  fi

  echo "[$(ts)] ${bc} -> ${fname}: ${#files[@]} file(s) -> chopper"
  echo "[$(ts)] ${bc}: first_input=$(basename "${files[0]}") last_input=$(basename "${files[-1]}")"
  t0=$(date +%s)

  if [[ "$COUNT_INPUT_READS" == "true" ]]; then
    input_reads="$(DECOMP_FASTQ "${files[@]}" | awk 'END{print NR/4}')"
  else
    input_reads="NA"
  fi

  (
    set -euo pipefail
    # Decompress multiple .gz inputs directly (no cat needed), filter, recompress.
    DECOMP_FASTQ "${files[@]}" \
      | chopper --minlength "$CHOPPER_MINLEN" --maxlength "$CHOPPER_MAXLEN" \
                --quality "$CHOPPER_Q" --threads "$THREADS" \
      | COMP_FASTQ > "$tmp"
    mv -f "$tmp" "$out"
  )

  output_reads="$(count_reads_gz "$out")"
  t1=$(date +%s)
  sec=$((t1 - t0))

  printf "%s\t%s\t%d\t%s\t%s\t%d\t%s\n" \
    "$bc" "$fname" "${#files[@]}" "$input_reads" "$output_reads" "$sec" "$out" \
    >> "$summary_tsv"

  echo "[$(ts)] ${bc}: input_reads=${input_reads} output_reads=${output_reads} time=${sec}s"
}

barcode_dirs=( "${IN_FASTQ_DIR}"/barcode* )
(( ${#barcode_dirs[@]} > 0 )) || die "No barcode* subfolders found under: $IN_FASTQ_DIR"

for d in "${barcode_dirs[@]}"; do
  [[ -d "$d" ]] || continue
  process_one_dir "$d"
done

end_all=$(date +%s)
runtime=$((end_all - start_all))
echo "[$(ts)] DONE step 1+2 (runtime ${runtime}s)"
echo "[$(ts)] Summary TSV: ${summary_tsv}"

# Helpful reminder for debugging:
# To include input read counts (slower), run:
#   COUNT_INPUT_READS=true ./01_stream_concat_and_chopper.sh