#!/bin/bash
# shortbred_run_on_folder_example.sh, as used for the External University of Sydney Melanoma
# Cohort (Simpson et al. 2022, EGA EGAD00001010028; 38 paired-end shotgun metagenomes).
#
# Differences from the example, and why:
#   1. Paired-end input. Each sample's R1 and R2 are concatenated first, as the Snakefile does
#      (rule cat_preprocessed: `cat R1 R2 > {sample}_cat.fastq.gz`), and the single
#      concatenated file is the --wgs input. The concatenated file is deleted afterwards.
#   2. Local scheduling. Jobs are run with `sh` through xargs -P instead of `bsub`. The job
#      files are still written from shortbred_template.sh with the same sed edits.
#   3. Resumable. A sample whose _butyrate.txt already exists is skipped.
#   4. Checks at start-up that the marker file is butyrate_pw_genes_markers.fa
#      (md5 805f9f45146e37e02e99f9c92d2caa13) and that python has biopython.
#
# Run on macOS (BSD sed and md5). Activate the shortbred environment (envs/) first so that
# `python` in shortbred_template.sh is its Python 2.7, and fill in config_params.sh.
#
# usage:  FOLDER=<folder of *_R1.fastq.gz / *_R2.fastq.gz> bash shortbred_run_on_folder_sydney.sh
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

FOLDER=${FOLDER:-"<replace me>"}
OUTPUT_DIR=${OUTPUT_DIR:-$HERE/../../data/sydney_shortbred_results}
PARAM_SOURCE=$HERE/config_params.sh
THREADS=${THREADS:-6}
JOBS=${JOBS:-4}

source "$PARAM_SOURCE"
for f in "$QUANTIFY_SCRIPT" "$MARKER_FASTQ" "$USEARCH"; do
  [[ -e "$f" ]] || { echo "not found: $f (edit config_params.sh)" >&2; exit 1; }
done
python -c "import Bio" || { echo "biopython missing; activate the shortbred environment" >&2; exit 1; }
[[ "$(md5 -q "$MARKER_FASTQ")" == 805f9f45146e37e02e99f9c92d2caa13 ]] \
  || { echo "marker file is not butyrate_pw_genes_markers.fa" >&2; exit 1; }

OUTPUT_DIR=$(mkdir -p "$OUTPUT_DIR" && cd "$OUTPUT_DIR" && pwd)
mkdir -p "$OUTPUT_DIR/logs" "$OUTPUT_DIR/jobs" "$OUTPUT_DIR/concatenated"

run_one() {
  local R1=$1 R2 sample output tmp_dir JOB cat_fq output_log error_log
  R2=${R1%_R1.fastq.gz}_R2.fastq.gz
  sample=$(basename "${R1%_R1.fastq.gz}")
  output=$OUTPUT_DIR/${sample}_butyrate.txt
  tmp_dir=$OUTPUT_DIR/${sample}_tmp/
  JOB=$OUTPUT_DIR/jobs/${sample}_shortbred.sh
  cat_fq=$OUTPUT_DIR/concatenated/${sample}_cat.fastq.gz
  output_log=$OUTPUT_DIR/logs/${sample}.out
  error_log=$OUTPUT_DIR/logs/${sample}.err

  if [[ -s "$output" ]]; then echo "= $sample already done"; return 0; fi
  [[ -s "$R2" ]] || { echo "! $sample has no R2" >&2; return 1; }

  echo "> $sample start $(date +%H:%M:%S)"
  local t0=$(date +%s)
  cat "$R1" "$R2" > "$cat_fq"                       # Snakefile rule cat_preprocessed

  cp "$HERE/shortbred_template.sh" "$JOB"            # same edits as the example
  sed -i '' -E "s|^(input=).*|\1${cat_fq}|" "$JOB"
  sed -i '' -E "s|^(output=).*|\1${output}.partial|" "$JOB"
  sed -i '' -E "s|^(tmp_dir=).*|\1${tmp_dir}|" "$JOB"
  sed -i '' -E "s|^(param_source=).*|\1${PARAM_SOURCE}|" "$JOB"
  sed -i '' -E "s|^(threads=).*|\1${THREADS}|" "$JOB"
  sed -i '' -E "s|^(#BSUB -J ).*|\1shortbred_${sample}|" "$JOB"
  sed -i '' -E "s|^(#BSUB -n ).*|\1${THREADS}|" "$JOB"

  if sh "$JOB" > "$output_log" 2> "$error_log" \
     && head -1 "${output}.partial" | grep -q "^Family" \
     && [[ $(wc -l < "${output}.partial") -gt 1 ]]; then
    mv "${output}.partial" "$output"
    rm -rf "$cat_fq" "$tmp_dir"
    echo "+ $sample done in $(( ($(date +%s) - t0) / 60 )) min"
  else
    rm -f "$cat_fq"
    echo "! $sample FAILED, see $error_log" >&2
    return 1
  fi
}
export -f run_one
export OUTPUT_DIR HERE PARAM_SOURCE THREADS

echo "ShortBRED on $(ls "$FOLDER"/*_R1.fastq.gz | wc -l | tr -d ' ') samples: $JOBS at a time x $THREADS threads"
echo "results -> $OUTPUT_DIR"
# largest samples first, so the longest jobs do not finish last
ls -S "$FOLDER"/*_R1.fastq.gz | xargs -P "$JOBS" -I{} bash -c 'run_one "$1"' _ {} || true
n=$(ls "$OUTPUT_DIR"/*_butyrate.txt 2>/dev/null | wc -l | tr -d ' ')
echo "$n / 38 samples have results"
