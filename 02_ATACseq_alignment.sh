#!/usr/bin/env bash
# Paired-end ATAC-seq alignment, peak calling, consensus peak counting, and BigWig generation
# Usage: bash 02_ATACseq_alignment.sh SAMPLES.tsv REFERENCE.fa PICARD.jar OUTPUT_DIR [THREADS] [GENOME_SIZE]
# SAMPLES.tsv: tab-delimited columns sample_id, read1, read2 (with a header)

set -euo pipefail
if [[ "$#" -lt 4 || "$#" -gt 6 ]]; then
  echo "Usage: bash $0 SAMPLES.tsv REFERENCE.fa PICARD.jar OUTPUT_DIR [THREADS] [GENOME_SIZE]" >&2
  exit 1
fi
SAMPLE_SHEET="$1"; REFERENCE="$2"; PICARD_JAR="$3"; OUTDIR="$4"
THREADS="${5:-12}"; GENOME_SIZE="${6:-9.6e8}"

for cmd in bwa samtools java macs2 bedtools alignmentSieve bamCoverage awk sort; do command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: $cmd not found in PATH" >&2; exit 1; }; done
[[ -s "$SAMPLE_SHEET" ]] || { echo "ERROR: Sample sheet not found: $SAMPLE_SHEET" >&2; exit 1; }
[[ -s "$PICARD_JAR" ]] || { echo "ERROR: Picard JAR not found: $PICARD_JAR" >&2; exit 1; }
[[ -s "$REFERENCE.bwt" ]] || { echo "ERROR: BWA index not found for $REFERENCE (expected $REFERENCE.bwt)" >&2; exit 1; }

mkdir -p "$OUTDIR"/{bam,metrics,macs2,peaks,bigwig,logs}
declare -a DEDUP_BAMS=() PEAK_FILES=() SAMPLE_NAMES=()
SAMPLE_COUNT=0

while IFS=$'\t' read -r SAMPLE_ID READ1 READ2; do
  SAMPLE_ID=$(printf '%s' "$SAMPLE_ID" | tr -d '\r')
  [[ -z "$SAMPLE_ID" || "$SAMPLE_ID" == "sample_id" ]] && continue
  [[ -s "$READ1" ]] || { echo "ERROR: Read 1 not found for $SAMPLE_ID: $READ1" >&2; exit 1; }
  [[ -s "$READ2" ]] || { echo "ERROR: Read 2 not found for $SAMPLE_ID: $READ2" >&2; exit 1; }
  echo "Processing ATAC-seq sample: $SAMPLE_ID"
  SAI1="$OUTDIR/bam/$SAMPLE_ID.read1.sai"; SAI2="$OUTDIR/bam/$SAMPLE_ID.read2.sai"
  BAM="$OUTDIR/bam/$SAMPLE_ID.bam"; SORTED_BAM="$OUTDIR/bam/$SAMPLE_ID.sort.bam"
  DEDUP_BAM="$OUTDIR/bam/$SAMPLE_ID.sort.rmdup.bam"; METRICS="$OUTDIR/metrics/$SAMPLE_ID.duplicate_metrics.txt"
  PEAK_DIR="$OUTDIR/macs2/$SAMPLE_ID"; PEAK="$PEAK_DIR/${SAMPLE_ID}_peaks.narrowPeak"
  PEAK_BED="$OUTDIR/peaks/$SAMPLE_ID.bed"
  SHIFTED_BAM="$OUTDIR/bam/$SAMPLE_ID.shifted.bam"; SHIFTED_SORTED_BAM="$OUTDIR/bam/$SAMPLE_ID.shifted.sort.bam"
  mkdir -p "$PEAK_DIR"

  # BWA paired-end alignment
  bwa aln -t "$THREADS" "$REFERENCE" "$READ1" > "$SAI1"
  bwa aln -t "$THREADS" "$REFERENCE" "$READ2" > "$SAI2"
  bwa sampe "$REFERENCE" "$SAI1" "$SAI2" "$READ1" "$READ2" | samtools view -@ "$THREADS" -b -o "$BAM" -
  # Coordinate sorting, mapping statistics, and duplicate removal
  samtools sort -@ "$THREADS" -m 2G -o "$SORTED_BAM" "$BAM"
  samtools index -@ "$THREADS" "$SORTED_BAM"
  samtools flagstat -@ "$THREADS" "$SORTED_BAM" > "$OUTDIR/logs/$SAMPLE_ID.flagstat.txt"
  java -jar "$PICARD_JAR" MarkDuplicates INPUT="$SORTED_BAM" OUTPUT="$DEDUP_BAM" METRICS_FILE="$METRICS" REMOVE_DUPLICATES=true ASSUME_SORTED=true VALIDATION_STRINGENCY=LENIENT
  samtools index -@ "$THREADS" "$DEDUP_BAM"

  # MACS2 parameters retained from the supplied analysis commands; verify BAM/BAMPE mode against the original run
  macs2 callpeak -t "$DEDUP_BAM" -n "$SAMPLE_ID" -g "$GENOME_SIZE" -q 0.05 -B --SPMR --nomodel --shift -100 --extsize 200 --outdir "$PEAK_DIR"
  [[ -s "$PEAK" ]] || { echo "ERROR: MACS2 narrowPeak file not found: $PEAK" >&2; exit 1; }
  awk 'BEGIN{OFS="\t"} {print $1,$2,$3}' "$PEAK" | sort -k1,1 -k2,2n > "$PEAK_BED"

  # ATAC-shifted coverage track
  alignmentSieve -b "$DEDUP_BAM" -o "$SHIFTED_BAM" --ATACshift -p "$THREADS"
  samtools sort -@ "$THREADS" -l 9 -o "$SHIFTED_SORTED_BAM" "$SHIFTED_BAM"
  samtools index -@ "$THREADS" "$SHIFTED_SORTED_BAM"
  bamCoverage -b "$SHIFTED_SORTED_BAM" -bs 10 --smoothLength 30 --normalizeUsing RPKM -p "$THREADS" -o "$OUTDIR/bigwig/$SAMPLE_ID.bw"

  DEDUP_BAMS+=("$DEDUP_BAM"); PEAK_FILES+=("$PEAK"); SAMPLE_NAMES+=("$SAMPLE_ID")
  SAMPLE_COUNT=$((SAMPLE_COUNT + 1))
done < <(tail -n +2 "$SAMPLE_SHEET")

[[ "$SAMPLE_COUNT" -gt 0 ]] || { echo "ERROR: No samples were processed; check the sample sheet." >&2; exit 1; }

# Merge peaks from all samples into a consensus peak set
CONSENSUS_BED="$OUTDIR/consensus_peaks.bed"
cat "${PEAK_FILES[@]}" | awk 'BEGIN{OFS="\t"} {print $1,$2,$3}' | sort -k1,1 -k2,2n | bedtools merge -i - > "$CONSENSUS_BED"

# Count reads in consensus peaks and write a sample-labelled count matrix
RAW_COUNTS="$OUTDIR/consensus_peak_counts.raw.txt"; COUNT_MATRIX="$OUTDIR/consensus_peak_counts.txt"
bedtools multicov -bams "${DEDUP_BAMS[@]}" -bed "$CONSENSUS_BED" > "$RAW_COUNTS"
printf 'FeatureID' > "$COUNT_MATRIX"
for SAMPLE_NAME in "${SAMPLE_NAMES[@]}"; do printf '\t%s' "$SAMPLE_NAME" >> "$COUNT_MATRIX"; done
printf '\n' >> "$COUNT_MATRIX"
awk 'BEGIN{OFS="\t"} {printf "%s:%s-%s",$1,$2,$3; for(i=4;i<=NF;i++) printf OFS"%s",$i; printf "\n"}' "$RAW_COUNTS" >> "$COUNT_MATRIX"

echo "ATAC-seq processing completed for $SAMPLE_COUNT samples"
echo "Consensus peaks: $CONSENSUS_BED"
echo "Peak count matrix: $COUNT_MATRIX"
