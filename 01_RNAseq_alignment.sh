#!/usr/bin/env bash
# Paired-end RNA-seq alignment and gene-level read counting
# Usage: bash 01_RNAseq_alignment.sh SAMPLE_ID READ1 READ2 HISAT2_INDEX ANNOTATION_GTF OUTPUT_DIR

set -euo pipefail
if [[ "$#" -ne 6 ]]; then
  echo "Usage: bash $0 SAMPLE_ID READ1.fq.gz READ2.fq.gz HISAT2_INDEX ANNOTATION.gtf OUTPUT_DIR" >&2
  exit 1
fi

SAMPLE_ID="$1"; READ1="$2"; READ2="$3"; HISAT2_INDEX="$4"; GTF="$5"; OUTDIR="$6"
THREADS=12

for cmd in hisat2 samtools htseq-count; do command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: $cmd not found in PATH" >&2; exit 1; }; done
[[ -s "$READ1" ]] || { echo "ERROR: Read 1 not found: $READ1" >&2; exit 1; }
[[ -s "$READ2" ]] || { echo "ERROR: Read 2 not found: $READ2" >&2; exit 1; }
[[ -s "$GTF" ]] || { echo "ERROR: GTF annotation not found: $GTF" >&2; exit 1; }

mkdir -p "$OUTDIR"
SAM="$OUTDIR/$SAMPLE_ID.sam"; BAM="$OUTDIR/$SAMPLE_ID.bam"
COORD_BAM="$OUTDIR/$SAMPLE_ID.coord_sorted.bam"; NAME_BAM="$OUTDIR/$SAMPLE_ID.name_sorted.bam"

# Paired-end alignment
hisat2 -p "$THREADS" -x "$HISAT2_INDEX" -1 "$READ1" -2 "$READ2" -S "$SAM" 2> "$OUTDIR/$SAMPLE_ID.hisat2.log"
# Coordinate sorting is used for indexing and mapping statistics
samtools view -@ "$THREADS" -b -o "$BAM" "$SAM"
samtools sort -@ "$THREADS" -o "$COORD_BAM" "$BAM"
samtools index -@ "$THREADS" "$COORD_BAM"
samtools flagstat -@ "$THREADS" "$COORD_BAM" > "$OUTDIR/$SAMPLE_ID.flagstat.txt"
# HTSeq-count with -r name requires name-sorted reads
samtools sort -@ "$THREADS" -n -o "$NAME_BAM" "$BAM"
htseq-count -f bam -r name -s no -t exon -i gene_id "$NAME_BAM" "$GTF" > "$OUTDIR/$SAMPLE_ID.count"
echo "RNA-seq processing completed for $SAMPLE_ID"
