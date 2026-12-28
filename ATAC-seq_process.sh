#!/usr/bin/env bash
# ATAC-seq processing (hg38) for one sample with two paired-end libraries, PDX or human.
# Requires samtools >= 1.12.
set -euo pipefail

TRIMMOMATIC_JAR="${TRIMMOMATIC_JAR:-/risapps/rhel7/trimmomatic/0.39/trimmomatic-0.39.jar}"
BG2BW="${BG2BW:-/rsrch3/scratch/lym_myl_rsch/vravanmehr/ATAC/bedGraphToBigWig}"
threads=8
drop_xy=false

usage() {
    cat <<USAGE
Usage: $0 -a L1_R1 -b L1_R2 -c L2_R1 -d L2_R2 -s SAMPLE -o OUTDIR -i INPUTDIR
          -m PDX|human -H HUMAN_BWA_PREFIX [-M MOUSE_BWA_PREFIX]
          [-r GENES.bed] [-t THREADS] [-x]

  -a -b  library ATAC_1, reads 1 and 2
  -c -d  library ATAC_2, reads 1 and 2
  -M     mouse BWA index (required for PDX)
  -r     gene BED file for the TSS heatmap and profile (skipped if omitted)
  -x     also remove chrX and chrY
USAGE
    exit 1
}
die() { echo "Error: $*" >&2; exit 1; }
log() { echo "[$(date '+%F %T')] $*"; }

a="" b="" c="" d="" sample="" outdir="" input_dir="" model="" human_index="" mouse_index="" genes=""
while getopts "a:b:c:d:s:o:i:m:H:M:r:t:xh" opt; do
    case "$opt" in
        a) a=$OPTARG ;;           b) b=$OPTARG ;;
        c) c=$OPTARG ;;           d) d=$OPTARG ;;
        s) sample=$OPTARG ;;      o) outdir=$OPTARG ;;
        i) input_dir=$OPTARG ;;   m) model=$OPTARG ;;
        H) human_index=$OPTARG ;; M) mouse_index=$OPTARG ;;
        r) genes=$OPTARG ;;       t) threads=$OPTARG ;;
        x) drop_xy=true ;;
        *) usage ;;
    esac
done
for v in "$a" "$b" "$c" "$d" "$sample" "$outdir" "$input_dir" "$model" "$human_index"; do
    [[ -n $v ]] || usage
done

ref="$input_dir/hg38.fa"
blacklist="$input_dir/hg38-blacklist.v2.bed"
adapters="$input_dir/NexteraPE-PE.fa"
chrom_sizes="$input_dir/hg38.chromsize.txt"

tools=(fastqc java bwa samtools bedtools "$BG2BW" macs2 Genrich mergePeaks
       annotatePeaks.pl findMotifsGenome.pl ataqv mkarv)
case "$model" in
    PDX)
        [[ -f $mouse_index.bwt ]] || die "PDX needs a mouse BWA index (-M)"
        tools+=(Rscript) ;;
    human) [[ -z $mouse_index ]] || die "-M is only for PDX" ;;
    *) die "-m must be PDX or human" ;;
esac
for f in "$a" "$b" "$c" "$d" "$ref" "$blacklist" "$adapters" "$human_index.bwt" "$TRIMMOMATIC_JAR"; do
    [[ -f $f ]] || die "file not found: $f"
done
if [[ -n $genes ]]; then
    [[ -f $genes ]] || die "file not found: $genes"
    tools+=(computeMatrix plotHeatmap plotProfile)
fi
for t in "${tools[@]}"; do command -v "$t" >/dev/null || die "$t not found"; done
[[ -n ${PICARDHOME:-} ]] || die "PICARDHOME is not set"
picard() { java -jar "$PICARDHOME/picard.jar" "$@"; }

sample_dir="$outdir/$sample"
tmp="$sample_dir/tmp"
dup_dir="$sample_dir/output_mark_duplicate"
merged_dir="$sample_dir/output_merged_bams"
final_bam="$outdir/final_bam_files/${sample}_final_sorted.bam"
mkdir -p "$tmp" "$dup_dir" "$merged_dir" "$outdir/final_bam_files"

run_fastqc() {
    local out=$1; shift
    mkdir -p "$out"
    fastqc -o "$out" "$@"
    rm -f "$out"/*.zip
}
bwa_map() {    # usage: bwa_map INDEX LIBRARY R1 R2 OUTPUT_BAM
    mkdir -p "$(dirname "$5")"
    bwa mem -t "$threads" -R "@RG\tID:${sample}_$2\tSM:${sample}\tLB:$2\tPL:ILLUMINA" \
        "$1" "$3" "$4" | samtools sort -@ "$threads" -o "$5" -
}

# ---------- Per library: trim, align, filter mouse reads ----------
process_library() {    # usage: process_library NAME R1 R2
    local lib=$1 r1=$2 r2=$3
    local trim="$sample_dir/output_trimmomatic/$lib"
    local p1="$trim/paired_${sample}_1.fastq.gz" p2="$trim/paired_${sample}_2.fastq.gz"
    local human="$sample_dir/output_alignment_human/${lib}_${sample}_human_aligned.bam"
    mkdir -p "$trim"

    log "$lib: QC and trimming"
    run_fastqc "$sample_dir/output_fastqc/$lib" "$r1" "$r2"
    java -jar "$TRIMMOMATIC_JAR" PE -threads "$threads" "$r1" "$r2" \
        "$p1" "$tmp/unpaired_1.fastq.gz" "$p2" "$tmp/unpaired_2.fastq.gz" \
        "ILLUMINACLIP:${adapters}:2:30:10" LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
    run_fastqc "$trim/output_fastqc" "$p1" "$p2"

    log "$lib: alignment"
    bwa_map "$human_index" "$lib" "$p1" "$p2" "$human"
    local aligned="$human"

    if [[ $model == PDX ]]; then
        local mouse="$sample_dir/output_alignment_mouse/${lib}_${sample}_mouse_aligned.bam"
        local xeno="$sample_dir/output_xenofilter/$lib"
        bwa_map "$mouse_index" "$lib" "$p1" "$p2" "$mouse"
        mkdir -p "$xeno"
        cat > "$xeno/Xenofilter.R" <<RSCRIPT
library(XenofilteR)
bp.param <- SnowParam(workers=${threads}, type="SOCK")
sample.list <- data.frame(graft.bam="${human}", host.bam="${mouse}")
XenofilteR(sample.list, destination.folder="${xeno}", bp.param=bp.param)
RSCRIPT
        Rscript "$xeno/Xenofilter.R"
        aligned="$xeno/Filtered_bams/${lib}_${sample}_human_aligned_Filtered.bam"
    fi

    picard MarkDuplicates I="$aligned" O="$dup_dir/${lib}_mark_duplicates.bam" \
        M="$dup_dir/${lib}_marked_dup_metrics.txt"
}

process_library ATAC_1 "$a" "$b"
process_library ATAC_2 "$c" "$d"

# ---------- Merge ----------
log "Merging libraries"
merged="$merged_dir/sorted_filtered_human.bam"
samtools merge -f "$merged" "$dup_dir/ATAC_1_mark_duplicates.bam" "$dup_dir/ATAC_2_mark_duplicates.bam"

# Duplicates marked but kept: used for complexity and ATAC QC
marked_dir="$sample_dir/output_mark_duplicate_merged_file"
marked="$marked_dir/marked_duplicates.bam"
mkdir -p "$marked_dir" "$sample_dir/output_estimate_library_complexity"
picard MarkDuplicates I="$merged" O="$marked" M="$marked_dir/marked_dup_metrics.txt"
samtools index "$marked"
picard EstimateLibraryComplexity I="$marked" \
    O="$sample_dir/output_estimate_library_complexity/est_lib_complex_metrics.txt"

# ---------- Filtering ----------
log "Removing chrM, chrUn, blacklist and duplicates"
mapfile -t chroms < <(samtools idxstats "$marked" | awk -v xy="$drop_xy" \
    '$1 == "*" || $1 == "chrM" || $1 ~ /^chrUn/ {next}
     xy == "true" && ($1 == "chrX" || $1 == "chrY") {next}
     {print $1}')
samtools view -b -o "$tmp/chr.bam" "$marked" "${chroms[@]}"
bedtools intersect -v -abam "$tmp/chr.bam" -b "$blacklist" > "$tmp/noblack.bam"
picard MarkDuplicates I="$tmp/noblack.bam" O="$tmp/dedup.bam" \
    M="$tmp/dedup_metrics.txt" REMOVE_DUPLICATES=true

log "Filtering alignments"
# -F 2316: unmapped, mate unmapped, secondary, supplementary
# Keep: MAPQ >= 30, <= 4 mismatches, no soft clips, same chromosome, FR, insert <= 2 kb
keep='[NM] <= 4 && cigar !~ "S" && rname == rnext'
keep+=' && ((!flag.reverse && flag.mreverse && tlen > 0 && tlen <= 2000)'
keep+=' || (flag.reverse && !flag.mreverse && tlen < 0 && tlen >= -2000))'
samtools view -b -f 1 -F 2316 -q 30 -e "$keep" -o "$tmp/filtered.bam" "$tmp/dedup.bam"

# Keep only reads whose mate also passed
samtools sort -n -@ "$threads" -o "$tmp/byname.bam" "$tmp/filtered.bam"
samtools view -h "$tmp/byname.bam" |
    awk '/^@/ {print; next}
         $1 != qname {if (n == 2) printf "%s", buf; qname = $1; n = 0; buf = ""}
         {n++; buf = buf $0 ORS}
         END {if (n == 2) printf "%s", buf}' |
    samtools sort -@ "$threads" -o "$final_bam" -
samtools index "$final_bam"

mkdir -p "$sample_dir/output_alignment_QC"
picard CollectAlignmentSummaryMetrics I="$final_bam" \
    O="$sample_dir/output_alignment_QC/alignment_summary.txt"

# ---------- Normalised bigWig (per million mapped reads) ----------
log "Making bigWig"
if [[ ! -s $chrom_sizes ]]; then
    samtools faidx "$ref"
    cut -f1,2 "$ref.fai" > "$chrom_sizes"
fi
norm_dir="$sample_dir/output_normalize"
bigwig="$outdir/output_bigwig/${sample}_normalized_scaled.bw"
mkdir -p "$norm_dir" "$outdir/output_bigwig"
reads=$(samtools view -c -F 260 "$final_bam")
(( reads > 0 )) || die "no reads left after filtering"
scale=$(awk -v n="$reads" 'BEGIN {printf "%.10f", 1000000 / n}')
bedtools genomecov -ibam "$final_bam" -bg -scale "$scale" |
    LC_ALL=C sort -k1,1 -k2,2n > "$norm_dir/sorted_normalized.bg"
"$BG2BW" "$norm_dir/sorted_normalized.bg" "$chrom_sizes" "$bigwig"

# ---------- Peak calling ----------
log "Calling peaks"
call_macs() {    # usage: call_macs MODE MACS2_OPTIONS...
    local mode=$1; shift
    local work="$sample_dir/output_peaks/narrow_peaks_macs_$mode"
    local final="$outdir/peaks/narrow_peaks_macs_$mode"
    mkdir -p "$work" "$final"
    macs2 callpeak -t "$final_bam" -g hs -n "$sample" -q 0.05 -B --outdir "$work" "$@"
    mv "$work/${sample}_peaks.narrowPeak" "$final/"
}
call_macs no_model -f BAM --nomodel --shift -100 --extsize 200
call_macs bampe -f BAMPE

genrich_dir="$outdir/output_peaks_genrich"
genrich_peaks="$genrich_dir/${sample}_peaks_genrich.narrowPeak"
mkdir -p "$genrich_dir"
samtools sort -n -@ "$threads" -o "$tmp/final_byname.bam" "$final_bam"
Genrich -t "$tmp/final_byname.bam" -o "$genrich_peaks" \
    -r -R "$genrich_dir/${sample}_pcr_duplicates" -a 50.0 -q 0.05 -j

bampe_peaks="$outdir/peaks/narrow_peaks_macs_bampe/${sample}_peaks.narrowPeak"
mkdir -p "$outdir/merged_peaks"
mergePeaks "$genrich_peaks" "$bampe_peaks" > "$outdir/merged_peaks/${sample}_merged_peaks.txt"

# ---------- Annotation, motifs, ATAC QC ----------
log "Annotation, motifs and QC"
ann="$outdir/output_annotate_peaks"
mkdir -p "$ann"
annotatePeaks.pl "$genrich_peaks" hg38 > "$ann/${sample}_annotate_peaks_genrich.txt"

for mode in no_model bampe; do
    peaks="$outdir/peaks/narrow_peaks_macs_$mode/${sample}_peaks.narrowPeak"
    motifs="$sample_dir/output_motifs/motifs_narrow_$mode"
    qc="$sample_dir/output_ataqv_${sample}/ataqv_narrow_peaks_$mode"
    mkdir -p "$motifs" "$qc"

    annotatePeaks.pl "$peaks" hg38 > "$ann/${sample}_annotate_narrow_peaks_${mode}.txt"
    findMotifsGenome.pl "$peaks" "$ref" "$motifs" -size 200 -p "$threads"
    ataqv --name "$sample" --ignore-read-groups --peak-file "$peaks" \
        --metrics-file "$qc/${sample}.ataqv.json" human "$marked" > "$qc/${sample}.ataqv.txt"
    mkarv --force "$qc/report" "$qc/${sample}.ataqv.json"
done

# ---------- TSS profile ----------
if [[ -n $genes ]]; then
    dt="$sample_dir/deeptools_compute_matrix"
    mkdir -p "$dt"
    computeMatrix reference-point --referencePoint TSS -b 5000 -a 5000 -p "$threads" \
        -S "$bigwig" -R "$genes" --skipZeros --outFileName "$dt/${sample}_compute_matrix.gz" \
        --outFileSortedRegions "$dt/${sample}_sorted_regions.bed"
    plotHeatmap --matrixFile "$dt/${sample}_compute_matrix.gz" --outFileName "$dt/${sample}_heatmap.pdf"
    plotProfile --matrixFile "$dt/${sample}_compute_matrix.gz" --outFileName "$dt/${sample}_profile.pdf"
else
    log "No -r gene BED given: skipping TSS heatmap and profile"
fi

rm -rf "$tmp"
log "Done: $sample"
