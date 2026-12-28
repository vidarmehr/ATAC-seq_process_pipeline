# ATAC-seq processing pipeline (PDX or human)

`atac_preprocess.sh` processes one sample with two paired-end libraries (ATAC_1 and ATAC_2)

## Steps

1. Per library: FastQC, trimming, FastQC, BWA-MEM alignment
2. PDX only: alignment to mouse and removal of mouse reads (XenofilteR)
3. Per library duplicate marking, then merging and duplicate marking again
4. Library complexity estimate
5. Removal of chrM, chrUn, blacklist regions and duplicates
6. Read filtering: proper FR pairs on one chromosome, MAPQ >= 30, at most 4 mismatches, no soft clipping, insert <= 2 kb, no unmapped, secondary or supplementary reads
7. Alignment metrics and normalised bigWig (per million mapped reads)
8. Peaks: MACS2 (two modes) and Genrich, merged with HOMER
9. Annotation, motif discovery, ataqv report
10. Optional TSS heatmap and profile (deepTools)

## Requirements

- `fastqc`, `java`, `bwa`, `samtools` (1.12 or newer), `bedtools`, `macs2`, `Genrich`
- HOMER: `annotatePeaks.pl`, `findMotifsGenome.pl`, `mergePeaks`, with hg38 annotation
- `ataqv`, `mkarv`
- `computeMatrix`, `plotHeatmap`, `plotProfile` (with `-r`)
- `Rscript` with `XenofilteR` (PDX)
- `PICARDHOME` set to the folder containing `picard.jar`

Override default tool paths with `TRIMMOMATIC_JAR` or `BG2BW` (bedGraphToBigWig).

## Reference files

In the input folder (`-i`):

- `hg38.fa`
- `hg38-blacklist.v2.bed`
- `NexteraPE-PE.fa`
- `hg38.chromsize.txt` (created if missing, so the folder must then be writable)

You also need a human BWA index, plus a mouse index for PDX. Chromosome names must match `hg38.fa`.

## Usage

```bash
chmod +x ATAC-seq_process.sh

# PDX
./ATAC-seq_process.sh -a L1_R1.fastq.gz -b L1_R2.fastq.gz \
  -c L2_R1.fastq.gz -d L2_R2.fastq.gz -s S1 -o results -i refs \
  -m PDX -H refs/human_genome -M refs/mouse_genome -r genes.bed -t 16

# Human only
./ATAC-seq_process.sh -a L1_R1.fastq.gz -b L1_R2.fastq.gz \
  -c L2_R1.fastq.gz -d L2_R2.fastq.gz -s S2 -o results -i refs \
  -m human -H refs/human_genome -r genes.bed -t 16
```

| Option | Meaning | Default |
|---|---|---|
| `-a`, `-b` | ATAC_1 reads 1 and 2 | required |
| `-c`, `-d` | ATAC_2 reads 1 and 2 | required |
| `-s` | Sample name | required |
| `-o`, `-i` | Output and reference folders | required |
| `-m` | `PDX` or `human` | required |
| `-H` | Human BWA index prefix | required |
| `-M` | Mouse BWA index prefix | required for PDX |
| `-r` | hg38 gene BED file for TSS plots | plots skipped |
| `-x` | Also remove chrX and chrY | off |
| `-t` | Threads | 8 |
| `-h` | Show help | |

## Main outputs

| Path under the output folder | Contents |
|---|---|
| `final_bam_files/` | Filtered BAM and index |
| `output_bigwig/` | Normalised bigWig |
| `peaks/`, `output_peaks_genrich/`, `merged_peaks/` | Peaks |
| `output_annotate_peaks/` | Annotated peaks |
| `<sample>/output_motifs/` | HOMER motifs |
| `<sample>/output_ataqv_<sample>/` | ataqv metrics and reports |
| `<sample>/output_estimate_library_complexity/` | Library complexity |
| `<sample>/deeptools_compute_matrix/` | Heatmap and profile |

## Notes

- The script stops at the first failed step, and a rerun starts from the beginning.
- PCA and correlation plots across samples are not included.
