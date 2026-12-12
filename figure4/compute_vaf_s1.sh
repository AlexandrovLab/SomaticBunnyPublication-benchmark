#!/bin/bash
#SBATCH --job-name=vaf_s1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=vaf_s1_%j.log
# Add your own --partition / --account / --qos lines (or pass them to sbatch).
#
# VAF table for scenario 1 of one sample, made exactly like the pipeline's ALLELECOUNTER step
# (Modules/ALLELECOUNTER.nf) makes them for scenarios 4-6. make_figure4.py needs it for S1-S3:
# scenarios 2 and 3 are subsets of scenario 1 and are looked up in this table.
#
# Usage, once per sample:
#   sbatch compute_vaf_s1.sh SAMPLE TUMOR.bam NORMAL.bam
#   e.g. sbatch compute_vaf_s1.sh TCGA-BA-6871_A /path/TCGA-BA-6871_A.recal.bam /path/TCGA-BA-6871_N.recal.bam
#
# Needs alleleCounter and pysam: conda env create -f SomaticBunny/yml/alleleCounter.yml
# Edit the four settings below if they differ.
set -euo pipefail

POST=${POST:-/tscc/lustre/restricted/alexandrov-ddn/users/tiy002/projects/Benchmark/SomaticBunny_WGS_90x/RESULTS/POST}
REF=${REF:-/tscc/projects/ps-lalexandrov/shared/SomaticBunny/GRCh38_ref/GRCh38.d1.vd1.fa}
VAF_PY=${VAF_PY:?set VAF_PY to the path of SomaticBunny/VAF.py, e.g. export VAF_PY=/path/to/SomaticBunny/VAF.py}
CONDA_ENV=${CONDA_ENV:-alleleCounter}

[ $# -eq 3 ] || { echo "usage: $0 SAMPLE TUMOR.bam NORMAL.bam" >&2; exit 1; }
SAMPLE=$1; TUMOR=$2; NORMAL=$3
VCF=$POST/$SAMPLE/scenario_1/${SAMPLE}_final.vcf
for f in "$VCF" "$TUMOR" "$NORMAL" "$REF" "$VAF_PY"; do [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }; done

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"

OUT=$POST/VAF
PREFIX=${SAMPLE}_scenario_1
TMP=$(mktemp -d "${TMPDIR:-/tmp}/vaf_s1.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

python3 "$VAF_PY" loci --vcf "$VCF" --out "$TMP/loci.tsv"
alleleCounter -r "$REF" -l "$TMP/loci.tsv" -b "$TUMOR"  -o "$TMP/${PREFIX}_tumor_alleleCounter.txt" &
p1=$!
alleleCounter -r "$REF" -l "$TMP/loci.tsv" -b "$NORMAL" -o "$TMP/${PREFIX}_normal_alleleCounter.txt" &
p2=$!
wait $p1
wait $p2
python3 "$VAF_PY" table --vcf "$VCF" \
    --tumor-counts "$TMP/${PREFIX}_tumor_alleleCounter.txt" --normal-counts "$TMP/${PREFIX}_normal_alleleCounter.txt" \
    --tumor-bam "$TUMOR" --normal-bam "$NORMAL" --ref "$REF" \
    --sample "$PREFIX" --out "$TMP/${PREFIX}_VAF.tsv"
mv "$TMP/${PREFIX}_VAF.tsv" "$TMP/${PREFIX}_tumor_alleleCounter.txt" "$TMP/${PREFIX}_normal_alleleCounter.txt" "$OUT/"
echo "wrote $OUT/${PREFIX}_VAF.tsv"
