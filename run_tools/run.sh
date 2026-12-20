set -ex

# TRGT v6.0.0-rc1 on every long-read combo TRGTv5 was run on (HG002 pacbio 37/30/20/8x, ONT 26/20/8x, Iso-Seq 9G;
# CHM1_CHM13 pacbio 30x). It genotypes the same per-sample TRGT catalogs as TRGTv5 (so the build-catalogs step is
# skipped) and is scored like TRGTv5's 2026-11-01 rescore, on the combined_43_catalog truth set restricted to the
# catalog loci.
# TRGT 6.0.0-rc1 refuses the HG002 ONT 26x BAM (raw_data/HG002/ONT/HG002.bam) with "Failed to validate BAM source ...
# invalid record", because its @RG lines have empty PU: and DT: fields. On 2026-12-20 that combo was run on a copy
# reheadered without them (reads unchanged; gs://bw2-delete-after-5-days/trgt_v6/raw_data/HG002/ONT/HG002.bam),
# by pointing its row in the local sample table at the copy and adding --filename-keyword trgt_v6/raw_data/HG002/ONT/HG002.bam.
python3 run_genotyping_tools.py \
  --data-type pacbio --data-type ONT --data-type pacbio_isoseq \
  --tool TRGTv6 \
  --sample-id HG002 --sample-id CHM1_CHM13 \
  --truth-set-catalog-name combined_43_catalog \
  --restrict-truth-set-to-tool-catalog-loci \
  --skip-build-variant-catalogs-step

# TRGT v6.0.0-rc1 resource benchmark, on the same sample / data type / coverage combos and catalog sizes as TRGTv5's.
for args in "HG002 pacbio downsampled_to_30x" "HG002 ONT downsampled_to_20x" "CHM1_CHM13 pacbio CHM1_CHM13.bam"; do
  set -- $args
  python3 run_genotyping_tools.py --benchmark-resources --benchmark-tool TRGTv6 \
    --benchmark-sample-id $1 --benchmark-data-type $2 --benchmark-coverage-keyword $3 \
    --benchmark-catalog-sizes 2000,20000,200000,1000000 \
    --skip-combine-trgt-step \
    --truth-set-catalog-name combined_43_catalog
done

# Targeted validation run (HG002, homopolymers included):
#   pacbio 30x: TRGTv5 + inquiSTR + vamos
#   ONT 26x:    TRGTv5 + inquiSTR + vamos
# The --filename-keyword values select the 30x pacbio and the 26x ONT bams.
python3 run_genotyping_tools.py \
  --data-type pacbio --data-type ONT \
  --tool TRGTv5 --tool inquiSTR --tool vamos \
  --sample-id HG002 \
  --truth-set-catalog-name combined_43_catalog \
  --filename-keyword downsampled_to_30x.bam --filename-keyword ONT/HG002.bam

# Illumina short-read validation run (HG002):
#   EHv5-bw2-optimized = bw2 fork, --analysis-mode optimized-streaming --improved-genotyping
python3 run_genotyping_tools.py \
  --data-type illumina \
  --tool EHv5-bw2-optimized \
  --sample-id HG002 \
  --truth-set-catalog-name combined_43_catalog

exit 0

# Full run (all tools, all data types), homopolymers included:
python3 run_genotyping_tools.py \
  --data-type pacbio --data-type ONT --data-type illumina --data-type illumina_exome --data-type element --data-type ultima --data-type illumina_rnaseq --data-type pacbio_isoseq \
  --tool EHv5-bw2-optimized --tool IlluminaEHv5 --tool GangSTR --tool HipSTR --tool TRGTv5 --tool TRGTv6 --tool LongTR --tool inquiSTR --tool vamos \
  --sample-id HG002 --sample-id CHM1_CHM13 \
  --truth-set-catalog-name combined_43_catalog
