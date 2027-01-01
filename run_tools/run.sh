set -ex

# Exact and within ±1 repeat accuracy, PacBio Revio SPRQ and SPRQ-Nx data, and false calls at hom-ref loci. These need
# FILTER_VCFS_DOCKER_IMAGE and RUN_TOOLS_DOCKER_IMAGE rebuilt with the matching scoring, plotting and catalog scripts.
# LongTR is listed separately because it has only been run on the HG002 PacBio HiFi data, not on ONT, Iso-Seq or
# CHM1_CHM13.
LONG_READ_TOOLS="--tool TRGTv6 --tool TRGTv5 --tool inquiSTR --tool vamos --tool ATaRVa"
SHORT_READ_TOOLS="--tool EHv5-bw2-optimized --tool IlluminaEHv5 --tool GangSTR --tool HipSTR --tool EnsembleTR-EH+HipSTR --tool EnsembleTR-EH+HipSTR+GangSTR"

# 1. Copy the two public HG002 Revio BAMs, then add them (with their measured depth) to the sample table. The viewer's
#    pacbio_sprq and pacbio_sprq_nx coverages must equal the rounded depths.
python3 ../align_pacbio/copy_hg002_revio_bams.py
python3 generate_sample_read_data_table.py

# 2. Accuracy on the two new BAMs, on the existing catalogs (12 tool runs).
python3 run_genotyping_tools.py $LONG_READ_TOOLS --tool LongTR \
  --data-type pacbio_sprq --data-type pacbio_sprq_nx \
  --sample-id HG002 \
  --truth-set-catalog-name combined_43_catalog \
  --restrict-truth-set-to-tool-catalog-loci \
  --skip-build-variant-catalogs-step

# 3. False calls at 200,000 hom-ref loci (54 + 6 tool runs). TRGTv6 needs the reheadered ONT 26x BAM (see below).
python3 run_genotyping_tools.py $LONG_READ_TOOLS \
  --data-type pacbio --data-type pacbio_sprq --data-type pacbio_sprq_nx --data-type ONT --data-type pacbio_isoseq \
  --sample-id HG002 --sample-id CHM1_CHM13 \
  --truth-set-catalog-name combined_43_catalog \
  --hom-ref-loci 200000
python3 run_genotyping_tools.py --tool LongTR \
  --data-type pacbio --data-type pacbio_sprq --data-type pacbio_sprq_nx \
  --sample-id HG002 \
  --truth-set-catalog-name combined_43_catalog \
  --hom-ref-loci 200000

# 4. Redraw the 88 existing accuracy plot sets (44 + 4 + 39 + 1), which now show exact and within ±1 repeat in different
#    greens. Steps 1 and 2 are the genotyping and combine steps.
REPLOT_ARGS="--truth-set-catalog-name combined_43_catalog --restrict-truth-set-to-tool-catalog-loci \
  --skip-build-variant-catalogs-step --skip-step1 --skip-step2 --skip-extract-allele-sequences-step \
  --skip-add-columns-step --force-plot-accuracy-step"
python3 run_genotyping_tools.py $LONG_READ_TOOLS $REPLOT_ARGS \
  --data-type pacbio --data-type ONT --data-type pacbio_isoseq --sample-id HG002 --sample-id CHM1_CHM13
python3 run_genotyping_tools.py --tool LongTR $REPLOT_ARGS \
  --data-type pacbio --sample-id HG002
python3 run_genotyping_tools.py $SHORT_READ_TOOLS $REPLOT_ARGS \
  --data-type illumina --data-type illumina_exome --data-type element --sample-id HG002 --sample-id CHM1_CHM13 \
  --skip-prefilter-illumina-eh-catalog-step
python3 run_genotyping_tools.py --tool EHv5-bw2-optimized $REPLOT_ARGS \
  --data-type illumina_rnaseq --sample-id HG002

# 5. Accuracy summaries
python3 generate_tool_ranking_json.py --sample HG002 --sample CHM1_CHM13
python3 generate_seq_tool_ranking_json.py --sample HG002 --data-type pacbio_sprq --data-type pacbio_sprq_nx

# ExpansionHunter v7 (the Rust rewrite, bw2/ExpansionHunter 45421e3, with a --min-locus-coverage default of 4) replaced the C++ build as EHv5-bw2-optimized
# (same tool key, labeled "bw2/EHv7 (optimized-streaming)"). Its image is built by
# str-truth-set/tool_comparison/hail_batch_pipelines/docker/expansion_hunter_v7. Accuracy, on every short-read combo
# EHv5-bw2-optimized was run on, with the same catalogs and truth set as before:
python3 run_genotyping_tools.py \
  --data-type illumina --data-type element --data-type illumina_exome --data-type illumina_rnaseq \
  --tool EHv5-bw2-optimized \
  --sample-id HG002 --sample-id CHM1_CHM13 \
  --truth-set-catalog-name combined_43_catalog \
  --restrict-truth-set-to-tool-catalog-loci \
  --skip-build-variant-catalogs-step \
  --force

# EnsembleTR reads the EHv5-bw2-optimized json, so it was rerun after the run above finished
python3 run_genotyping_tools.py \
  --data-type illumina --data-type illumina_exome \
  --tool EnsembleTR-EH+HipSTR --tool EnsembleTR-EH+HipSTR+GangSTR \
  --sample-id HG002 --sample-id CHM1_CHM13 \
  --truth-set-catalog-name combined_43_catalog \
  --restrict-truth-set-to-tool-catalog-loci \
  --skip-build-variant-catalogs-step \
  --force
python3 run_genotyping_tools.py \
  --data-type element \
  --tool EnsembleTR-EH+HipSTR \
  --sample-id HG002 \
  --truth-set-catalog-name combined_43_catalog \
  --restrict-truth-set-to-tool-catalog-loci \
  --skip-build-variant-catalogs-step \
  --force

# EH v7 resource benchmark, on the same sample / data type / coverage combos as the C++ build's
for args in "HG002 illumina downsampled_to_10x" "HG002 illumina downsampled_to_20x" "HG002 illumina HG002.pcr_free.cram" \
    "CHM1_CHM13 illumina CHM1_CHM13_WGS2.cram" "CHM1_CHM13 illumina_exome CHMI_CHMI3_Nex1.cram"; do
  set -- $args
  python3 run_genotyping_tools.py --benchmark-resources --benchmark-tool EHv5-bw2-optimized \
    --benchmark-sample-id $1 --benchmark-data-type $2 --benchmark-coverage-keyword $3 \
    --skip-combine-expansion-hunter-step \
    --truth-set-catalog-name combined_43_catalog \
    --force
done

# HipSTR-bw2 v0.7 (the Rust rewrite, bw2/HipSTR ca50175) replaced the C++ HipSTR v0.6.2 (same tool key, labeled
# "HipSTR-bw2"). It runs with its default --min-reads of 1 instead of 5, and skips loci that are wider than the reads.
# Accuracy, on the combos the C++ version was run on. The VCF-to-JSON conversion, which runs after HipSTR in the same job,
# hung on HG002 element because the 3.75Gb machine ran short of memory, so that combo was run with memory="highmem" in
# create_hipstr_steps.
python3 run_genotyping_tools.py \
  --data-type illumina --data-type element --data-type illumina_exome \
  --tool HipSTR \
  --sample-id HG002 --sample-id CHM1_CHM13 \
  --truth-set-catalog-name combined_43_catalog \
  --restrict-truth-set-to-tool-catalog-loci \
  --skip-build-variant-catalogs-step \
  --force

# EnsembleTR reads the HipSTR VCFs, so it was rerun after the run above finished, with the two EnsembleTR commands above

# HipSTR-bw2 resource benchmark, on the C++ version's combos and catalog sizes (up to 500k loci on the exomes, 2M at 10x and
# 1M on the others). The conversion needs about 4.7 KB per locus, so 1M loci were run with memory="highmem" and 2M also with
# cpu=2. At 2M, the conversion ran out of disk space, so that runtime and memory were taken from the job's log.
for args in "HG002 illumina downsampled_to_10x" "HG002 illumina downsampled_to_20x" "HG002 illumina HG002.pcr_free.cram" \
    "HG002 illumina_exome HG002.novaseq.wes_idt.100x.dedup.bam" "CHM1_CHM13 illumina CHM1_CHM13_WGS2.cram" \
    "CHM1_CHM13 illumina_exome CHMI_CHMI3_Nex1.cram"; do
  set -- $args
  python3 run_genotyping_tools.py --benchmark-resources --benchmark-tool HipSTR \
    --benchmark-sample-id $1 --benchmark-data-type $2 --benchmark-coverage-keyword $3 \
    --benchmark-catalog-sizes 2000,5000,10000,20000,50000,100000,200000,500000 \
    --skip-combine-hipstr-step \
    --truth-set-catalog-name combined_43_catalog \
    --force
done

# TRGT v6.0.0-rc2 on every long-read combo TRGTv5 was run on (HG002 pacbio 37/30/20/8x, ONT 26/20/8x, Iso-Seq 9G;
# CHM1_CHM13 pacbio 30x). It genotypes the same per-sample TRGT catalogs as TRGTv5 (so the build-catalogs step is
# skipped) and is scored like TRGTv5's 2026-11-01 rescore, on the combined_43_catalog truth set restricted to the
# catalog loci.
# TRGT 6.0.0-rc1 and rc2 refuse the HG002 ONT 26x BAM (raw_data/HG002/ONT/HG002.bam) with "Failed to validate BAM
# source ... invalid record", because its @RG lines have empty PU: and DT: fields. That combo (accuracy and resource
# benchmark) was run on a copy reheadered without them (reads unchanged), made in a Hail Batch job with samtools 1.20:
#   samtools view -H HG002.bam | sed -E '/^@RG/{s/\tPU:(\t|$)/\1/; s/\tDT:(\t|$)/\1/}' > header.sam
#   samtools reheader header.sam HG002.bam > HG002.reheadered.bam && samtools index HG002.reheadered.bam
# The copy was written to gs://bw2-delete-after-5-days/trgt_v6/raw_data/HG002/ONT/HG002.bam (deleted automatically
# after 5 days), and the run used it by pointing that row's read_data_path / read_data_index_path in the local sample
# table (HPRC_all_aligned_short_read_and_long_read_samples.tsv) at the copy, with
# --data-type ONT --sample-id HG002 --filename-keyword trgt_v6/raw_data/HG002/ONT/HG002.bam.
python3 run_genotyping_tools.py \
  --data-type pacbio --data-type ONT --data-type pacbio_isoseq \
  --tool TRGTv6 \
  --sample-id HG002 --sample-id CHM1_CHM13 \
  --truth-set-catalog-name combined_43_catalog \
  --restrict-truth-set-to-tool-catalog-loci \
  --skip-build-variant-catalogs-step

# TRGT v6.0.0-rc2 resource benchmark, on the same sample / data type / coverage combos and catalog sizes as TRGTv5's.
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
#   EHv5-bw2-optimized = bw2 fork, --analysis-mode optimized-streaming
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
