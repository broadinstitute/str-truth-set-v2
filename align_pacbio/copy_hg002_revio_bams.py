"""One-off Hail Batch pipeline: copy PacBio's public HG002 Revio HiFi BAMs (GRCh38) into GCS.

Copies two single-SMRT-cell datasets from https://downloads.pacbcloud.com/public/ to
gs://str-truth-set-v2/raw_data/HG002/{pacbio_sprq,pacbio_sprq_nx}/, one job per BAM.

The public BAMs are haplotagged, and TRGT and vamos use HP tags when a BAM has them. The HG002 Sequel II BAM in
raw_data/HG002/pacbio/ has no HP tags, so the phasing tags are removed here to keep the comparison between datasets fair.
"""

import os

from step_pipeline import pipeline, Backend

# long-reads image (has wget and samtools); same digest as copy_hg002_short_read_rnaseq.py
DOCKER_IMAGE = "weisburd/long-reads@sha256:99cfef9b5ff7562ddfb57986a966aa7c63be42c93d6c49b5ca3444db23668ac2"

OUTPUT_BASE_DIR = "gs://str-truth-set-v2/raw_data/HG002"

# (data type, output filename, source url, source size in bytes)
BAMS = [
    ("pacbio_sprq", "HG002.sprq.bam",
     "https://downloads.pacbcloud.com/public/revio/2024Q4/WGS/GIAB_trio/HG002_rep1/analysis/v3.0.2/HG002.GRCh38.haplotagged.bam",
     55239596860),
    ("pacbio_sprq_nx", "HG002.sprq_nx.bam",
     "https://downloads.pacbcloud.com/public/2026Q2/HG002-SPRQ-Nx/Use1/analysis/HG002.GRCh38.haplotagged.bam",
     69452049473),
]


def main():
    bp = pipeline("copy HG002 Revio BAMs", backend=Backend.HAIL_BATCH_SERVICE, config_file_path="~/.step_pipeline")
    bp.parse_known_args()

    for data_type, filename, url, size_in_bytes in BAMS:
        s = bp.new_step(
            f"copy {filename}",
            arg_suffix="copy",
            image=DOCKER_IMAGE,
            cpu=8,
            storage=f"{2 * size_in_bytes // 10**9 + 20}Gi",  # two BAMs at a time
            timeout=4 * 60 * 60,
            output_dir=os.path.join(OUTPUT_BASE_DIR, data_type))
        s.command("set -ex")
        s.command("cd /io")
        s.command(f"wget -nv {url} -O source.bam")
        s.command(f"[ $(stat -c %s source.bam) -eq {size_in_bytes} ]")
        s.command(f"samtools view -@ 8 -b -x HP -x PS -x PC -o {filename} source.bam")
        s.command(f"samtools index -@ 8 {filename}")
        # the output must have every record of the source, and no HP tags
        s.command(f"[ $(samtools view -@ 8 -c source.bam) -eq $(samtools view -@ 8 -c {filename}) ]")
        s.command(f"[ $(samtools view -c -d HP {filename} chr22) -eq 0 ]")
        s.command("rm source.bam")  # makes room for the copy of the output BAM that Hail Batch makes when uploading it
        s.output(f"/io/{filename}")
        s.output(f"/io/{filename}.bai")

    bp.run()


if __name__ == "__main__":
    main()
