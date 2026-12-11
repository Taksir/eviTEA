#!/bin/bash
# INSurVeyor for the sealed look (Addendum 2 of the analysis freeze, sections 1, 2, 5 and 8). Same pipeline as the G3 fly comparison
# (insurveyor/jobs/align_call.sbatch): bwa mem with a read group, sort, picard FixMateInformation (MQ and MC tags), insurveyor.py with all defaults.
# One accession per submission. The job name is set at submit (I_ins_<acc>):
#
#   sbatch --job-name=I_ins_<acc> --export=ALL,ACC=<acc>,R1=<file>,R2=<file>,OUT=<folder>[,EXPECT_BYTES=<n>] insurveyor_job.sbatch
#
# OUT is a new or empty folder. The job deletes nothing, overwrites nothing and never runs chmod: the orchestrator seals the folder after the job.
# It prints no record and no position of any VCF. Exit codes: 2 = a check of the inputs or the tools failed, 3 = the MQ/MC tag check failed,
# 4 = a result file is missing or empty.
#SBATCH --job-name=I_ins
#SBATCH --partition=small
#SBATCH --account=rc_pardoman_pi
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/work/users/t/a/taksir/lf_blindspot_paper_2026-12/jobs/%x_%j.out

set -euo pipefail

W=/work/users/t/a/taksir/lf_blindspot_paper_2026-12
ENVDIR=/work/users/t/t/ttoha12/bio_work/evitea/insurveyor/env
REF=$W/data/sealed_sha_kyo/tools/_inputs/TAIR10.fa
INPUT_SHA=$W/data/sealed_sha_kyo/tools/_inputs/INPUT_SHA256.txt
SHA_INSURVEYOR=5e538e481c56b9a10e3a28e4301c6dcb34ed37562396d19880acf7a2cd594c7b
SHA_BWA=598c1303107857bfcf1c954c09871d6c16811988020ffd95ce518983ffc0c85c
SHA_SAMTOOLS=7e4c177a47e14b226407c71bc213337b838c5d1dd92f42f81f0d55aad1910faa
THREADS=16

die() { echo "insurveyor_job: $2" >&2; exit "$1"; }
stamp() { echo "[$(date -Is)] $*" >&2; }

# ---- step 0: arguments, tools, inputs
for v in ACC R1 R2 OUT; do
    [ -n "${!v:-}" ] || die 2 "the variable $v is not set"
done
case "$ACC" in *[!A-Za-z0-9_.-]*) die 2 "ACC may hold letters, digits, _ . - only";; esac
[ -f "$R1" ] && [ -f "$R2" ] || die 2 "R1 or R2 is not a file"
if [ -d "$OUT" ] && [ -n "$(find "$OUT" -type f -print -quit)" ]; then
    die 2 "OUT already holds files; use a new or empty folder (nothing is overwritten)"
fi
mkdir -p "$OUT/bam/tmp" "$OUT/out" "$OUT/logs"

unset PYTHONPATH PYTHONHOME
export PATH="$ENVDIR/bin:$PATH"

check_sha() {   # file expected-sha256
    local got
    got=$(sha256sum "$1" | awk '{print $1}')
    [ "$got" = "$2" ] || die 2 "sha256 of $1 is $got, expected $2"
}
check_sha "$ENVDIR/bin/insurveyor.py" "$SHA_INSURVEYOR"
check_sha "$ENVDIR/bin/bwa" "$SHA_BWA"
check_sha "$ENVDIR/bin/samtools" "$SHA_SAMTOOLS"

if command -v conda >/dev/null 2>&1; then
    conda list -p "$ENVDIR" --explicit --md5 > "$OUT/ENV_LOCK.txt"
else
    { echo "# conda is not on PATH: the package files of $ENVDIR/conda-meta, sorted"; ls "$ENVDIR/conda-meta" | grep '\.json$' | sort; } > "$OUT/ENV_LOCK.txt"
    stamp "conda is not on PATH: ENV_LOCK.txt lists the conda-meta file names"
fi

[ -f "$REF" ] || die 2 "the reference $REF is missing"
for ext in amb ann bwt pac sa; do
    [ -s "$REF.$ext" ] || die 2 "the bwa index file $REF.$ext is missing or empty"
done
[ -s "$REF.fai" ] || stamp "warning: $REF.fai is missing; pysam writes it next to the reference"
ref_sha=$(sha256sum "$REF" | awk '{print $1}')
want_sha=$(grep -F TAIR10.fa "$INPUT_SHA" | grep -oE '[0-9a-f]{64}' | head -n 1 || true)
[ -n "$want_sha" ] || die 2 "no sha256 of TAIR10.fa in $INPUT_SHA"
[ "$ref_sha" = "$want_sha" ] || die 2 "sha256 of TAIR10.fa is $ref_sha, $INPUT_SHA says $want_sha"
r1_bytes=$(stat -L -c %s "$R1")
r2_bytes=$(stat -L -c %s "$R2")
if [ -n "${EXPECT_BYTES:-}" ]; then
    [ "$r1_bytes" = "$EXPECT_BYTES" ] && [ "$r2_bytes" = "$EXPECT_BYTES" ] || die 2 "R1 has $r1_bytes bytes and R2 has $r2_bytes, expected $EXPECT_BYTES"
fi
{
    echo "TAIR10.fa sha256 $ref_sha"
    echo "R1 $R1 bytes $r1_bytes"
    echo "R2 $R2 bytes $r2_bytes"
} > "$OUT/INPUT_HASHES.txt"
{
    echo "host $(hostname)"; echo "slurm_job ${SLURM_JOB_ID:-none}"; echo "acc $ACC"
    echo "insurveyor $(insurveyor.py --help 2>&1 | grep -m1 -i 'v[0-9]' || true)"
    echo "bwa $(bwa 2>&1 | grep -m1 -i '^Version' || true)"
    echo "samtools $(samtools --version | head -n 1 || true)"
    echo "picard $(picard FixMateInformation --version 2>&1 | head -n 1 || true)"
} > "$OUT/logs/versions.txt" 2>&1 || true

# ---- step 1 and 2: align, sort, index, flagstat
stamp "bwa mem"
bwa mem -t "$THREADS" -R "@RG\tID:$ACC\tSM:$ACC\tPL:ILLUMINA" "$REF" "$R1" "$R2" 2> "$OUT/bam/bwa.log" \
    | samtools sort -@ 4 -m 2G -T "$OUT/bam/tmp/sort" -o "$OUT/bam/raw.bam" -
samtools index "$OUT/bam/raw.bam"
samtools flagstat "$OUT/bam/raw.bam" > "$OUT/bam/raw.flagstat"

# ---- step 3: MQ and MC tags
stamp "picard FixMateInformation"
picard -Xmx32g FixMateInformation I="$OUT/bam/raw.bam" O="$OUT/bam/$ACC.bam" ADD_MATE_CIGAR=true VALIDATION_STRINGENCY=SILENT \
    > "$OUT/logs/picard.log" 2>&1
samtools index "$OUT/bam/$ACC.bam"

# ---- step 4: tag check (a tag test, not a value test: MQ can be 0)
missing=$(samtools view -f 1 -F 0x90C "$OUT/bam/$ACC.bam" | awk '!/\tMC:Z:/ || !/\tMQ:i:/' | wc -l)
echo "alignments without MC or MQ: $missing" > "$OUT/logs/tag_check.txt"
[ "$missing" = "0" ] || die 3 "$missing primary paired alignments with a mapped mate lack the MC or MQ tag"

# ---- step 5: insurveyor.py, all defaults, as in G3
stamp "insurveyor.py"
[ -z "$(find "$OUT/out" -type f -print -quit)" ] || die 2 "$OUT/out holds files"
insurveyor.py --threads "$THREADS" "$OUT/bam/$ACC.bam" "$OUT/out" "$REF" > "$OUT/logs/insurveyor.log" 2>&1 || stamp "insurveyor.py exited non-zero; the result files decide"

# ---- step 6: insurveyor.py does not pass on failures of its steps, so the files decide
for f in out.pass.vcf.gz out.vcf.gz out.pass.vcf.gz.tbi out.vcf.gz.tbi; do
    [ -s "$OUT/out/$f" ] || die 4 "$OUT/out/$f is missing or empty"
done

# ---- step 7: hashes and row counts only; nothing from the VCFs is printed
rows() { zcat "$1" | grep -vc '^#' || true; }
{
    echo "out.pass.vcf.gz $(rows "$OUT/out/out.pass.vcf.gz")"
    echo "out.vcf.gz $(rows "$OUT/out/out.vcf.gz")"
} > "$OUT/ROWS.txt"
{
    for f in "$OUT/out/out.pass.vcf.gz" "$OUT/out/out.vcf.gz" "$OUT/bam/$ACC.bam" "$OUT/out/config.txt" "$OUT/ENV_LOCK.txt" "$0"; do
        if [ -f "$f" ]; then sha256sum "$f"; else echo "MISSING  $f"; fi
    done
} > "$OUT/HASHES.txt"
stamp "done: $(tr '\n' ' ' < "$OUT/ROWS.txt")"
