"""insurveyor_job.sbatch run in a sandbox with stub tools (bash, no real bwa, samtools, picard or INSurVeyor). The paths and the pinned sha256 of
the script are replaced in a copy; every control step of the script is the real one."""
import gzip
import hashlib
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "insurveyor_job.sbatch"

STUBS = {
    "bwa": '#!/bin/bash\necho "bwa $*" >&2\necho "@SQ stub"\n',
    "samtools": r'''#!/bin/bash
case "$1" in
  sort) out=""; while [ $# -gt 0 ]; do [ "$1" = "-o" ] && out="$2"; shift; done; cat > "$out" ;;
  index) echo idx > "$2.bai" ;;
  flagstat) echo "100 + 0 in total" ;;
  view) if [ -n "${STUB_BAD_TAGS:-}" ]; then printf 'r1\t99\tchr\t1\t60\t10M\t=\t5\t0\tA\tI\n'; else printf 'r1\t99\tchr\t1\t60\t10M\t=\t5\t0\tA\tI\tMC:Z:10M\tMQ:i:0\n'; fi ;;
  --version) echo "samtools stub" ;;
esac
''',
    "picard": '#!/bin/bash\nfor a in "$@"; do case "$a" in O=*) cp "${I:-/dev/null}" "${a#O=}" 2>/dev/null || echo bam > "${a#O=}";; esac; done\n'
              'for a in "$@"; do case "$a" in O=*) echo bam > "${a#O=}";; esac; done\n',
    "insurveyor.py": r'''#!/bin/bash
if [ "$1" = "--help" ]; then echo "INSurVeyor v1.1.2 (stub)"; exit 0; fi
[ -n "${STUB_NO_OUT:-}" ] && exit 0
w="$3"; [ "$1" = "--threads" ] && w="$4"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nChr1\t1001\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=60\n' | gzip > "$w/out.pass.vcf.gz"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nChr1\t1001\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=60\nChr1\t2001\t.\tN\t<INS>\t.\tLowQual\tSVTYPE=INS;SVLEN=60\n' | gzip > "$w/out.vcf.gz"
echo t > "$w/out.pass.vcf.gz.tbi"; echo t > "$w/out.vcf.gz.tbi"; echo cfg > "$w/config.txt"
echo "INSurVeyor stub log"
''',
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


@pytest.fixture
def box(tmp_path):
    env = tmp_path / "env"
    (env / "bin").mkdir(parents=True)
    (env / "conda-meta").mkdir()
    (env / "conda-meta" / "bwa-0.7.17.json").write_text("{}")
    for name, text in STUBS.items():
        p = env / "bin" / name
        p.write_text(text)
        p.chmod(0o755)
    inp = tmp_path / "work" / "inputs"
    inp.mkdir(parents=True)
    ref = inp / "TAIR10.fa"
    ref.write_text(">Chr1\nACGT\n")
    for ext in ("amb", "ann", "bwt", "pac", "sa", "fai"):
        (inp / f"TAIR10.fa.{ext}").write_text("x")
    (inp / "INPUT_SHA256.txt").write_text(f"{sha(ref)}  TAIR10.fa\n")
    r1, r2 = tmp_path / "R1.fastq", tmp_path / "R2.fastq"
    r1.write_text("@r\nACGT\n+\nIIII\n")
    r2.write_text("@r\nTGCA\n+\nIIII\n")
    text = SCRIPT.read_text()
    for var, val in (("ENVDIR", env), ("REF", ref), ("INPUT_SHA", inp / "INPUT_SHA256.txt"),
                     ("SHA_INSURVEYOR", sha(env / "bin" / "insurveyor.py")), ("SHA_BWA", sha(env / "bin" / "bwa")),
                     ("SHA_SAMTOOLS", sha(env / "bin" / "samtools"))):
        text, n = re.subn(rf"^{var}=.*$", f"{var}={val}", text, flags=re.M)
        assert n == 1, var
    script = tmp_path / "job.sbatch"
    script.write_text(text)
    return dict(tmp=tmp_path, script=script, env=env, r1=r1, r2=r2, out=tmp_path / "out_acc")


def run_job(b, extra=None, acc="Cvi", out=None):
    e = dict(os.environ, ACC=acc, R1=str(b["r1"]), R2=str(b["r2"]), OUT=str(out or b["out"]))
    e.update(extra or {})
    e.pop("EXPECT_BYTES", None) if not (extra or {}).get("EXPECT_BYTES") else None
    return subprocess.run(["bash", str(b["script"])], env=e, capture_output=True, text=True)


def test_the_real_script_has_the_brief_header_and_valid_syntax():
    text = SCRIPT.read_text()
    for line in ("#SBATCH --partition=small", "#SBATCH --account=rc_pardoman_pi", "#SBATCH --cpus-per-task=16", "#SBATCH --mem=64G", "#SBATCH --time=24:00:00"):
        assert line in text
    assert "set -euo pipefail" in text
    assert subprocess.run(["bash", "-n", str(SCRIPT)]).returncode == 0
    code = "\n".join(x for x in text.splitlines() if not x.lstrip().startswith("#"))          # comments may say "chmod"
    for banned in ("rm ", "rm\t", "chmod", "scancel", "mv ", "rmdir"):
        assert banned not in code, banned
    # the pinned sha256 of the three tools are those of Addendum 2 section 1
    for h in ("5e538e481c56b9a10e3a28e4301c6dcb34ed37562396d19880acf7a2cd594c7b", "598c1303107857bfcf1c954c09871d6c16811988020ffd95ce518983ffc0c85c",
              "7e4c177a47e14b226407c71bc213337b838c5d1dd92f42f81f0d55aad1910faa"):
        assert h in text


def test_a_full_run_writes_the_files_and_prints_no_record(box):
    r = run_job(box)
    assert r.returncode == 0, r.stderr
    out = box["out"]
    for f in ("bam/raw.bam", "bam/Cvi.bam", "bam/Cvi.bam.bai", "bam/raw.flagstat", "bam/bwa.log", "out/out.pass.vcf.gz", "out/out.vcf.gz", "ENV_LOCK.txt",
              "INPUT_HASHES.txt", "HASHES.txt", "ROWS.txt", "logs/versions.txt", "logs/tag_check.txt"):
        assert (out / f).is_file(), f
    assert (out / "ROWS.txt").read_text() == "out.pass.vcf.gz 1\nout.vcf.gz 2\n"
    h = (out / "HASHES.txt").read_text().splitlines()
    assert len(h) == 6 and not any(x.startswith("MISSING") for x in h)
    assert h[0].split()[0] == sha(out / "out" / "out.pass.vcf.gz")
    assert h[-1].split()[0] == sha(box["script"])
    ih = (out / "INPUT_HASHES.txt").read_text()
    assert "TAIR10.fa sha256 " in ih and f"bytes {box['r1'].stat().st_size}" in ih
    assert "bwa-0.7.17.json" in (out / "ENV_LOCK.txt").read_text()                       # no conda here: the conda-meta names
    assert "Chr1" not in r.stdout + r.stderr and "1001" not in r.stdout + r.stderr          # no record, no position
    assert "bwa mem -t 16 -R @RG\\tID:Cvi\\tSM:Cvi\\tPL:ILLUMINA" in (out / "bam" / "bwa.log").read_text()


def test_a_folder_with_files_stops_and_nothing_is_overwritten(box):
    box["out"].mkdir()
    (box["out"] / "keep.txt").write_text("keep")
    r = run_job(box)
    assert r.returncode == 2 and "already holds files" in r.stderr
    assert (box["out"] / "keep.txt").read_text() == "keep" and not (box["out"] / "bam").exists()
    # an empty folder is fine, and a second run into the finished folder stops
    other = box["tmp"] / "empty"
    other.mkdir()
    assert run_job(box, out=other).returncode == 0
    assert run_job(box, out=other).returncode == 2


def test_missing_variable_and_bad_acc(box):
    e = {k: v for k, v in os.environ.items() if k not in ("ACC", "R1", "R2", "OUT")}
    r = subprocess.run(["bash", str(box["script"])], env=e, capture_output=True, text=True)
    assert r.returncode == 2 and "ACC is not set" in r.stderr
    assert run_job(box, acc="a b").returncode == 2


def test_a_changed_tool_stops_before_the_alignment(box):
    (box["env"] / "bin" / "bwa").write_text("#!/bin/bash\necho changed\n")
    r = run_job(box)
    assert r.returncode == 2 and "sha256 of" in r.stderr
    assert not (box["out"] / "bam" / "raw.bam").exists()


def test_reference_hash_and_index_checks(box):
    sha_file = box["tmp"] / "work" / "inputs" / "INPUT_SHA256.txt"
    sha_file.write_text("0" * 64 + "  TAIR10.fa\n")
    r = run_job(box)
    assert r.returncode == 2 and "TAIR10.fa is" in r.stderr
    sha_file.write_text(f"{sha(box['tmp'] / 'work' / 'inputs' / 'TAIR10.fa')}  TAIR10.fa\n")
    (box["tmp"] / "work" / "inputs" / "TAIR10.fa.bwt").unlink()
    assert "TAIR10.fa.bwt is missing" in run_job(box, out=box["tmp"] / "o2").stderr


def test_expect_bytes(box):
    n = box["r1"].stat().st_size
    assert run_job(box, {"EXPECT_BYTES": str(n + 1)}).returncode == 2
    box["r2"].write_text(box["r1"].read_text())
    assert run_job(box, {"EXPECT_BYTES": str(n)}, out=box["tmp"] / "o2").returncode == 0


def test_the_tag_check_exits_3(box):
    r = run_job(box, {"STUB_BAD_TAGS": "1"})
    assert r.returncode == 3 and "lack the MC or MQ tag" in r.stderr
    assert not (box["out"] / "out" / "out.pass.vcf.gz").exists()


def test_missing_result_files_exit_4(box):
    r = run_job(box, {"STUB_NO_OUT": "1"})
    assert r.returncode == 4 and "missing or empty" in r.stderr and not (box["out"] / "HASHES.txt").exists()
