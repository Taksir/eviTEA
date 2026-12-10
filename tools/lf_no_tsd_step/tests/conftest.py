"""Shared made-up inputs for the tests: two 6 kb contigs, three clusters, truth and assembly tables, a mask and a set (b) check file."""
import os
import random
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
os.environ.setdefault("EVITEA_SRC", str(HERE.parents[2] / "src"))

PLACE_COLS = ["chrom", "bL", "bR", "delta", "two_sided", "lseg_len", "rseg_len", "rep", "seg_reject", "stage", "dup", "cluster", "track",
              "fam_pair", "fam_vtsd", "lstop", "rstop"]
FAM_COLS = ["place_idx", "chrom", "bL", "bR", "tsd", "cluster", "status", "scan", "origin", "check", "e", "c"]


def rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def write_tsv(path, cols, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def build_world(d: Path, anchored=False):
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    refs = {"chr1": rnd(6000, 1), "chr2": rnd(6000, 2)}
    (d / "ref.fa").write_text("".join(f">{c} desc\n{s}\n" for c, s in refs.items()))
    core = rnd(400, 7)

    def site(chrom, bL, o, cl, two=1, dup=0, track="unique", vtsd="", status="KEPT", check=""):
        anc = anchored and cl == "1" and bL in (1000, 2000)               # an anchored left segment, unlike the others
        ls = core[:120] + rnd(10, bL)
        rs = rnd(10, bL + 1) + core[-120:]
        if anc:                                   # the right segment of an anchored member is a diverged copy; its left segment is plain-identical
            r_ = random.Random(bL)
            rs = "".join(c if r_.random() > 0.15 else r_.choice("ACGT") for c in rs)
        p = dict(chrom=chrom, bL=bL, bR=(bL - o) if two else "", delta=o if two else "", two_sided=two, lseg_len=len(ls),
                 rseg_len=len(rs), rep=0.1, seg_reject="", stage="S4_pass", dup=dup, cluster=cl, track=track, fam_pair="", fam_vtsd=vtsd,
                 lstop="a_end" if anc else "", rstop="")
        fam = dict(chrom=chrom, bL=bL, bR=p["bR"], cluster=cl, status=status, scan="first", check=check, e=0.5, c=0.9)
        return p, fam, ls, rs

    S = [site("chr1", 1000, 1, "1", status="DROPPED_RULE_C", check=1),      # gate row, y1 (truth not called)
         site("chr1", 2000, 1, "1", status="DROPPED_RULE_C", check=0),      # set a but check 0
         site("chr2", 3000, 2, "1", status="DROPPED_RULE_C", check=1),      # set a, check 1, masked: out of scope
         site("chr2", 3500, 0, "1", two=0),                                 # one-sided, other
         site("chr1", 4000, 1, "2", track="family", vtsd="0"),              # set b
         site("chr2", 1500, 1, "3", two=0),                                 # near an assembly insertion: middle
         site("chr2", 1550, 1, "3", two=0),
         site("chr1", 5000, 1, "1", dup=1)]                                 # dup: dropped
    write_tsv(d / "places.tsv", PLACE_COLS, [s[0] for s in S])
    with open(d / "segs.fa", "w") as fh:
        for p, _, ls, rs in S:
            fh.write(f">{p['chrom']}:{p['bL']}:lseg:cl{p['cluster']}\n{ls}\n>{p['chrom']}:{p['bL']}:rseg:cl{p['cluster']}\n{rs}\n")
    if anchored:                                  # the family table's c of each cluster, by the run's own rule (priority on, minimum 3)
        from evitea.library_free import assemble as AS, priority as PR
        import lf_common as L
        pl, sg = L.read_places(d / "places.tsv"), L.read_segments(d / "segs.fa")
        mp, ma = PR.cluster_members(pl, sg, priority=True), PR.cluster_members(pl, sg, priority=False)
        for s_ in S:
            cl = s_[0]["cluster"]
            s_[1]["c"] = repr(AS._judged(mp[cl], ma[cl], 3, None)[0])
    write_tsv(d / "family.tsv", FAM_COLS, [s[1] for s in S])
    write_tsv(d / "truth.tsv", ["sample", "chrom", "start", "end", "site_id", "class", "called"],
              [dict(sample="S1", chrom="chr1", start=1100, end=1100, site_id="T1", **{"class": "helitron"}, called=0),
               dict(sample="S1", chrom="chr1", start=2100, end=2100, site_id="T2", **{"class": "helitron"}, called=1)])
    write_tsv(d / "asm.tsv", ["sample", "chrom", "start", "end"], [dict(sample="S1", chrom="chr2", start=1400, end=1400)])
    (d / "mask.bed").write_text("chr2\t2900\t3100\n")
    write_tsv(d / "setb.tsv", ["sample", "scan", "chrom", "bL", "cluster", "check"],
              [dict(sample="S1", scan="first", chrom="chr1", bL=4000, cluster="2", check=1)])
    cols = ["species", "sample", "run", "reference", "places", "segments", "second_places", "second_segments", "family_table", "truth",
            "assembly", "scope_include", "scope_mask", "scope_contigs", "setb_check"]
    write_tsv(d / "manifest.tsv", cols, [dict(species="A. thaliana", sample="S1", run="R1", reference="ref.fa", places="places.tsv",
                                              segments="segs.fa", family_table="family.tsv", truth="truth.tsv", assembly="asm.tsv",
                                              scope_mask="mask.bed", setb_check="setb.tsv")])
    return dict(dir=d, refs=refs, core=core, sites=S)


@pytest.fixture()
def world(tmp_path):
    return build_world(tmp_path)
