"""Small made-up worlds for the tests of objective.py, train_*.py, score_arms.py and mde_sim.py (no real data)."""
import numpy as np

import lf_common as L

NAN = float("nan")
FEAT = L.FEATURE_COLUMNS


def feat_vec(**kw):
    v = np.full(len(FEAT), NAN)
    for k, x in kw.items():
        v[FEAT.index(k)] = x
    return v


def mkrow(i, level="y0", scan="first", run="R1", chrom="chr1", bL=None, e=0.05, species="SP", sample="S1", sites=(), feat=None,
          gate=1, set_="a", check=1.0, cluster=None, in_scope=1):
    bL = 1000 * (i + 1) if bL is None else bL
    cl = str(i if cluster is None else cluster)
    return dict(row_id=f"{sample}|{scan}|{chrom}|{bL}|{cl}", species=species, sample=sample, run=run, scan=scan, chrom=chrom, bL=bL,
                bR=bL - 1, cluster=cl, cluster_uid=f"{run}:{scan}:{cl}", set=set_, check=check, e=e, e_f=e, in_scope=in_scope, gate=gate,
                level=level, truth_ids=";".join(s[0] for s in sites), truth_called=";".join("1" if s[1] else "0" for s in sites),
                sites=[(sample, s[0], s[1]) for s in sites], feat=feat if feat is not None else feat_vec(), n_members=5, track="family")


def layer_rows(run="R1", sample="S1", species="SP", chrom="chr1", n=12, e=0.05, het=False, calls_every=None, extra=()):
    """First-scan family-table records: n confirmed places (status ADDED, TSD 5, bR set)."""
    out = []
    for k in range(n):
        bl = 500_000 + 10_000 * k
        out.append(dict(run=run, sample=sample, species=species, scan="first", chrom=chrom, bL=bl, bR=str(bl - 5), tsd="5", cluster=str(900 + k),
                        status="ADDED", e=str(0.5 if het else e), e_f=0.5 if het else e, in_scope=1))
    out.extend(extra)
    return out


def truth_rows(sites, sample="S1", species="SP", chrom="chr1"):
    """sites: list of (site_id, start, called)."""
    return [dict(sample=sample, species=species, chrom=chrom, start=s, end=s, site_id=i, **{"class": "Helitron"}, called="1" if c else "0",
                 in_scope=1) for i, s, c in sites]
