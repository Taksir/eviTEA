import itertools
import numpy as np
import pytest

import lf_common as L


@pytest.mark.parametrize("n", [2, 3, 7, 50, 101, 4000])
def test_pair_from_index_matches_brute_force(n):
    total = n * (n - 1) // 2
    idx = np.arange(total) if total <= 20000 else np.unique(np.random.default_rng(0).integers(0, total, 20000))
    i, j = L.pair_from_index(n, idx)
    allp = list(itertools.combinations(range(n), 2)) if total <= 20000 else None
    if allp is not None:
        assert list(zip(i.tolist(), j.tolist())) == allp
    assert (i < j).all() and (j < n).all() and (i >= 0).all()
    # the index maps back
    assert ((i * (2 * n - i - 1) // 2 + (j - i - 1)) == idx).all()


def test_pair_from_index_extremes():
    n = 100_000
    total = n * (n - 1) // 2
    idx = np.array([0, 1, total - 2, total - 1, n - 2, n - 1])
    i, j = L.pair_from_index(n, idx)
    assert (i[0], j[0]) == (0, 1) and (i[3], j[3]) == (n - 2, n - 1) and (i[4], j[4]) == (0, n - 1) and (i[5], j[5]) == (1, 2)


def test_sample_pairs_all_and_sampled():
    rng = L.stable_rng("u")
    assert L.sample_pairs(5, 100, 5000, rng) == list(itertools.combinations(range(5), 2))
    p = L.sample_pairs(300, 100, 5000, L.stable_rng("u"))
    assert len(p) == len(set(p)) == 5000 and all(a < b for a, b in p)
    assert p == L.sample_pairs(300, 100, 5000, L.stable_rng("u"))          # same cluster id, same pairs
    assert p != L.sample_pairs(300, 100, 5000, L.stable_rng("v"))


def test_end_scores_pairing_and_one_end():
    a5 = L.canon_kmer_set("ACGTTGCAAGGCTTAACCGGATTCAGGCTA")
    a3 = L.canon_kmer_set("TTTTGGGGCCCCAAAATTTTGGGGCCCCAA")
    other = L.canon_kmer_set("ACACACACACACACACACACACACACACAC")
    # same ends in the same order: pairing one is perfect
    assert L.end_scores((a5, a3), (a5, a3)) == (1.0, 1.0)
    # swapped ends: pairing two wins
    assert L.end_scores((a5, a3), (a3, a5)) == (1.0, 1.0)
    lo, hi = L.end_scores((a5, a3), (a5, other))
    assert hi == 1.0 and lo < hi
    # one end only: counted as both low and high
    assert L.end_scores((a5, None), (a5, a3)) == (1.0, 1.0)


def test_dust_tandem_hairpin_dinuc():
    assert L.dust("A" * 64) > L.dust("ACGTTGCAAGGCTTAACCGGATTCAGGCTAGTCAGTCAGGATCCATGAC")
    assert np.isnan(L.dust("AC"))
    assert L.tandem_run("GT" * 20) >= 30 and L.tandem_run("ACGTTGCAAGGCTTAACCGG") < 12
    stem = "GATTACAGGT"
    hp = stem + "TTTT" + L.rc(stem)
    assert L.hairpin(hp) >= 8
    assert L.hairpin("A" * 40) == 0 and L.hairpin(stem + "T" * 20) < 4
    d = L.dinuc_counts("AACAA")
    assert d["AA"] == 2 and d["AC"] == 1 and d["CA"] == 1 and sum(d.values()) == 4
    assert L.has_exact_kmer("X" + "ACGT" * 8 + "Y", "A" + "ACGT" * 8 + "B", 31)
    assert not L.has_exact_kmer("ACGTTGCAAGG", "TTTT", 31)


def test_sw_score_and_median():
    assert L.sw_score("ACGTACGTAC", "ACGTACGTAC") == 20
    assert L.sw_score("AAAAAAAAAA", "CCCCCCCCCC") == 0
    assert np.isnan(L.median([]))
    assert L.median([1, 2, 3, float("nan")]) == 2
