#!/usr/bin/env python3
"""The sequence-and-cluster CNN gate of Part 2 (analysis freeze v4, sections 8.2 and 8.3). The procedure around it (inner folds,
threshold t, outer fit) is ``objective.run_outer``.

Input of one site: two windows of 84 positions, one-hot over A C G T, with N, missing bases and padding as all-zero columns.
  W_L = 20 bp of reference left of the left junction (ref[bL-20:bL]) + the first 64 bp of the left segment (padded on the right)
  W_R = the last 64 bp of the right segment (padded on the left) + 20 bp of reference right of the right junction (ref[bR:bR+20])
A one-sided site has no bR: the 20 reference positions of W_R are padding.
Network: one tower shared by both windows, Conv1d(4,32,9) ReLU MaxPool(3) Conv1d(32,32,7) ReLU global max pool, so a site is the
64-vector [tower(W_L), tower(W_R)]. Cluster context = the mean site vector of at most 200 members of the cluster (the site itself
included; the member sample is fixed per cluster by ``stable_rng(cluster_uid, "cnn_pool", seed=20261212)``). Head: Linear(128,32)
ReLU Dropout(.2) Linear(32,1). 12,545 parameters (tower 8,384, head 4,161).
Training: reverse-complement flip with probability .5 per site (W_L' = rc(W_R), W_R' = rc(W_L)); binary cross-entropy with the
row weights of section 8.3 (here scaled so the mean weight is 1); Adam, learning rate 1e-3, weight decay 1e-4; batches of 8
clusters (every training row of those clusters); at most 60 epochs; early stopping with patience 8 on the weighted validation loss
of the inner fold (the weights of ``objective.row_weights`` over the validation rows; the loss is computed on the two-orientation
mean score). An inner fit returns the weights of its best epoch. The outer fit runs a fixed number of epochs, the median best epoch
of the inner runs rounded half up, and has no validation set.
Test scoring = the mean probability of the two orientations (every site of the cluster in the same orientation).
Settings: CPU, 4 threads, deterministic algorithms, seed 20261212. Each fit starts from the same seed (so a fit does not depend on how
many fits came before it). torch 2.15.0 is required (the script stops on another version).

The model file is written as a header line (JSON: parameter names and shapes) and the float32 bytes of the parameters, so that its
sha256 does not depend on the torch serialisation format.

Run::

    python3 train_cnn.py --manifest manifest_v2.tsv --rows features/*.rows.tsv.gz --features features/*.features.parquet \\
        --folds folds/fold_roles.tsv --layer ctx/layer.tsv.gz --truth ctx/truth_scoped.tsv.gz --out gates/cnn
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_features as BF  # noqa: E402
import lf_common as L  # noqa: E402
import objective as O  # noqa: E402

SEED = O.SEED_CNN
REF_FLANK, SEG_LEN = 20, 64
WIN = REF_FLANK + SEG_LEN                        # 84
POOL_MAX = 200
BATCH_CLUSTERS, MAX_EPOCHS, PATIENCE = 8, 60, 8
LR, WEIGHT_DECAY, DROPOUT, THREADS = 1e-3, 1e-4, 0.2, 4
PAD = 4
_CODE = np.full(256, PAD, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    _CODE[ord(_b)] = _i
    _CODE[ord(_b.lower())] = _i


def encode(s: str) -> np.ndarray:
    """Letters -> codes 0-3 (A C G T), 4 for anything else."""
    return _CODE[np.frombuffer(s.encode("ascii", "replace"), dtype=np.uint8)] if s else np.zeros(0, dtype=np.uint8)


def window_codes(lseg: str, rseg: str, bL: int, bR, ref: str) -> np.ndarray:
    """(2, 84) uint8 codes of one site: row 0 = W_L, row 1 = W_R (see the module text)."""
    w = np.full((2, WIN), PAD, dtype=np.uint8)
    left = ref[max(0, bL - REF_FLANK):bL]
    if left:
        w[0, REF_FLANK - len(left):REF_FLANK] = encode(left)
    seg = lseg[:SEG_LEN]
    if seg:
        w[0, REF_FLANK:REF_FLANK + len(seg)] = encode(seg)
    seg = rseg[-SEG_LEN:] if rseg else ""
    if seg:
        w[1, SEG_LEN - len(seg):SEG_LEN] = encode(seg)
    if bR is not None and bR >= 0:
        right = ref[bR:bR + REF_FLANK]
        if right:
            w[1, SEG_LEN:SEG_LEN + len(right)] = encode(right)
    return w


def flip_codes(c: np.ndarray) -> np.ndarray:
    """Reverse complement of a site: W_L' = rc(W_R), W_R' = rc(W_L). Works on (..., 2, 84) arrays."""
    comp = np.where(c < 4, 3 - c.astype(np.int16), PAD).astype(np.uint8)
    out = np.empty_like(comp)
    out[..., 0, :] = comp[..., 1, ::-1]
    out[..., 1, :] = comp[..., 0, ::-1]
    return out


# ------------------------------------------------------------------------------------------------ the windows of all sites
class WindowStore:
    """key (= row_id) -> (2, 84) codes of every site in the run tables, and cluster_uid -> the keys of its fixed member sample."""

    def __init__(self):
        self.codes: dict[str, np.ndarray] = {}
        self.pools: dict[str, list[str]] = {}
        self.sizes: dict[str, int] = {}

    def add_cluster(self, uid: str, items: list[tuple[str, np.ndarray]]) -> None:
        keys = [k for k, _ in items]
        for k, c in items:
            self.codes[k] = c
        self.sizes[uid] = len(keys)
        if len(keys) > POOL_MAX:
            pick = np.sort(L.stable_rng(uid, "cnn_pool", seed=SEED).choice(len(keys), size=POOL_MAX, replace=False))
            keys = [keys[i] for i in pick]
        self.pools[uid] = keys

    @classmethod
    def from_members(cls, members, ref_of) -> "WindowStore":
        """members: build_features.Member list; ref_of(member) -> reference contig sequence of the member's chromosome."""
        by: dict[str, list] = {}
        for m in members:
            by.setdefault(m.uid, []).append((("|".join(map(str, m.key))), window_codes(m.lseg, m.rseg, m.bL, m.bR, ref_of(m))))
        st = cls()
        for uid, items in by.items():
            st.add_cluster(uid, items)
        return st


def build_store(manifest: str, species=None, log=print) -> WindowStore:
    st = WindowStore()
    for sp, cfg in BF.read_manifest(manifest).items():
        if species and sp not in species:
            continue
        refs = L.read_fasta(cfg["reference"])
        for run in cfg["runs"]:
            fam = BF.read_family_index(run["family_table"])
            mem = BF.load_members(run, sp, fam)
            part = WindowStore.from_members(mem, lambda m: refs[m.chrom])
            st.codes.update(part.codes)
            st.pools.update(part.pools)
            st.sizes.update(part.sizes)
            log(f"{sp} {run['run']}: {len(mem)} sites, {len(part.pools)} clusters")
    return st


# ------------------------------------------------------------------------------------------------ the network
def _torch():
    import torch

    torch.set_num_threads(THREADS)
    torch.use_deterministic_algorithms(True)
    return torch


def make_net():
    torch = _torch()
    nn = torch.nn

    class Net(nn.Module):
        def __init__(self):
            super().__init__()
            self.conv1 = nn.Conv1d(4, 32, 9)
            self.conv2 = nn.Conv1d(32, 32, 7)
            self.head1 = nn.Linear(128, 32)
            self.drop = nn.Dropout(DROPOUT)
            self.head2 = nn.Linear(32, 1)

        def tower(self, x):                                           # (n, 4, 84) -> (n, 32)
            h = torch.relu(self.conv1(x))
            h = torch.nn.functional.max_pool1d(h, 3)
            h = torch.relu(self.conv2(h))
            return h.max(dim=2).values

        def site(self, codes):                                        # (n, 2, 84) long codes -> (n, 64)
            oh = torch.nn.functional.one_hot(codes, 5)[..., :4].permute(0, 1, 3, 2).float()      # (n, 2, 4, 84)
            n = oh.shape[0]
            t = self.tower(oh.reshape(n * 2, 4, WIN)).reshape(n, 64)         # [W_L, W_R] of each site, side by side
            return t

        def forward(self, vec, ctx):                                  # (n, 64), (n, 64) -> logits (n,)
            return self.head2(self.drop(torch.relu(self.head1(torch.cat([vec, ctx], dim=1))))).squeeze(1)

    return Net()


def n_params(net) -> int:
    return int(sum(p.numel() for p in net.parameters()))


def _batch_scores(net, store: WindowStore, rows: list[dict], flip) -> "torch.Tensor":
    """Logits of ``rows`` (all in the same batch of clusters). ``flip(key) -> bool`` says whether a site is read reverse-complemented."""
    torch = _torch()
    uids = sorted({r["cluster_uid"] for r in rows})
    cidx = {u: i for i, u in enumerate(uids)}
    uniq: dict[str, int] = {}
    for u in uids:
        for k in store.pools[u]:
            uniq.setdefault(k, len(uniq))
    for r in rows:
        uniq.setdefault(r["row_id"], len(uniq))
    codes = np.empty((len(uniq), 2, WIN), dtype=np.uint8)
    for k, i in uniq.items():
        c = store.codes[k]
        codes[i] = flip_codes(c) if flip(k) else c
    vec = net.site(torch.from_numpy(codes.astype(np.int64)))
    pool_idx = [uniq[k] for u in uids for k in store.pools[u]]
    pool_own = [cidx[u] for u in uids for _ in store.pools[u]]
    sums = torch.zeros((len(uids), 64), dtype=vec.dtype).index_add(0, torch.tensor(pool_own), vec[torch.tensor(pool_idx)])
    cnt = torch.tensor([len(store.pools[u]) for u in uids], dtype=vec.dtype)
    t_idx = torch.tensor([uniq[r["row_id"]] for r in rows])
    t_cl = torch.tensor([cidx[r["cluster_uid"]] for r in rows])
    pool_sets = {u: set(store.pools[u]) for u in uids}
    extra = torch.tensor([0.0 if r["row_id"] in pool_sets[r["cluster_uid"]] else 1.0 for r in rows], dtype=vec.dtype)
    ctx = (sums[t_cl] + extra[:, None] * vec[t_idx]) / (cnt[t_cl] + extra)[:, None]
    return net(vec[t_idx], ctx)


def _by_cluster(rows: list[dict]) -> dict[str, list[dict]]:
    g: dict[str, list[dict]] = {}
    for r in rows:
        g.setdefault(r["cluster_uid"], []).append(r)
    return g


def predict_rows(net, store: WindowStore, rows: list[dict], batch_clusters: int = BATCH_CLUSTERS) -> np.ndarray:
    """Mean probability of the two orientations, in the order of ``rows``."""
    torch = _torch()
    net.eval()
    groups = sorted(_by_cluster(rows).items())
    pos = {r["row_id"]: i for i, r in enumerate(rows)}
    out = np.zeros(len(rows))
    with torch.no_grad():
        for b in range(0, len(groups), batch_clusters):
            rb = [r for _, g in groups[b:b + batch_clusters] for r in g]
            p = np.zeros(len(rb))
            for orient in (False, True):
                p += torch.sigmoid(_batch_scores(net, store, rb, lambda k, o=orient: o)).numpy().astype(float)
            for r, v in zip(rb, p / 2):
                out[pos[r["row_id"]]] = v
    return out


def weighted_bce(p: np.ndarray, y: np.ndarray, w: np.ndarray) -> float:
    p = np.clip(p, 1e-7, 1 - 1e-7)
    return float(np.sum(w * -(y * np.log(p) + (1 - y) * np.log(1 - p))))


# ------------------------------------------------------------------------------------------------ the learner
class CNNLearner:
    name = "cnn"

    def __init__(self, store: WindowStore, max_epochs: int = MAX_EPOCHS, patience: int = PATIENCE, batch_clusters: int = BATCH_CLUSTERS):
        self.store, self.max_epochs, self.patience, self.batch_clusters = store, max_epochs, patience, batch_clusters

    def fit(self, train_rows, valid_rows=None, epochs=None):
        torch = _torch()
        torch.manual_seed(SEED)
        net = make_net()
        opt = torch.optim.Adam(net.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
        y_all = O.labels(train_rows)
        w_all = O.row_weights(train_rows) * len(train_rows)
        pos = {r["row_id"]: i for i, r in enumerate(train_rows)}
        groups = sorted(_by_cluster(train_rows).items())
        flip_rng = np.random.default_rng([SEED, 1])
        use_valid = valid_rows is not None and len(valid_rows) > 0
        if use_valid:
            yv, wv = O.labels(valid_rows), O.row_weights(valid_rows)
        n_epochs = self.max_epochs if epochs is None else int(epochs)
        best, best_ep, best_state, bad, history = float("inf"), None, None, 0, []
        for ep in range(1, n_epochs + 1):
            net.train()
            order = np.random.default_rng([SEED, 2, ep]).permutation(len(groups))
            tot = 0.0
            for b in range(0, len(order), self.batch_clusters):
                rb = [r for i in order[b:b + self.batch_clusters] for r in groups[i][1]]
                flips: dict[str, bool] = {}

                def flip(k):
                    if k not in flips:
                        flips[k] = bool(flip_rng.random() < 0.5)
                    return flips[k]

                logit = _batch_scores(net, self.store, rb, flip)
                ix = [pos[r["row_id"]] for r in rb]
                loss = (torch.from_numpy(w_all[ix]).float() * torch.nn.functional.binary_cross_entropy_with_logits(
                    logit, torch.from_numpy(y_all[ix]).float(), reduction="none")).mean()
                opt.zero_grad()
                loss.backward()
                opt.step()
                tot += loss.item() * len(rb)
            rec = dict(epoch=ep, train_loss=tot / max(1, len(train_rows)))
            if use_valid:
                v = weighted_bce(predict_rows(net, self.store, valid_rows), yv, wv)
                rec["valid_loss"] = v
                if v < best:
                    best, best_ep, bad = v, ep, 0
                    best_state = {k: t.detach().clone() for k, t in net.state_dict().items()}
                else:
                    bad += 1
            history.append(rec)
            if use_valid and epochs is None and bad >= self.patience:
                break
        if use_valid and best_state is not None:
            net.load_state_dict(best_state)
        net.eval()
        return net, dict(best_epoch=best_ep, epochs_run=len(history), history=history, params=n_params(net))

    def predict(self, model, rows) -> np.ndarray:
        return predict_rows(model, self.store, rows, self.batch_clusters)

    def save(self, model, path) -> None:
        save_model(model, path)


def save_model(net, path) -> None:
    names = sorted(net.state_dict())
    head = json.dumps([[n, list(net.state_dict()[n].shape)] for n in names]).encode() + b"\n"
    with open(path, "wb") as fh:
        fh.write(head)
        for n in names:
            fh.write(np.ascontiguousarray(net.state_dict()[n].detach().numpy().astype("<f4")).tobytes())


def load_model(path):
    torch = _torch()
    raw = Path(path).read_bytes()
    head, _, body = raw.partition(b"\n")
    net, off, sd = make_net(), 0, {}
    for n, shape in json.loads(head):
        size = int(np.prod(shape))
        sd[n] = torch.from_numpy(np.frombuffer(body, dtype="<f4", count=size, offset=off * 4).reshape(shape).copy())
        off += size
    net.load_state_dict(sd)
    net.eval()
    return net


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    O.add_common_args(ap)
    ap.add_argument("--manifest", required=True, help="the feature-job manifest (references, places and segments of every run)")
    a = ap.parse_args(argv)

    def make(gate):
        return CNNLearner(build_store(a.manifest, {r["species"] for r in gate}))

    return O.run_learner_cli(a, "cnn", make, need=("torch",))


if __name__ == "__main__":
    sys.exit(main())
