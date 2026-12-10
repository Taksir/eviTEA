#!/usr/bin/env python3
"""The LightGBM gate of Part 2 (analysis freeze v4, sections 8.1 and 8.3). The procedure around it (inner folds, threshold t, outer
fit) is ``objective.run_outer``.

Settings (section 8.1): binary objective, 300 trees without early stopping, learning rate 0.05, 15 leaves, feature fraction 0.8, no
bagging, minimum rows per leaf max(5, round(0.02 x training rows)) (halves up), native NaN handling, 4 threads, deterministic mode,
seed 20261211. LightGBM 4.7.0 is required (the script stops on another version). Input: the 54 features of section 6.

Row weights (section 8.3) come from ``objective.row_weights`` (they sum to 1). They are multiplied by the number of training rows,
so that the mean weight is 1. Only the scale changes. It keeps the default ``min_sum_hessian_in_leaf`` from blocking splits.
Rows with level "middle" or "already called" are not trained on.

Run::

    python3 train_lgbm.py --rows features/*.rows.tsv.gz --features features/*.features.parquet --folds folds/fold_roles.tsv \\
        --layer ctx/layer.tsv.gz --truth ctx/truth_scoped.tsv.gz --out gates/lgbm
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import objective as O  # noqa: E402

SEED = O.SEED_LGBM
N_TREES, LEARNING_RATE, NUM_LEAVES, FEATURE_FRACTION, THREADS = 300, 0.05, 15, 0.8, 4


def min_rows_per_leaf(n_train: int) -> int:
    return max(5, int(math.floor(0.02 * n_train + 0.5)))


def params(n_train: int) -> dict:
    return dict(objective="binary", learning_rate=LEARNING_RATE, num_leaves=NUM_LEAVES, feature_fraction=FEATURE_FRACTION,
                bagging_fraction=1.0, bagging_freq=0, min_data_in_leaf=min_rows_per_leaf(n_train), num_threads=THREADS,
                deterministic=True, force_row_wise=True, seed=SEED, feature_fraction_seed=SEED, verbosity=-1,
                use_missing=True, zero_as_missing=False)


class LGBMLearner:
    name = "lgbm"

    def __init__(self, n_trees: int = N_TREES):
        self.n_trees = n_trees

    @staticmethod
    def matrix(rows) -> np.ndarray:
        return np.vstack([r["feat"] for r in rows]).astype(float)

    def fit(self, train_rows, valid_rows=None, epochs=None):
        import lightgbm as lgb

        x, y = self.matrix(train_rows), O.labels(train_rows)
        w = O.row_weights(train_rows) * len(train_rows)
        p = params(len(train_rows))
        ds = lgb.Dataset(x, label=y, weight=w, params=dict(min_data_in_leaf=p["min_data_in_leaf"], feature_pre_filter=False), free_raw_data=False)
        booster = lgb.train(p, ds, num_boost_round=self.n_trees)
        return booster, dict(best_epoch=None, trees=self.n_trees, min_data_in_leaf=p["min_data_in_leaf"])

    def predict(self, model, rows) -> np.ndarray:
        return np.asarray(model.predict(self.matrix(rows)), dtype=float)

    def save(self, model, path) -> None:
        model.save_model(str(path))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    O.add_common_args(ap)
    a = ap.parse_args(argv)
    return O.run_learner_cli(a, "lgbm", lambda gate: LGBMLearner(), need=("lightgbm",))


if __name__ == "__main__":
    sys.exit(main())
