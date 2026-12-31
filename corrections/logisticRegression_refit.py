#!/usr/bin/env python
# coding: utf-8

# Logistic regression of host gene expression to predict viral presence
# last modified: May 4th, 2024
# Corrected: covariate row alignment, explicit host/virus row alignment,
# and labelled weight columns. See CORRECTION notes inline.

import os
import time
import numpy as np
import pandas as pd
import pickle
import sys
from io import StringIO

import scipy
import scipy.special
from sklearn.linear_model import LogisticRegression

import anndata
import argparse

# Turn off warnings
import warnings

warnings.filterwarnings("ignore")

parser = argparse.ArgumentParser()
parser.add_argument("-covariates", "--covariates_kind", default="none", type=str)
parser.add_argument("-regularization", "--regularization", default="l1", type=str)
parser.add_argument("-genes_kind", "--genes_kind", default="hv", type=str)
parser.add_argument("-viruses_kind", "--viruses_kind", default="mac", type=str)
parser.add_argument("-scramble", "--scramble", default=False, type=bool)
parser.add_argument("-control", "--control", default="nocontrol", type=str)
parser.add_argument("-matrix", "--matrix", default="fullM", type=str)
parser.add_argument("-random_seed", "--random_seed", default=0, type=int)

args = parser.parse_args()
covariates_kind = args.covariates_kind
regularization = args.regularization
genes_kind = args.genes_kind
viruses_kind = args.viruses_kind
scramble = args.scramble
control = args.control
matrix = args.matrix
RANDOM_SEED = args.random_seed

np.random.seed(RANDOM_SEED)


def _design(Xsp, cov):
    """Sparse design matrix; never densified."""
    return scipy.sparse.hstack((Xsp, cov), format="csr") if cov is not None else Xsp.tocsr()


def _decision(model, Xsp, cov):
    """Exact decision function for binary liblinear logistic regression.

    sklearn computes X @ coef_.T + intercept_ and predicts classes_[(d > 0)].
    Doing the matvec on the sparse matrix is identical and avoids materialising
    (n_test x n_features), which is what forced the ~32 GB requirement.
    """
    return _design(Xsp, cov) @ model.coef_.ravel() + model.intercept_[0]


def _scores_from_decision(model, d, Y):
    """Accuracy, sensitivity and specificity from one pass.

    The sensitivity and specificity test sets in the original code are exactly
    the positive and negative halves of the overall test set, and they are
    disjoint, so one pass yields all three.
    """
    pred = model.classes_[(d > 0).astype(int)]
    Y = np.asarray(Y).ravel()
    ok = pred == Y
    pos, neg = Y > 0, Y == 0
    acc = ok.mean() if len(Y) else float("nan")
    sens = ok[pos].mean() if pos.any() else float("nan")
    spec = ok[neg].mean() if neg.any() else float("nan")
    return acc, sens, spec, scipy.special.expit(d)


def nd(array):
    return np.array(array).flatten()


# Load data
virus_data_path = os.environ.get("VIRUS_H5AD", "virus_no_mask.h5ad")
host_data_path = os.environ.get("HOST_H5AD", "macaque_QC_norm_leiden_celltypes.h5ad")

virus_adata = anndata.read_h5ad(virus_data_path)
host_adata = anndata.read_h5ad(host_data_path)

# Add unique barcode column
host_adata.obs["unique_bc"] = host_adata.obs["sample_barcode"].astype(
    "str"
) + host_adata.obs["barcode"].astype("str")
virus_adata.obs["unique_bc"] = virus_adata.obs["sample_barcode"].astype(
    "str"
) + virus_adata.obs.index.astype("str")
host_adata.obs.index = host_adata.obs["unique_bc"]
virus_adata.obs.index = virus_adata.obs["unique_bc"]

# Remove non macaque genes
host_adata = host_adata[
    host_adata.obs["species"] == "macaca_mulatta",
    host_adata.var["species"] == "macaca_mulatta",
]
# Remove null cell types
virus_adata = virus_adata[virus_adata.obs["celltype"].notnull(), :]

# Filter the host anndata matrix to contain only cells in filtered virus adata
host_adata = host_adata[host_adata.obs.unique_bc.isin(virus_adata.obs.unique_bc), :]

# Subset for top half of cells based on raw expression
if matrix == "halfM":
    summed_raw_counts = np.array(host_adata.raw.X.sum(axis=1)).flatten()
    thresh = np.quantile(summed_raw_counts, 0.5)
    host_adata = host_adata[summed_raw_counts > thresh]
    virus_adata = virus_adata[summed_raw_counts > thresh]

# Filter the host anndata matrix to only contain macaque genes and the viral cells
if (
    genes_kind == "all"
):  # options: 'all', 'hv', 'threshN' with N being the lowest count sum over all cells to keep a gene
    host_adata = host_adata[host_adata.obs.unique_bc.isin(virus_adata.obs.unique_bc), :]
elif genes_kind == "hv":
    host_adata = host_adata[
        host_adata.obs.unique_bc.isin(virus_adata.obs.unique_bc),
        host_adata.var.highly_variable == True,
    ]
elif "thresh" in genes_kind:
    thresh = int(genes_kind[6:])
    host_adata = host_adata[
        host_adata.obs.unique_bc.isin(virus_adata.obs.unique_bc),
        host_adata.X.sum(axis=0) >= thresh,
    ]

# Train and test using only neutrophils
if control == "neutrophils":
    index = virus_adata.obs["celltype"].isin(["Immature neutrophils"])
    virus_adata = virus_adata[index, :]
    host_adata = host_adata[index, :]
    print("USING NEUTROPHIL CONTROL")

# Select test cells such that they are of the same cell types as training cells
if control == "equalprop":
    print("USING EQUAL PROPORTIONS")

# Define viruses to train models on
# All 'macaque only' and 'shared' viruses
top_viruses_supp = [
    "u39566",
    "u102540",
    "u11150",
    "u10",
    "u288819",
    "u290519",
    "u10240",
    "u183255",
    "u1001",
    "u100291",
    "u103829",
    "u110641",
    "u181379",
    "u202260",
    "u135858",
    "u101227",
    "u100188",
    "u27694",
    "u34159",
    "u100245",
    "u10015",
    "u100733",
    "u100173",
    "u100196",
    "u100599",
    "u100644",
    "u100296",
    "u100017",
    "u100002",
    "u100012",
    "u100024",
    "u100048",
    "u100302",
    "u100074",
    "u100289",
    "u100026",
    "u100111",
    "u100139",
    "u100154",
    "u100251",
    "u100177",
    "u100215",
    "u100049",
    "u100000",
    "u100001",
    "u100007",
    "u100004",
    "u100011",
    "u100093",
    "u100116",
    "u100019",
    "u100076",
    "u100028",
    "u100153",
    "u100031",
    "u100145",
    "u102324",
    "u134800",
]
# Viruses shown in manuscript main figures
top_viruses_top7 = [
    "u10",
    "u102540",
    "u11150",
    "u202260",
    "u39566",
    "u134800",
    "u102324",
]

if viruses_kind == "supp":
    top_viruses = top_viruses_supp
    print("Using all 'macaque only' and 'shared' viruses")
elif viruses_kind == "top7":
    top_viruses = top_viruses_top7
    print("Using 7 viruses shown in manuscript main figures")

# Align virus_adata rows to host_adata rows by barcode.
# The original script indexed virus_adata with masks computed from host_adata,
# which is only valid if the two objects share a row order. Make that explicit.
virus_adata = virus_adata[host_adata.obs["unique_bc"].to_numpy(), :]
assert (
    host_adata.obs["unique_bc"].to_numpy() == virus_adata.obs["unique_bc"].to_numpy()
).all(), "host and virus matrices are not row-aligned"

# create smaller adata containing only the viruses of interest
virus_adata = virus_adata[:, virus_adata.var.index.isin(top_viruses)]
clusters = np.array(virus_adata.obs.celltype_clusters.unique())

# Precompute labels and cell-type labels as plain arrays. AnnData view
# materialisation inside the sampling loop dominated runtime; numpy indexing
# reproduces the identical selection, including the np.random call sequence.
_VIR_IDS = virus_adata.var.index.tolist()
_Y_ALL = np.asarray(virus_adata.X.todense())
_CT_ALL = virus_adata.obs["celltype"].to_numpy()

# order
top_viruses = virus_adata.var.index.tolist()


# function for data selection
def select_rows(virus_adata_, equal_pos_neg=True):
    """Positional row selection only. Consumes the RNG exactly as before so a
    resumed run reproduces the same stream without rebuilding the matrices."""
    """Returns training data for a logistic regression model.
    This time, only cells in top 3rd will be considered for training.

    parameters
    ------
    host_adata : contains gene expression matrix
    virus_adata : contains viral counts
    virus : which virus to extract
    covariates : list of covariates to include, must be column names in the adata.obs dataframe

    returns
    ------
    X : numpy array of shape sample by genes
    Y : numpy array shape sample by 1, where 0 or 1 is presence of absence of viruses in the sample
    """

    vcol = _VIR_IDS.index(virus_adata_.var.index[0])
    y_all = _Y_ALL[:, vcol]
    high_pos = np.flatnonzero(y_all > 0)
    low_pos = np.flatnonzero(y_all == 0)

    # equal positive and negative virus samples
    if equal_pos_neg == True:
        num_high = int(len(high_pos) / 2)
        num_low = int(len(low_pos) / 2)

        if num_high > num_low:
            N = num_low
        elif num_low >= num_high:
            N = num_high

        if control == "equalprop":
            high_sel = high_pos[
                np.random.choice(np.arange(num_high), size=N, replace=False)
            ]

            cts = pd.Series(_CT_ALL[high_sel]).unique()

            low_parts = []
            for ct in cts:
                n_high_ct = int((_CT_ALL[high_sel] == ct).sum())
                low_ct = low_pos[_CT_ALL[low_pos] == ct]
                low_parts.append(
                    low_ct[
                        np.random.choice(
                            np.arange(len(low_ct)), size=n_high_ct, replace=False
                        )
                    ]
                )
            low_sel = np.concatenate(low_parts) if low_parts else np.array([], dtype=int)

        else:
            high_sel = high_pos[
                np.random.choice(np.arange(num_high), size=N, replace=False)
            ]
            low_sel = low_pos[
                np.random.choice(np.arange(num_low), size=N, replace=False)
            ]
    else:
        high_sel, low_sel = high_pos, low_pos

    return np.concatenate((high_sel, low_sel)), y_all


def build_design(host_adata, rows, y_all, covariate_array=None):
    """Gene block, labels and covariates from the one positional row index.

    CORRECTION: the published code stacked the gene block positives-first but
    selected the covariate rows with a boolean mask, which returns them in the
    original matrix order. Both blocks come from `rows` here, so they align.
    """
    X = host_adata.X[rows, :]
    Y = y_all[rows].reshape(-1, 1)
    selected_bc = host_adata.obs["unique_bc"].to_numpy()[rows]
    if covariate_array is not None:
        X = scipy.sparse.hstack((X, covariate_array[rows, :]))
    return (
        scipy.sparse.csr_matrix(X),
        Y,
        pd.Series(selected_bc, index=selected_bc, name="unique_bc"),
    )


# one hot encode the covariates
def one_hot_covariates(adata, covariate_list, return_sparse=True):
    """One hot encodes the covariates in covariate_list."""

    covariate_array = np.array(pd.get_dummies(adata.obs[covariate_list[0]]))

    for cov in covariate_list[1:]:
        covariate_array = np.concatenate(
            (covariate_array, np.array(pd.get_dummies(adata.obs[cov]))), axis=1
        )

    if return_sparse:
        return scipy.sparse.csr_array(covariate_array)
    else:
        return covariate_array


# deal with covariates
if covariates_kind == "none":
    covariates_array = None
    num_covariates = 0

elif covariates_kind == "donor_time":
    covariates_array = one_hot_covariates(
        host_adata, ["donor_animal", "dpi_clean_merged"]
    )
    num_covariates = covariates_array.shape[1]

num_genes = host_adata.shape[1]

result_dict = {
    "num_training": np.ones(len(top_viruses)),
    "test_sensitivity": np.ones(len(top_viruses)),
    "test_specificity": np.ones(len(top_viruses)),
    "test_score": np.ones(len(top_viruses)),
    "num_training": np.ones(len(top_viruses)),
    "training_idx": [],
    "test_score": np.ones(len(top_viruses)),
    "weights": np.ones((len(top_viruses), num_genes + num_covariates + 1)),
    "true_all": [],
    "probabilities_all": [],
    "loss": [],
}


CKPT = os.environ.get("CKPT_DIR", "")
if CKPT:
    os.makedirs(CKPT, exist_ok=True)
_scr = "_scramble" if scramble else ""
_tag = f"{viruses_kind}_{genes_kind}_{matrix}_{covariates_kind}_{regularization}_{control}{_scr}_{RANDOM_SEED}"

for i, v in enumerate(top_viruses):
    print(str(v) + viruses_kind, flush=True)
    rows, y_all = select_rows(virus_adata[:, v])

    # RNG draws happen whether or not this virus is cached, to keep the stream identical
    # The original shuffles the SAME array in place a second time when
    # scrambling, which composes the two permutations; replicate exactly.
    rand_index = np.arange(len(rows))
    np.random.shuffle(rand_index)
    perm_1 = rand_index.copy()
    if scramble == True:
        np.random.shuffle(rand_index)
        perm_2 = rand_index.copy()

    cpath = os.path.join(CKPT, f"{_tag}__{v}.npz") if CKPT else ""
    if cpath and os.path.exists(cpath):
        z = np.load(cpath, allow_pickle=True)
        result_dict["training_idx"].append(pd.Series(z["training_idx"]))
        result_dict["num_training"][i] = int(z["num_training"])
        result_dict["test_score"][i] = float(z["test_score"])
        result_dict["test_sensitivity"][i] = float(z["test_sensitivity"])
        result_dict["test_specificity"][i] = float(z["test_specificity"])
        result_dict["weights"][i, :] = z["weights"]
        result_dict["probabilities_all"].append(z["probabilities"].astype(np.float64))
        result_dict["true_all"].append(z["true"].astype(np.float64))
        result_dict["loss"].append([])
        print(f"  cached {v}", flush=True)
        continue

    _t0 = time.time()
    X, Y, training_idx = build_design(host_adata, rows, y_all, covariates_array)
    _t_build = time.time() - _t0
    result_dict["training_idx"].append(training_idx)
    X = X[perm_1, :]
    Y = Y[perm_1, :]
    if scramble == True:
        Y = Y[perm_2, :]
    result_dict["num_training"][i] = X.shape[0]
    result_dict["loss"].append([])

    _t0 = time.time()
    model = LogisticRegression(
        random_state=RANDOM_SEED, penalty=regularization, solver="liblinear"
    ).fit(X, Y)
    _t_fit = time.time() - _t0

    _t0 = time.time()
    test_mask = (~host_adata.obs.unique_bc.isin(training_idx)).to_numpy()
    coef = model.coef_.ravel()
    d_full = host_adata.X @ coef[:num_genes]
    if covariates_kind != "none":
        d_full = d_full + covariates_array @ coef[num_genes:]
    d_full = np.asarray(d_full).ravel() + model.intercept_[0]

    d = d_full[test_mask]
    Y_test = y_all[test_mask]
    acc, sens, spec, p1 = _scores_from_decision(model, d, Y_test)
    probs = np.column_stack((1.0 - p1, p1)).flatten()
    _t_score = time.time() - _t0
    _t0 = time.time()

    result_dict["test_score"][i] = acc
    result_dict["test_sensitivity"][i] = sens
    result_dict["test_specificity"][i] = spec
    result_dict["probabilities_all"].append(probs)
    result_dict["true_all"].append(Y_test)
    result_dict["weights"][i, :] = np.hstack(
        (model.intercept_[:, None], model.coef_)
    ).flatten()
    result_dict["weight_terms"] = (
        ["intercept"] + host_adata.var.index.tolist()
        + [f"covariate_{j}" for j in range(num_covariates)]
    )
    # CORRECTION: column 0 of each weights row is the intercept, so the gene
    # coefficients start at column 1. The published notebook sliced
    # [:num_genes], shifting every gene label by one position.
    result_dict["gene_weight_slice"] = (1, num_genes + 1)

    if cpath:
        np.savez(
            cpath + ".tmp.npz",
            training_idx=training_idx.to_numpy().astype(str),
            num_training=X.shape[0], test_score=acc,
            test_sensitivity=sens, test_specificity=spec,
            weights=result_dict["weights"][i, :],
            probabilities=probs, true=Y_test.astype(np.int8),
        )
        os.replace(cpath + ".tmp.npz", cpath)
    print(f"  TIMING {v} n={X.shape[0]} build={_t_build:.2f}s fit={_t_fit:.2f}s score={_t_score:.2f}s save={time.time()-_t0:.2f}s", flush=True)

if "weight_terms" not in result_dict:
    result_dict["weight_terms"] = (
        ["intercept"] + host_adata.var.index.tolist()
        + [f"covariate_{j}" for j in range(num_covariates)]
    )
    result_dict["gene_weight_slice"] = (1, num_genes + 1)

# save results
result_dict["viruses"] = top_viruses

if scramble == True:
    with open(
        f"{viruses_kind}_viruses_{genes_kind}_genes_{matrix}_cov_{covariates_kind}_{regularization}_{control}_scramble_{RANDOM_SEED}.pickle",
        "wb",
    ) as handle:
        pickle.dump(result_dict, handle, protocol=pickle.HIGHEST_PROTOCOL)
else:
    with open(
        f"{viruses_kind}_viruses_{genes_kind}_genes_{matrix}_cov_{covariates_kind}_{regularization}_{control}_{RANDOM_SEED}.pickle",
        "wb",
    ) as handle:
        pickle.dump(result_dict, handle, protocol=pickle.HIGHEST_PROTOCOL)
