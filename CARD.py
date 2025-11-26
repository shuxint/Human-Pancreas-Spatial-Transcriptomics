import anndata as ad
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import sparse

# ------------------------------
# Path configuration (consistent with the existing project)
# ------------------------------
SP_PATH = Path("pancreas_work/adata_sp.h5ad")
SC_PATH = Path("pancreas_work/adata_sc.h5ad")
W_LINEAR_CSV = Path("pancreas_work/linear_proportions_lstsq.csv")

OUT_H5AD = Path("pancreas_work/adata_sp_card.h5ad")
OUT_CSV  = Path("pancreas_work/card_proportions.csv")

# ------------------------------
# Hyperparameters (adjust as needed)
# ------------------------------
LAMBDA_REG = 0.1     # Spatial regularization lambda
LR         = 1e-4    # Learning rate (small to avoid numerical instability)
N_ITER     = 500     # Number of iterations
PRINT_EVERY = 50


# --------- Helper functions consistent with baseline_model ---------
def pick_layer(adata, prefer=("normalized", "log_normalized", "X")):
    """Select an expression matrix layer from AnnData, following baseline_model.py."""
    for key in prefer:
        if key == "X":
            return adata.X, "X"
        if hasattr(adata, "layers") and key in adata.layers:
            return adata.layers[key], key
    return adata.X, "X"


def to_dense(x):
    """Convert a sparse matrix to a dense NumPy array."""
    if sparse.issparse(x):
        return x.toarray()
    return np.asarray(x)


def assert_finite(name, arr):
    """Check for NaN or Inf and raise an error without imputation."""
    a = np.asarray(arr)
    if not np.isfinite(a).all():
        n_nan    = np.isnan(a).sum()
        n_posinf = np.isposinf(a).sum()
        n_neginf = np.isneginf(a).sum()
        raise ValueError(
            f"[ERR] {name} contains invalid values: nan={n_nan}, +inf={n_posinf}, -inf={n_neginf}"
        )
    print(f"[CHECK] {name}: all finite, shape={a.shape}")


# ------------------------------
# 1. Construct Y, X_ref, W_init, and L following the baseline approach
# ------------------------------
def load_data():
    print("[INFO] Loading AnnData...")
    adata_sp = ad.read_h5ad(SP_PATH)
    adata_sc = ad.read_h5ad(SC_PATH)

    if "cell_type" not in adata_sc.obs:
        raise KeyError("adata_sc.obs is missing the 'cell_type' column required by the baseline")

    # ---- 1) Select expression matrices using the same logic as baseline_model ----
    Y_mat, sp_layer = pick_layer(adata_sp)      # May be genes x spots or spots x genes
    X_sc_all, sc_layer = pick_layer(adata_sc)   # Single-cell expression

    genes_sp = pd.Index(adata_sp.var_names)
    genes_sc = pd.Index(adata_sc.var_names)
    genes = genes_sp.intersection(genes_sc)
    if len(genes) < 500:
        raise ValueError(f"Too few shared genes: {len(genes)}")

    sp_idx = genes_sp.get_indexer(genes)
    sc_idx = genes_sc.get_indexer(genes)

    # Determine orientation from dimensions: (cells x genes) or (genes x cells)
    Y_sel = Y_mat[:, sp_idx] if Y_mat.shape[1] == len(genes_sp) else Y_mat[sp_idx, :]
    X_sc_sel = X_sc_all[:, sc_idx] if X_sc_all.shape[1] == len(genes_sc) else X_sc_all[sc_idx, :]

    Y = to_dense(Y_sel)      # May be G x S or S x G
    X_sc = to_dense(X_sc_sel)

    # Follow the baseline convention: rows of Y represent genes
    if Y.shape[0] != len(genes) and Y.shape[1] == len(genes):
        Y = Y.T
    assert Y.shape[0] == len(genes), f"Incorrect gene axis in Y: {Y.shape}"

    # ---- 2) Construct X_ref using mean expression for each cell type ----
    cell_types = adata_sc.obs["cell_type"].astype(str).values
    ct_levels = pd.Index(sorted(pd.unique(cell_types)))

    X_cols = []
    for ct in ct_levels:
        mask = (cell_types == ct)
        if mask.sum() == 0:
            raise ValueError(f"[ERR] cell_type='{ct}' has no cells in the single-cell data; mean expression cannot be computed")
        X_cols.append(X_sc[mask].mean(axis=0))
    X_ref = np.column_stack(X_cols)   # Shape may be G x K or K x G

    # Follow the baseline convention: rows of X_ref represent genes
    if X_ref.shape[0] != len(genes) and X_ref.shape[1] == len(genes):
        X_ref = X_ref.T
    assert X_ref.shape == (len(genes), len(ct_levels)), f"Unexpected X_ref shape: {X_ref.shape}"

    G, S = Y.shape
    K = X_ref.shape[1]
    print(f"[INFO] shapes: Genes={G}, Spots={S}, CellTypes={K}")

    # ---- 3) Load Laplacian L ----
    if "graph_L" not in adata_sp.obsp:
        raise KeyError("[ERR] adata_sp.obsp is missing 'graph_L'; run mock_spacial.py first")
    L = adata_sp.obsp["graph_L"]
    if not sparse.issparse(L):
        L = sparse.csr_matrix(L)
    L = L.astype(np.float64)

    if L.shape[0] != S or L.shape[1] != S:
        raise ValueError(f"[ERR] L must have shape (Spots x Spots) = ({S},{S}); found {L.shape}")

    # ---- 4) Baseline W_init (linear least-squares estimates) ----
    if not W_LINEAR_CSV.exists():
        raise FileNotFoundError(f"[ERR] Cannot find {W_LINEAR_CSV}; run baseline_model.py first")

    dfW_init = pd.read_csv(W_LINEAR_CSV, index_col=0)
    W_init = dfW_init.values.astype(np.float64)   # Spots×CellTypes = S×K
    ct_from_W = dfW_init.columns.astype(str)

    if W_init.shape != (S, K):
        raise ValueError(f"[ERR] Unexpected W_init shape: {W_init.shape}; expected ({S},{K})")

    # Ensure consistent cell-type ordering
    if list(ct_from_W) != list(ct_levels):
        # Reorder X_ref to match the baseline column order
        order = [ct_levels.get_loc(ct) for ct in ct_from_W]
        X_ref = X_ref[:, order]
        ct_levels = ct_from_W
        print("[INFO] Re-ordered X_ref to match W_init columns")

    # ---- 5) Strictly check all matrices for NaN or Inf ----
    assert_finite("Y (G×S)", Y)
    assert_finite("X_ref (G×K)", X_ref)
    assert_finite("W_init (S×K)", W_init)
    if sparse.issparse(L):
        assert_finite("L.data", L.data)
    else:
        assert_finite("L", L)

    return adata_sp, Y, X_ref, L, W_init, list(ct_levels)


# ------------------------------
# 2. Optimize W using the objective function in the paper
#     min_W ||Y - X_ref W^T||_F^2 + λ Tr(W^T L W)
# ------------------------------
def card_optimize(Y, X_ref, L, W_init,
                  lambda_reg=LAMBDA_REG,
                  lr=LR,
                  n_iter=N_ITER,
                  print_every=PRINT_EVERY):

    Y = np.asarray(Y, dtype=np.float64)          # G×S
    X = np.asarray(X_ref, dtype=np.float64)      # G×K
    W = np.asarray(W_init, dtype=np.float64)     # S×K

    G, S = Y.shape
    G2, K = X.shape
    assert G == G2
    assert W.shape == (S, K)

    if not sparse.issparse(L):
        L = sparse.csr_matrix(L)
    L = L.tocsr()

    print("[INFO] Start CARD optimization (full objective)...")
    for it in range(1, n_iter + 1):
        # ----- data term -----
        # recon = X_ref W^T   (G×K)(K×S) = G×S
        recon = X @ W.T
        E = recon - Y                     # G×S
        # grad_data: 2 * (E^T X)          (S×G)(G×K) = S×K
        grad_data = 2.0 * (E.T @ X)

        # ----- spatial term -----
        # Tr(W^T L W) gradient = 2 L W
        LW = L.dot(W)                     # S×K
        grad_spatial = 2.0 * lambda_reg * LW

        grad = grad_data + grad_spatial

        # ---- Gradient descent update ----
        W -= lr * grad

        # ---- Projection: nonnegativity and unit row sums ----
        W[W < 0] = 0.0
        row_sums = W.sum(axis=1, keepdims=True)
        row_sums[row_sums == 0] = 1.0
        W /= row_sums

        if it % print_every == 0 or it == 1 or it == n_iter:
            recon = X @ W.T
            data_loss = np.linalg.norm(Y - recon, ord="fro") ** 2
            spatial_term = np.sum(W * L.dot(W))
            total_loss = data_loss + lambda_reg * spatial_term
            print(
                f"[iter {it:4d}] total={total_loss:.6e} | "
                f"data={data_loss:.6e} | spatial={spatial_term:.6e}"
            )

            # Check again for NaN to prevent numerical instability
            if not np.isfinite(total_loss):
                raise FloatingPointError(
                    f"Loss became NaN/Inf at iteration {it}; "
                    f"try reducing LR or LAMBDA_REG."
                )

    return W


# ------------------------------
# 3. Main function
# ------------------------------
def main():
    adata_sp, Y, X_ref, L, W_init, ct_names = load_data()

    W_card = card_optimize(Y, X_ref, L, W_init)

    # Save results to AnnData and CSV
    adata_sp.obsm["W_card"] = W_card
    adata_sp.uns["card_cell_types"] = ct_names

    dfW_card = pd.DataFrame(W_card, index=adata_sp.obs_names, columns=ct_names)
    dfW_card.to_csv(OUT_CSV)
    adata_sp.write_h5ad(OUT_H5AD, compression="lzf")

    print("[OK] Saved CARD proportions to:", OUT_CSV)
    print("[OK] Saved AnnData with W_card to:", OUT_H5AD)


if __name__ == "__main__":
    main()
