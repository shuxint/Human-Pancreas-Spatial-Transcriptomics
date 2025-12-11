# Human Pancreas Spatial Transcriptomics Baseline Project

This repository contains a set of reproducible Python scripts for preprocessing, slicing, pseudo-spatial construction, baseline deconvolution modeling, and visualization of a **human pancreas** dataset using **Scanpy** and **AnnData**.  


---
## Data Source

```
https://openproblems.bio/datasets/openproblems_v1/pancreas
```

##  Project Structure

```
Human pancreas project/
│
├── dataset.h5ad                 # Raw AnnData file (combined scRNA + spatial)
├── data_sclicing.py             # Split dataset into spatial and scRNA subsets
├── data_observation.py          # Preprocess, normalize, PCA, and neighbor graph
├── mock_spacial.py              # Construct pseudo-spatial coordinates and Laplacian
├── baseline_model.py            # Linear least-squares baseline deconvolution
├── data_visualization.py        # UMAP, heatmaps, cell-type distributions
└── pancreas_work/               # Output directory for intermediate and final files
```

---

## 1. Environment Setup

### Requirements  
```bash
python>=3.10
scanpy
anndata
numpy
pandas
matplotlib
seaborn
scipy
scikit-learn
```

Install dependencies using:
```bash
pip install scanpy anndata numpy pandas matplotlib seaborn scipy scikit-learn
```

---

## 2. Workflow Overview 

| Step | Script | Purpose                                                         | Input | Output |
|------|---------|-----------------------------------------------------------------|--------|---------|
| 1.   | `data_observation.py` | Preprocess, filter, normalize, PCA, neighbors                   | `dataset.h5ad` | `pancreas_full_pca50_neighbors.h5ad` |
| 2.   | `data_visualization.py` | Visualize UMAP, heatmaps, residuals, and cell type distribution | processed `.h5ad` | `.png` plots |
| 3.   | `data_sclicing.py` | Identify scRNA data                                             | `dataset.h5ad` | `adata_sc.h5ad` |
| 4.   | `mock_spacial.py` | Construct spatial coordinates using KNN/UMAP                    | `dataset.h5ad` | `adata_sp.h5ad` (with `.obsm['spatial']`) |
| 5.   | `baseline_model.py` | Perform baseline model (linear least squares)                   | `adata_sp.h5ad`, `adata_sc.h5ad` | `linear_proportions_lstsq.csv`, `linear_residual_l2_lstsq.csv` |


---

## 3. Script Details

### `data_observation.py`
- **Function:** Basic QC and dimensionality reduction.
- **Key Operations:**
  - Load full dataset (`dataset.h5ad`)
  - Apply `log_normalized` layer
  - Filter low-quality cells/genes
  - Identify 2,000 highly variable genes
  - Scale → PCA (50 PCs) → Compute neighbors
- **Output:** `pancreas_work/pancreas_full_pca50_neighbors.h5ad`

---

### `data_visualization.py`
- **Function:** Generate UMAP & expression-level heatmaps.
- **Steps:**
  - Compute UMAP from PCA representation.
  - Save colored UMAP plots by cell type / batch / tech.
  - Generate bar plot for cell-type counts.
  - Build top-300-spot similarity heatmap using cosine similarity.
- **Output Files:**
  - `umap_by_celltype.png`
  - `celltype_bar.png`
  - `heatmap_per_spot.png`

---

### `data_sclicing.py`
- **Function:** Automatically detects and separates **spatial** vs **scRNA-seq** modalities.
- **Logic:**  
  - Checks `.obs["tech"]`, `in_tissue`, `array_row`, etc.  
  - Assigns boolean masks to extract subsets.  
  - Writes `adata_sp.h5ad` and `adata_sc.h5ad`.

---

### `mock_spacial.py`
- **Function:** Build a **spatial** representation from scRNA data.
- **Pipeline:**
  - Run PCA & KNN to get adjacency matrices (`connectivities`, `distances`)
  - Derive UMAP or fallback to PCA for `.obsm["spatial"]`
  - Save spatial data for later modeling

---

### `baseline_model.py`
- **Function:** Implement linear least-squares (Lstsq) baseline deconvolution.
- **Workflow:**
  1. Align genes between `adata_sp` and `adata_sc`.
  2. Compute reference expression matrix `X_ref` by averaging each cell type.
  3. Estimate spot-celltype proportions `W_hat` via linear least squares.
  4. Normalize proportions per spot.
  5. Save `linear_proportions_lstsq.csv` & residual diagnostics.
- **Visualization Outputs:**
  - Per-cell-type heatmaps (`linear_prop_*.png`)
  - Residual histogram (`linear_residual_hist.png`)
  - Global mean bar chart (`linear_global_mean_props.png`)

---


## 4. Execution Order 

```bash
python data_observation.py
python data_visualization.py
python data_sclicing.py
python mock_spacial.py
python baseline_model.py
```

---

## 5. Output Summary

| Output Type | File | Description |
|--------------|------|-------------|
| Processed data | `pancreas_work/adata_sp_with_linear.h5ad` | spatial data with linear deconvolution results |
| CSV | `linear_proportions_lstsq.csv` | cell-type proportions per spot |
| CSV | `linear_residual_l2_lstsq.csv` | residual L2 errors |
| Figures | `linear_prop_*.png`, `linear_residual_hist.png`, `linear_global_mean_props.png` | model visualization |
| Figures | `umap_by_*.png`, `heatmap_per_spot.png` | UMAP & similarity maps |

---

## 6. Notes

- All scripts assume a single input file `dataset.h5ad`.
- Intermediate files are saved under `pancreas_work/`.
- The baseline linear model can later be replaced with **Cell2location**, **DestVI**, or **RCTD** for benchmarking.
- Ensure sufficient memory (>8 GB RAM) for PCA and matrix operations.

---


---

## 7. Mathematical Foundations and Statistical Theory


### 7.1 Statistical Formulation of Spatial Deconvolution

Let the observed spatial transcriptomic expression matrix, reference
signature matrix, and latent cell-type composition matrix be defined as


```math
Y\in\mathbb{R}^{G\times S},\qquad
X\in\mathbb{R}^{G\times K},\qquad
W\in\mathbb{R}_{+}^{K\times S}.
```


The underlying linear mixture model is


```math
Y=XW+E,
```


where the stochastic error matrix is denoted by $E$. At the
individual gene and spatial-location level,


```math
Y_{gs}=\sum_{k=1}^{K}X_{gk}W_{ks}+\varepsilon_{gs}.
```


Under the working assumption of independent Gaussian errors,


```math
\varepsilon_{gs}\sim\mathcal{N}(0,\sigma^2),
```


the negative log-likelihood is


```math
-\ell(W,\sigma^2)
=
\frac{GS}{2}\log(2\pi\sigma^2)
+
\frac{1}{2\sigma^2}\|Y-XW\|_F^2.
```


Consequently, maximum likelihood estimation under fixed variance
reduces to a least-squares optimization problem.

### 7.2 Identifiability and Numerical Conditioning

The unconstrained least-squares estimator is


```math
\widehat W=(X^\top X)^{-1}X^\top Y,
```


provided that the reference matrix has full column rank.

Consider the singular value decomposition


```math
X=U\Sigma V^\top.
```


The numerical stability of the inverse problem is governed by


```math
\kappa_2(X)=\frac{\sigma_{\max}(X)}{\sigma_{\min}(X)}.
```


Highly correlated cell-type expression signatures produce small
singular values, potentially amplifying measurement noise and
increasing estimation variance. This motivates the introduction
of structured regularization.

### 7.3 Graph Laplacian and Spatial Dirichlet Energy

Let $A$ denote a symmetric, nonnegative spatial adjacency matrix.
The corresponding degree matrix and graph Laplacian are


```math
D_{ss}=\sum_{r=1}^{S}A_{sr},
\qquad L=D-A.
```


The spatial regularization functional is


```math
\mathcal{R}(W)=\mathrm{Tr}(WLW^\top).
```


Expanding the trace gives


```math
\mathrm{Tr}(WLW^\top)
=
\frac{1}{2}
\sum_{s=1}^{S}\sum_{r=1}^{S}
A_{sr}\|w_s-w_r\|_2^2.
```


This identity establishes the equivalence between graph-based
regularization and weighted pairwise compositional smoothing.

Because the adjacency matrix is symmetric and nonnegative,


```math
L\succeq 0.
```


For a connected graph,


```math
\mathrm{Null}(L)
=
\mathrm{span}\{\mathbf{1}_S\}.
```


Therefore, zero spatial Dirichlet energy corresponds to a
spatially constant composition field.

### 7.4 Spatially Regularized Objective Function

The CARD-inspired estimator is formulated as


```math
\widehat W_\lambda=
\underset{W\geq 0}{\mathrm{argmin}}
\left\{
\|Y-XW\|_F^2+
\lambda\mathrm{Tr}(WLW^\top)
\right\}.
```


The regularization parameter controls the trade-off between
transcriptomic reconstruction and spatial coherence.

When $\lambda=0$, the optimization separates across spatial
locations. Increasing $\lambda$ induces stronger dependence
between neighboring composition estimates.

### 7.5 Matrix Differential Calculus

Define the objective function


```math
\mathcal{J}(W)=
\|Y-XW\|_F^2+
\lambda\mathrm{Tr}(WLW^\top).
```


The differential of the reconstruction term is


```math
d\|Y-XW\|_F^2
=
2\mathrm{Tr}
\left[(XW-Y)^\top X\,dW\right].
```


For symmetric $L$, the spatial differential is


```math
d\mathrm{Tr}(WLW^\top)
=
2\mathrm{Tr}\left[(WL)^\top dW\right].
```


Combining both components yields


```math
\nabla_W\mathcal{J}(W)
=
2X^\top(XW-Y)+2\lambda WL.
```


The Hessian under column-wise vectorization is


```math
H_\lambda=
2\left[
I_S\otimes X^\top X+
\lambda L\otimes I_K
\right].
```


The objective is convex whenever $\lambda\geq0$.
Full column rank of $X$ is sufficient for strict convexity
and uniqueness of the unconstrained minimizer.

### 7.6 Sylvester Equation and Kronecker Representation

The first-order stationarity condition is


```math
X^\top XW+\lambda WL=X^\top Y.
```


This constitutes a Sylvester matrix equation.

Using the identity


```math
\mathrm{vec}(ABC)
=
(C^\top\otimes A)\mathrm{vec}(B),
```


the corresponding linear system becomes


```math
\left[
I_S\otimes X^\top X+
\lambda L\otimes I_K
\right]\mathrm{vec}(W)
=
\mathrm{vec}(X^\top Y).
```


Although this representation is theoretically useful, explicit
construction of the Kronecker matrix is computationally
prohibitive for large spatial transcriptomic datasets.

### 7.7 Spectral Decomposition and Graph Filtering

Consider the eigendecompositions


```math
X^\top X=UBU^\top,
\qquad
L=QMQ^\top,
```


where


```math
B=\mathrm{diag}(b_1,\ldots,b_K),
\qquad
M=\mathrm{diag}(\mu_1,\ldots,\mu_S).
```


Define the transformed coefficient matrix


```math
Z=U^\top WQ.
```


The Sylvester equation then reduces elementwise to


```math
(b_i+\lambda\mu_j)Z_{ij}
=
(U^\top X^\top YQ)_{ij}.
```


Hence,


```math
\widehat Z_{ij}
=
\frac{(U^\top X^\top YQ)_{ij}}
{b_i+\lambda\mu_j}.
```


The corresponding spectral shrinkage factor is


```math
h_{ij}(\lambda)
=
\frac{b_i}{b_i+\lambda\mu_j}.
```


High-frequency graph components undergo stronger attenuation,
providing a spectral interpretation of spatial regularization
as a graph-based low-pass filter.

### 7.8 Conditional Autoregressive Prior

For the spatial abundance field associated with cell type $k$,
define


```math
u_k=W_{k,:}^\top.
```


An intrinsic Gaussian conditional autoregressive prior admits
the formal density


```math
p(u_k\mid\tau)
\propto
\exp\left(-\frac{\tau}{2}u_k^\top Lu_k\right).
```


The corresponding full conditional distribution is


```math
u_{ks}\mid u_{k,-s},\tau
\sim
\mathcal{N}
\left(
\frac{\sum_r A_{sr}u_{kr}}{D_{ss}},
\frac{1}{\tau D_{ss}}
\right).
```


The conditional expectation is therefore a weighted average
of neighboring spatial abundances.

Combining the Gaussian working likelihood with the CAR penalty
produces the negative log-posterior


```math
-\log p(W\mid Y)
=
\frac{1}{2\sigma^2}\|Y-XW\|_F^2
+
\frac{\tau}{2}\mathrm{Tr}(WLW^\top)
+C.
```


The relationship between regularization and prior precision is


```math
\lambda=\sigma^2\tau.
```


The intrinsic CAR prior is improper without an identifying
constraint or other suitable treatment of the graph null space.
This simplified formulation provides a probabilistic motivation
for the implemented Laplacian penalty rather than an exact
reproduction of the original CARD probability model.

### 7.9 Karush-Kuhn-Tucker Optimality Conditions

The nonnegative optimization problem admits the Lagrangian


```math
\mathscr{L}(W,\Gamma)
=
\mathcal{J}(W)-\mathrm{Tr}(\Gamma^\top W).
```


The necessary and sufficient KKT conditions for this convex
problem are


```math
W\geq0,\qquad \Gamma\geq0,
```



```math
2X^\top(XW-Y)+2\lambda WL-\Gamma=0,
```



```math
\Gamma\odot W=0.
```


Complementary slackness characterizes the relationship between
active nonnegativity constraints and the estimated cell-type
abundances.

### 7.10 Projected Adaptive Moment Estimation

Let the stochastic or full-batch gradient be


```math
g_t=\nabla_W\mathcal{J}(W_{t-1}).
```


The Adam first- and second-moment estimates are


```math
m_t=\beta_1m_{t-1}+(1-\beta_1)g_t,
```



```math
v_t=\beta_2v_{t-1}+(1-\beta_2)g_t^{\odot2}.
```


Bias-corrected moment estimates are


```math
\widehat m_t=\frac{m_t}{1-\beta_1^t},
\qquad
\widehat v_t=\frac{v_t}{1-\beta_2^t}.
```


The projected update is


```math
W_t=
\max\left\{
0,
W_{t-1}-
\eta\frac{\widehat m_t}
{\sqrt{\widehat v_t}+\epsilon}
\right\}.
```


All nonlinear operations are applied elementwise.
The projection preserves nonnegativity throughout optimization.

For mini-batch implementations, spatial edges crossing batch
boundaries require explicit treatment to preserve the intended
full-graph objective.

## 8. Statistical Properties of the Regularized Estimator

### 8.1 Bias-Variance Decomposition

Under the correctly specified unconstrained Gaussian linear model,
the spectral estimator has expectation


```math
\mathbb{E}[\widehat Z_{ij}]
=
\frac{b_i}{b_i+\lambda\mu_j}Z_{ij}^{*}.
```


Its regularization-induced bias is


```math
\mathrm{Bias}(\widehat Z_{ij})
=
-\frac{\lambda\mu_j}
{b_i+\lambda\mu_j}Z_{ij}^{*}.
```


Under independent homoscedastic errors,


```math
\mathrm{Var}(\widehat Z_{ij})
=
\frac{\sigma^2b_i}
{(b_i+\lambda\mu_j)^2}.
```


Consequently,


```math
\mathrm{MSE}_{ij}(\lambda)
=
\frac{
\lambda^2\mu_j^2(Z_{ij}^{*})^2+
\sigma^2b_i
}{
(b_i+\lambda\mu_j)^2
}.
```


This decomposition formally explains the statistical trade-off
between variance reduction and regularization-induced bias.

### 8.2 Effective Degrees of Freedom

Define the vectorized design and penalty matrices


```math
\mathcal{X}=I_S\otimes X,
\qquad
P=L\otimes I_K.
```


The unconstrained smoothing matrix is


```math
S_\lambda=
\mathcal{X}
(\mathcal{X}^\top\mathcal{X}+\lambda P)^{-1}
\mathcal{X}^\top.
```


Its effective degrees of freedom are


```math
\mathrm{df}(\lambda)
=
\mathrm{Tr}(S_\lambda)
=
\sum_{i=1}^{K}\sum_{j=1}^{S}
\frac{b_i}{b_i+\lambda\mu_j}.
```


Increasing regularization reduces model flexibility by
attenuating nonconstant spatial components.

### 8.3 Frequentist Sampling Covariance

Let


```math
M_\lambda=
\mathcal{X}^\top\mathcal{X}+\lambda P.
```


The sampling covariance of the unconstrained estimator is


```math
\mathrm{Cov}(\widehat w_\lambda)
=
\sigma^2M_\lambda^{-1}
\mathcal{X}^\top\mathcal{X}
M_\lambda^{-1}.
```


This expression differs from the Bayesian posterior covariance,
which additionally reflects the assumed prior precision.

The covariance expression does not directly account for
nonnegativity constraints or post-hoc normalization.

### 8.4 Compositional Normalization and the Delta Method

Cell-type composition vectors belong to the probability simplex


```math
\Delta^{K-1}
=
\left\{
p\in\mathbb{R}^{K}:
p_k\geq0,\;
\sum_{k=1}^{K}p_k=1
\right\}.
```


For a nonzero nonnegative abundance vector,


```math
p=g(w)=\frac{w}{\mathbf{1}^\top w}.
```


The Jacobian of the normalization mapping is


```math
J_g(w)
=
\frac{I_K}{\mathbf{1}^\top w}
-
\frac{w\mathbf{1}^\top}
{(\mathbf{1}^\top w)^2}.
```


Given an abundance covariance matrix $\Sigma_w$,
the multivariate delta method gives


```math
\mathrm{Cov}(\widehat p)
\approx
J_g(w)\Sigma_wJ_g(w)^\top.
```


The resulting covariance matrix is singular because the
normalized components satisfy a deterministic sum constraint.

### 8.5 Hyperparameter Selection and Spatial Cross-Validation

For a candidate regularization grid,


```math
\Lambda=\{0.01,0.1,1,10\},
```


a general cross-validation criterion is


```math
\mathrm{CV}(\lambda)
=
\frac{1}{F}
\sum_{f=1}^{F}
\mathcal{E}_f(\lambda).
```


The selected regularization coefficient satisfies


```math
\widehat\lambda=
\underset{\lambda\in\Lambda}{\mathrm{argmin}}
\mathrm{CV}(\lambda).
```


Spatial dependence can invalidate independence assumptions
under conventional random partitioning. Spatially blocked
validation and careful exclusion of held-out information
constitute important methodological extensions.

## 9. Advanced Statistical Extensions

The following formulations represent theoretical extensions
rather than additional experiments reported in the original study.

### 9.1 Generalized Least Squares

When gene-level measurement errors exhibit covariance
$\Sigma_G$, a generalized reconstruction objective is


```math
\mathcal{J}_{GLS}(W)
=
\mathrm{Tr}
\left[
(Y-XW)^\top\Sigma_G^{-1}(Y-XW)
\right]
+
\lambda\mathrm{Tr}(WLW^\top).
```


Its gradient is


```math
\nabla_W\mathcal{J}_{GLS}
=
2X^\top\Sigma_G^{-1}(XW-Y)
+
2\lambda WL.
```


### 9.2 Adaptive Spatial Regularization

Spatially heterogeneous tissue boundaries motivate
edge-specific regularization coefficients.


```math
\mathcal{R}_{adaptive}(W)
=
\frac{1}{2}
\sum_{s,r}
\lambda_{sr}A_{sr}
\|w_s-w_r\|_2^2.
```


A symmetric and nonnegative adaptive weighting scheme
preserves convexity while allowing the strength of spatial
smoothing to vary across tissue regions.

### 9.3 Negative Binomial Observation Model

For raw transcriptomic counts, a negative binomial model
provides an alternative to Gaussian reconstruction.


```math
Y_{gs}\sim\mathrm{NB}(\mu_{gs},\phi_g),
```



```math
\mu_{gs}
=
l_s\sum_{k=1}^{K}X_{gk}W_{ks},
```


where $l_s$ denotes a spatial-location-specific library-size
factor.

Under a mean-dispersion parameterization,


```math
\mathrm{Var}(Y_{gs})
=
\mu_{gs}+\phi_g\mu_{gs}^{2}.
```


A spatially regularized likelihood estimator may be defined as


```math
\widehat W=
\underset{W\geq0}{\mathrm{argmin}}
\left\{
-\ell_{\mathrm{NB}}(W)
+
\lambda\mathrm{Tr}(WLW^\top)
\right\}.
```


### 9.4 Bayesian Posterior Precision

For the unconstrained Gaussian model with a suitable
Gaussian prior, the posterior precision matrix is


```math
Q_{\mathrm{post}}
=
\sigma^{-2}(I_S\otimes X^\top X)
+
\tau(L\otimes I_K).
```


When this matrix is positive definite,


```math
\Sigma_{\mathrm{post}}
=
Q_{\mathrm{post}}^{-1}.
```


Posterior uncertainty may subsequently be propagated
through the compositional normalization mapping.

Nonnegativity or simplex constraints alter the Gaussian
posterior structure and require additional computational
treatment.

## 10. Mathematical and Statistical References

1. Ma, Y., and Zhou, X. (2022). Spatially informed cell-type
   deconvolution for spatial transcriptomics.
   *Nature Biotechnology*, 40, 1349–1359.

2. Besag, J. (1974). Spatial interaction and the statistical
   analysis of lattice systems.
   *Journal of the Royal Statistical Society: Series B*,
   36(2), 192–236.

3. Belkin, M., Niyogi, P., and Sindhwani, V. (2006).
   Manifold regularization: A geometric framework for
   learning from labeled and unlabeled examples.
   *Journal of Machine Learning Research*, 7, 2399–2434.

4. Boyd, S., and Vandenberghe, L. (2004).
   *Convex Optimization*. Cambridge University Press.

5. Kingma, D. P., and Ba, J. (2015).
   Adam: A method for stochastic optimization.
   *International Conference on Learning Representations*.

6. Aitchison, J. (1986).
   *The Statistical Analysis of Compositional Data*.
   Chapman and Hall.

7. Rue, H., and Held, L. (2005).
   *Gaussian Markov Random Fields: Theory and Applications*.
   Chapman and Hall/CRC.

---

