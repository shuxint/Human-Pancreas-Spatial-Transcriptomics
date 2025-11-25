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


<p align="center">
  <img src="mathematical_framework.png" width="100%" alt="Mathematical framework for spatial deconvolution">
</p>

<p align="center">
  <em>Figure 1. Statistical and mathematical framework for graph-regularized spatial transcriptomic deconvolution. Theoretical extensions and schematic illustrations are included for conceptual interpretation.</em>
</p>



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


---

## 11. Advanced Mathematical Theory and Statistical Analysis

The following theoretical developments characterize the mathematical properties of graph-regularized spatial deconvolution. These analytical results constitute theoretical extensions of the computational framework rather than additional empirical experiments.

### 11.1 Functional Analytic Formulation

Consider the finite-dimensional Hilbert space

```math
\mathcal{H}=\mathbb{R}^{K\times S}
```

equipped with the Frobenius inner product

```math
\langle U,V\rangle_F=\mathrm{Tr}(U^\top V).
```

Define the linear operator

```math
\mathcal{A}_{\lambda}(W)=X^\top XW+\lambda WL.
```

For a symmetric graph Laplacian, the operator is self-adjoint:

```math
\langle U,\mathcal{A}_{\lambda}(V)\rangle_F
=
\langle\mathcal{A}_{\lambda}(U),V\rangle_F.
```

Moreover,

```math
\langle W,\mathcal{A}_{\lambda}(W)\rangle_F
=
\|XW\|_F^2+\lambda\|WL^{1/2}\|_F^2.
```

**Proposition 1 — Coercivity and Well-Posedness.**

Suppose that the reference Gram matrix is positive definite:

```math
b_{\min}=\lambda_{\min}(X^\top X)>0.
```

Then

```math
\langle W,\mathcal{A}_{\lambda}(W)\rangle_F
\geq b_{\min}\|W\|_F^2.
```

By the Cauchy-Schwarz inequality,

```math
b_{\min}\|W\|_F^2
\leq
\|W\|_F\|\mathcal{A}_{\lambda}(W)\|_F.
```

Consequently,

```math
\|\mathcal{A}_{\lambda}(W)\|_F
\geq b_{\min}\|W\|_F.
```

The inverse operator exists and satisfies

```math
\|\mathcal{A}_{\lambda}^{-1}\|_{\mathrm{op}}
\leq b_{\min}^{-1}.
```

This establishes existence, uniqueness, and continuous dependence on the observed expression matrix.

### 11.2 Spectral Analysis of the Hessian

Define

```math
B=X^\top X,
\qquad
H_{\lambda}=2(I_S\otimes B+\lambda L\otimes I_K).
```

Consider the orthogonal eigendecompositions

```math
B=U\mathrm{diag}(b_1,\ldots,b_K)U^\top,
```

```math
L=Q\mathrm{diag}(\mu_1,\ldots,\mu_S)Q^\top.
```

Using the Kronecker product identity,

```math
(A\otimes B)(u\otimes v)=(Au)\otimes(Bv),
```

the Hessian eigenstructure satisfies

```math
H_{\lambda}(q_j\otimes u_i)
=
2(b_i+\lambda\mu_j)(q_j\otimes u_i).
```

Therefore,

```math
\mathrm{spec}(H_{\lambda})
=
\{2(b_i+\lambda\mu_j)\}_{i=1,j=1}^{K,S}.
```

The extreme eigenvalues are

```math
\lambda_{\min}(H_{\lambda})=2b_{\min},
```

```math
\lambda_{\max}(H_{\lambda})
=
2(b_{\max}+\lambda\mu_{\max}).
```

The spectral condition number becomes

```math
\kappa(H_{\lambda})
=
\frac{b_{\max}+\lambda\mu_{\max}}{b_{\min}}.
```

Spatial regularization introduces statistical stabilization through spectral shrinkage, although excessive regularization may increase the numerical condition number of the full optimization problem.

### 11.3 Operator Perturbation and Stability

Suppose that

```math
\widetilde Y=Y+\Delta Y.
```

For fixed reference and graph matrices,

```math
\mathcal{A}_{\lambda}(\Delta W)=X^\top\Delta Y.
```

Thus,

```math
\Delta W=\mathcal{A}_{\lambda}^{-1}(X^\top\Delta Y).
```

The induced stability bound is

```math
\|\Delta W\|_F
\leq
\frac{\|X\|_2}{b_{\min}}\|\Delta Y\|_F.
```

A sharper spectral representation is

```math
\|\Delta W\|_F^2
=
\sum_{i=1}^{K}\sum_{j=1}^{S}
\frac{|(U^\top X^\top\Delta YQ)_{ij}|^2}
{(b_i+\lambda\mu_j)^2}.
```

Now consider a perturbed Laplacian

```math
\widetilde L=L+\Delta L.
```

The resolvent identity yields

```math
\widetilde{\mathcal A}_{\lambda}^{-1}
-
\mathcal A_{\lambda}^{-1}
=
-\widetilde{\mathcal A}_{\lambda}^{-1}
(\widetilde{\mathcal A}_{\lambda}-\mathcal A_{\lambda})
\mathcal A_{\lambda}^{-1}.
```

Provided that both graph Laplacians are positive semidefinite,

```math
\|\widetilde W-W\|_F
\leq
\frac{\lambda}{b_{\min}}
\|W\|_F\|\Delta L\|_2.
```

This inequality quantifies the propagation of graph construction uncertainty into latent abundance estimation.

### 11.4 Nonasymptotic Statistical Error Analysis

Assume the Gaussian working model

```math
Y=XW_0+E,
\qquad
E_{gs}\sim\mathcal N(0,\sigma^2),
```

with independent errors and a fixed full-rank reference matrix.

Define the vectorized quantities

```math
w_0=\mathrm{vec}(W_0),
\qquad
\mathcal X=I_S\otimes X,
\qquad
P=L\otimes I_K.
```

Let

```math
M_{\lambda}=\mathcal X^\top\mathcal X+\lambda P.
```

The unconstrained regularized estimator is

```math
\widehat w_{\lambda}
=
M_{\lambda}^{-1}\mathcal X^\top y.
```

Its exact error decomposition is

```math
\widehat w_{\lambda}-w_0
=
-\lambda M_{\lambda}^{-1}Pw_0
+
M_{\lambda}^{-1}\mathcal X^\top e.
```

The deterministic bias satisfies

```math
\|\mathrm{Bias}(\widehat w_{\lambda})\|_2
\leq
\frac{\lambda}{b_{\min}}\|Pw_0\|_2.
```

The sampling covariance is

```math
C_{\lambda}
=
\sigma^2M_{\lambda}^{-1}
\mathcal X^\top\mathcal X
M_{\lambda}^{-1}.
```

The exact quadratic risk becomes

```math
\mathbb E\|\widehat w_{\lambda}-w_0\|_2^2
=
\lambda^2\|M_{\lambda}^{-1}Pw_0\|_2^2
+
\mathrm{Tr}(C_{\lambda}).
```

**Proposition 2 — Gaussian Concentration.**

For every positive real number t,

```math
\Pr\left(
\|\widehat w_{\lambda}-\mathbb E\widehat w_{\lambda}\|_2^2
>
\mathrm{Tr}(C_{\lambda})
+
2\sqrt{\mathrm{Tr}(C_{\lambda}^2)t}
+
2\|C_{\lambda}\|_2t
\right)
\leq e^{-t}.
```

Consequently, with probability at least

```math
1-e^{-t},
```

the estimation error is bounded by

```math
\|\widehat w_{\lambda}-w_0\|_2
\leq
\frac{\lambda}{b_{\min}}\|Pw_0\|_2
+
\sqrt{
\mathrm{Tr}(C_{\lambda})
+
2\sqrt{\mathrm{Tr}(C_{\lambda}^2)t}
+
2\|C_{\lambda}\|_2t
}.
```

The result provides finite-sample statistical guarantees without requiring asymptotic normality.

### 11.5 Spectral Risk and Oracle Regularization

Let

```math
Z_0=U^\top W_0Q.
```

The transformed estimator admits the representation

```math
\widehat Z_{ij}
=
\frac{b_i Z_{0,ij}+\xi_{ij}}
{b_i+\lambda\mu_j},
```

where

```math
\xi_{ij}\sim\mathcal N(0,\sigma^2b_i).
```

The expectation and variance are

```math
\mathbb E[\widehat Z_{ij}]
=
\frac{b_i}{b_i+\lambda\mu_j}Z_{0,ij},
```

```math
\mathrm{Var}(\widehat Z_{ij})
=
\frac{\sigma^2b_i}{(b_i+\lambda\mu_j)^2}.
```

The integrated quadratic risk is

```math
R(\lambda)
=
\sum_{i=1}^{K}\sum_{j=1}^{S}
\frac{
\lambda^2\mu_j^2Z_{0,ij}^2+\sigma^2b_i
}{
(b_i+\lambda\mu_j)^2
}.
```

Differentiating with respect to regularization strength,

```math
R'(\lambda)
=
2\sum_{i=1}^{K}\sum_{j=1}^{S}
\frac{
b_i\mu_j(\lambda\mu_jZ_{0,ij}^2-\sigma^2)
}{
(b_i+\lambda\mu_j)^3
}.
```

For an individual nonconstant spectral component with nonzero signal, the oracle parameter is

```math
\lambda_{ij}^{*}
=
\frac{\sigma^2}{\mu_jZ_{0,ij}^2}.
```

A global smoothing parameter cannot generally minimize the risk of every spectral component simultaneously. This theoretical incompatibility motivates frequency-dependent regularization.

### 11.6 Stein's Unbiased Risk Estimation

Define the linear smoothing matrix

```math
S_{\lambda}
=
\mathcal X M_{\lambda}^{-1}\mathcal X^\top.
```

The fitted expression vector is

```math
\widehat y_{\lambda}=S_{\lambda}y.
```

Under Gaussian observation noise with known variance, Stein's unbiased risk estimator is

```math
\mathrm{SURE}(\lambda)
=
\|y-\widehat y_{\lambda}\|_2^2
+
2\sigma^2\mathrm{Tr}(S_{\lambda})
-
GS\sigma^2.
```

Its expectation satisfies

```math
\mathbb E[\mathrm{SURE}(\lambda)]
=
\mathbb E\|\widehat y_{\lambda}-\mathcal Xw_0\|_2^2.
```

The effective degrees of freedom are

```math
\mathrm{df}(\lambda)
=
\sum_{i=1}^{K}\sum_{j=1}^{S}
\frac{b_i}{b_i+\lambda\mu_j}.
```

The first derivative is

```math
\frac{d}{d\lambda}\mathrm{df}(\lambda)
=
-\sum_{i,j}
\frac{b_i\mu_j}{(b_i+\lambda\mu_j)^2}
\leq0.
```

The second derivative satisfies

```math
\frac{d^2}{d\lambda^2}\mathrm{df}(\lambda)
=
2\sum_{i,j}
\frac{b_i\mu_j^2}{(b_i+\lambda\mu_j)^3}
\geq0.
```

Therefore, effective model complexity is a nonincreasing and convex function of regularization strength.

### 11.7 Strong Convexity and Projected Gradient Convergence

Consider the objective

```math
f(W)
=
\frac12\|Y-XW\|_F^2
+
\frac{\lambda}{2}\mathrm{Tr}(WLW^\top).
```

Its gradient is

```math
\nabla f(W)=X^\top(XW-Y)+\lambda WL.
```

For arbitrary matrices U and V,

```math
\langle\nabla f(U)-\nabla f(V),U-V\rangle_F
\geq
b_{\min}\|U-V\|_F^2.
```

The gradient satisfies the Lipschitz condition

```math
\|\nabla f(U)-\nabla f(V)\|_F
\leq
L_f\|U-V\|_F,
```

where

```math
L_f=b_{\max}+\lambda\mu_{\max},
\qquad
m_f=b_{\min}.
```

Define the nonnegative feasible set

```math
\mathcal C=\mathbb R_{+}^{K\times S}.
```

The projected gradient iteration is

```math
W_{t+1}
=
\Pi_{\mathcal C}(W_t-\eta\nabla f(W_t)).
```

The projection satisfies

```math
[\Pi_{\mathcal C}(W)]_{ks}=\max(0,W_{ks}).
```

For the step size

```math
\eta=\frac{2}{L_f+m_f},
```

nonexpansiveness of the Euclidean projection and the quadratic Hessian spectrum imply

```math
\|W_{t+1}-W^*\|_F
\leq
\frac{L_f-m_f}{L_f+m_f}
\|W_t-W^*\|_F.
```

Repeated application gives

```math
\|W_t-W^*\|_F
\leq
\left(\frac{L_f-m_f}{L_f+m_f}\right)^t
\|W_0-W^*\|_F.
```

This establishes deterministic linear convergence under strong convexity. The result does not automatically extend to stochastic Adam iterations.

### 11.8 Convex Duality and Optimality Certificates

Consider the primal optimization problem

```math
\min_{w\geq0}
\left\{
\frac12w^\top Mw-c^\top w
\right\},
```

where

```math
M=\mathcal X^\top\mathcal X+\lambda P,
\qquad
c=\mathcal X^\top y.
```

Introduce the nonnegative Lagrange multiplier

```math
\gamma\geq0.
```

The Lagrangian is

```math
\mathcal L(w,\gamma)
=
\frac12w^\top Mw-(c+\gamma)^\top w.
```

The stationary primal variable satisfies

```math
Mw=c+\gamma.
```

Hence,

```math
w(\gamma)=M^{-1}(c+\gamma).
```

Substitution gives the dual function

```math
g(\gamma)
=
-\frac12(c+\gamma)^\top M^{-1}(c+\gamma).
```

The dual problem is

```math
\max_{\gamma\geq0}
-\frac12(c+\gamma)^\top M^{-1}(c+\gamma).
```

Strong duality follows from strict feasibility and convexity.

The primal-dual optimality conditions are

```math
Mw^*-c-\gamma^*=0,
```

```math
w^*\geq0,\qquad
\gamma^*\geq0,\qquad
w^*\odot\gamma^*=0.
```

For feasible primal and dual variables, the duality gap is

```math
f(w)-g(\gamma)
=
\frac12
\|M^{1/2}w-M^{-1/2}(c+\gamma)\|_2^2
+
\gamma^\top w.
```

The gap is nonnegative and vanishes at a primal-dual optimum, providing a computational certificate of global optimality.

### 11.9 Fisher Information and Cramer-Rao Theory

The Gaussian log-likelihood is

```math
\ell(w)
=
-\frac{1}{2\sigma^2}
\|y-\mathcal Xw\|_2^2+C.
```

The score vector is

```math
U(w)
=
\sigma^{-2}\mathcal X^\top(y-\mathcal Xw).
```

The expected information matrix is

```math
\mathcal I(w)
=
-\mathbb E[\nabla^2\ell(w)]
=
\sigma^{-2}(I_S\otimes X^\top X).
```

For an unbiased estimator satisfying the standard regularity conditions,

```math
\mathrm{Cov}(\widehat w)
\succeq
\mathcal I(w)^{-1}.
```

In particular,

```math
\mathcal I(w)^{-1}
=
\sigma^2
(I_S\otimes(X^\top X)^{-1}).
```

The regularized estimator introduces bias and is therefore not directly governed by the unbiased Cramer-Rao lower bound.

### 11.10 Local Asymptotic Regularization Theory

Consider a fixed-dimensional sequence of experiments with independent expression replicates and normalized empirical loss.

Suppose that

```math
\sqrt n(\widehat w_{\mathrm{OLS},n}-w_0)
\xrightarrow{d}
\mathcal N(0,\Sigma).
```

Define

```math
B=\mathcal X^\top\mathcal X
```

and

```math
\widehat w_{\lambda_n,n}
=
(B+\lambda_nP)^{-1}B\widehat w_{\mathrm{OLS},n}.
```

The matrix resolvent expansion gives

```math
(B+\lambda_nP)^{-1}
=
B^{-1}
-
\lambda_nB^{-1}PB^{-1}
+
O(\lambda_n^2).
```

Consequently,

```math
\widehat w_{\lambda_n,n}-w_0
=
(\widehat w_{\mathrm{OLS},n}-w_0)
-
\lambda_nB^{-1}Pw_0
+
o_p(n^{-1/2}),
```

provided that

```math
\lambda_n\to0,
\qquad
\sqrt n\lambda_n\to c<\infty.
```

By Slutsky's theorem,

```math
\sqrt n(\widehat w_{\lambda_n,n}-w_0)
\xrightarrow{d}
\mathcal N(-cB^{-1}Pw_0,\Sigma).
```

When

```math
\sqrt n\lambda_n\to0,
```

the first-order asymptotic bias disappears.

The stated result assumes fixed dimensionality, appropriate replication, and inactive inequality constraints. Boundary-constrained and increasing-dimensional estimators require separate asymptotic analysis.

### 11.11 Gaussian Markov Random Fields

The intrinsic graph prior precision is

```math
Q_0=\tau(L\otimes I_K).
```

The likelihood precision is

```math
Q_Y=\sigma^{-2}(I_S\otimes X^\top X).
```

The posterior precision becomes

```math
Q_{\mathrm{post}}=Q_Y+Q_0.
```

Although the intrinsic prior precision is singular, a positive definite likelihood information matrix ensures a proper Gaussian posterior for fixed precision parameters.

The unconstrained posterior distribution is

```math
w\mid y
\sim
\mathcal N(m_{\mathrm{post}},Q_{\mathrm{post}}^{-1}),
```

where

```math
m_{\mathrm{post}}
=
Q_{\mathrm{post}}^{-1}
\sigma^{-2}\mathcal X^\top y.
```

The posterior covariance eigenvalues are

```math
v_{ij}^{\mathrm{post}}
=
\frac{1}{\sigma^{-2}b_i+\tau\mu_j}.
```

For an arbitrary linear functional

```math
T(w)=a^\top w,
```

the posterior distribution satisfies

```math
T(w)\mid y
\sim
\mathcal N
\left(
a^\top m_{\mathrm{post}},
a^\top Q_{\mathrm{post}}^{-1}a
\right).
```

Under nonnegativity restrictions, the posterior becomes a truncated multivariate Gaussian distribution.

### 11.12 Fractional Graph Sobolev Regularization

For positive real order r, define the fractional Laplacian

```math
L^r
=
Q\mathrm{diag}(\mu_1^r,\ldots,\mu_S^r)Q^\top.
```

The associated graph Sobolev seminorm is

```math
|W|_{H_L^r}^2
=
\mathrm{Tr}(WL^rW^\top).
```

A corresponding estimator is

```math
\widehat W_{\lambda,r}
=
\underset{W\geq0}{\mathrm{argmin}}
\left\{
\|Y-XW\|_F^2
+
\lambda\mathrm{Tr}(WL^rW^\top)
\right\}.
```

The unconstrained spectral solution becomes

```math
\widehat Z_{ij}
=
\frac{(U^\top X^\top YQ)_{ij}}
{b_i+\lambda\mu_j^r}.
```

The corresponding shrinkage function is

```math
h_{ij}(\lambda,r)
=
\frac{b_i}{b_i+\lambda\mu_j^r}.
```

This generalizes first-order graph regularization to a broader class of spectral smoothness assumptions.

### 11.13 Graph Total Variation and Proximal Optimization

Quadratic graph regularization may obscure abrupt tissue boundaries.

Define the vector-valued graph total variation penalty

```math
\mathcal R_{\mathrm{TV}}(W)
=
\sum_{(s,r)\in\mathcal E}
a_{sr}\|w_s-w_r\|_2.
```

Let C denote an oriented graph incidence matrix. Then

```math
\mathcal R_{\mathrm{TV}}(W)
=
\sum_e a_e\|(WC)_{:,e}\|_2.
```

Introduce the auxiliary variable

```math
Z=WC.
```

The resulting splitting problem is

```math
\min_{W\geq0,Z}
\frac12\|Y-XW\|_F^2
+
\lambda\sum_e a_e\|Z_{:,e}\|_2
```

subject to

```math
WC-Z=0.
```

The scaled augmented Lagrangian is

```math
\mathcal L_{\rho}(W,Z,U)
=
\frac12\|Y-XW\|_F^2
+
\lambda\sum_e a_e\|Z_{:,e}\|_2
+
\frac{\rho}{2}\|WC-Z+U\|_F^2
-
\frac{\rho}{2}\|U\|_F^2.
```

The proximal solution for an individual edge is

```math
Z_{:,e}
=
\left(
1-\frac{\lambda a_e}{\rho\|v_e\|_2}
\right)_+v_e.
```

The solution is defined as zero when the input vector is zero.

The scaled dual update is

```math
U^{(t+1)}
=
U^{(t)}+W^{(t+1)}C-Z^{(t+1)}.
```

The total variation formulation permits piecewise-constant spatial fields and provides an alternative to globally quadratic smoothing.

### 11.14 Compositional Geometry and Differential Analysis

Cell-type compositions belong to the probability simplex

```math
\Delta^{K-1}
=
\{p\in\mathbb R_+^K:\mathbf1^\top p=1\}.
```

For strictly positive compositions, define the centered log-ratio transformation

```math
\mathrm{clr}(p)_k
=
\log p_k-\frac1K\sum_{j=1}^{K}\log p_j.
```

Let the orthonormal contrast basis satisfy

```math
V^\top V=I_{K-1},
\qquad
V^\top\mathbf1=0.
```

The isometric log-ratio coordinates are

```math
z=V^\top\log p.
```

The inverse transformation is

```math
p_k
=
\frac{\exp((Vz)_k)}
{\sum_{j=1}^{K}\exp((Vz)_j)}.
```

The Jacobian matrix is

```math
J(z)
=
(\mathrm{diag}(p)-pp^\top)V.
```

Given a covariance matrix in log-ratio coordinates,

```math
\Sigma_p
\approx
J(z)\Sigma_zJ(z)^\top.
```

The deterministic simplex constraint implies

```math
\Sigma_p\mathbf1=0.
```

Consequently,

```math
\mathrm{rank}(\Sigma_p)\leq K-1.
```

A graph prior may be imposed directly on log-ratio coordinates through

```math
\mathcal R(Z)
=
\mathrm{Tr}(ZLZ^\top).
```

This formulation respects the intrinsic geometry of compositional data but introduces a nonlinear inverse problem.

### 11.15 High-Dimensional Concentration and Effective Dimension

For the Gaussian stochastic estimation component, define

```math
\zeta_{\lambda}
=
M_{\lambda}^{-1}\mathcal X^\top e.
```

Its covariance matrix is

```math
C_{\lambda}
=
\sigma^2M_{\lambda}^{-1}
\mathcal X^\top\mathcal X
M_{\lambda}^{-1}.
```

The effective rank is

```math
r_{\mathrm{eff}}(C_{\lambda})
=
\frac{\mathrm{Tr}(C_{\lambda})}
{\|C_{\lambda}\|_2}.
```

Therefore,

```math
\mathbb E\|\zeta_{\lambda}\|_2^2
=
\|C_{\lambda}\|_2
r_{\mathrm{eff}}(C_{\lambda}).
```

Under the joint spectral decomposition,

```math
\mathrm{Tr}(C_{\lambda})
=
\sigma^2
\sum_{i=1}^{K}\sum_{j=1}^{S}
\frac{b_i}{(b_i+\lambda\mu_j)^2}.
```

For the unregularized estimator,

```math
\mathrm{Tr}(C_0)
=
\sigma^2S\sum_{i=1}^{K}b_i^{-1}.
```

Since all graph eigenvalues are nonnegative,

```math
\mathrm{Tr}(C_{\lambda})
\leq
\mathrm{Tr}(C_0).
```

Thus, regularization monotonically reduces total sampling variance in the unconstrained Gaussian model, although the total quadratic risk may increase because of regularization bias.

---

## 12. Additional Mathematical References

[1] Ma, Y., and Zhou, X. (2022). Spatially informed cell-type deconvolution for spatial transcriptomics. Nature Biotechnology, 40, 1349-1359.

[2] Besag, J. (1974). Spatial interaction and the statistical analysis of lattice systems. Journal of the Royal Statistical Society: Series B, 36(2), 192-236.

[3] Stein, C. M. (1981). Estimation of the mean of a multivariate normal distribution. Annals of Statistics, 9(6), 1135-1151.

[4] Laurent, B., and Massart, P. (2000). Adaptive estimation of a quadratic functional by model selection. Annals of Statistics, 28(5), 1302-1338.

[5] Boyd, S., and Vandenberghe, L. (2004). Convex Optimization. Cambridge University Press.

[6] Rue, H., and Held, L. (2005). Gaussian Markov Random Fields: Theory and Applications. Chapman and Hall/CRC.

[7] Aitchison, J. (1986). The Statistical Analysis of Compositional Data. Chapman and Hall.

[8] Chung, F. R. K. (1997). Spectral Graph Theory. American Mathematical Society.

[9] Nesterov, Y. (2004). Introductory Lectures on Convex Optimization: A Basic Course. Springer.

[10] van der Vaart, A. W. (1998). Asymptotic Statistics. Cambridge University Press.

[11] Rockafellar, R. T. (1970). Convex Analysis. Princeton University Press.

[12] Boyd, S., Parikh, N., Chu, E., Peleato, B., and Eckstein, J. (2011). Distributed optimization and statistical learning via the alternating direction method of multipliers. Foundations and Trends in Machine Learning, 3(1), 1-122.

