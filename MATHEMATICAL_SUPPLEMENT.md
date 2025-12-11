# Mathematical Supplement: Spatially Regularized Cell-Type Deconvolution

**Human Pancreas Spatial Transcriptomics — theoretical foundations and statistical extensions**

Companion to [Evaluating Spatial Priors for Cell-Type Deconvolution in Simulated Pancreas Spatial Transcriptomics](Final_Paper_5243.pdf), originally a December 2025 course project. This supplement documents the mathematical foundations of the CARD-inspired graph-regularized estimator and develops additional theoretical results. Derivations, uncertainty calculations, and proposed extensions below are not claims of additional computational experiments or of equivalence to the original CARD implementation.

## 1. Statistical model and notation

Let $G$ denote the number of retained genes, $K=14$ the number of reference cell types, and $S=16{,}382$ the reported number of spatial spots. The original expression matrix contains 18,771 genes before feature selection; the report describes selection of 2,000 highly variable genes. Throughout this supplement, columns index spatial spots.

$$
Y\in\mathbb R^{G\times S},\qquad X\in\mathbb R^{G\times K},\qquad W\in\mathbb R_+^{K\times S}.
$$

The working linear mixture model is

$$
Y=XW+E,\qquad y_s=Xw_s+e_s,\qquad Y_{gs}=\sum_{k=1}^K X_{gk}W_{ks}+E_{gs}.
$$

Here $X$ is treated as fixed, $w_s$ denotes the cell-type expression weights at spot $s$, and $E$ represents residual variation. Under the auxiliary assumption $e_s\overset{\mathrm{iid}}{\sim}N_G(0,\sigma^2 I_G)$, the negative log-likelihood is

$$
-\ell(W,\sigma^2)=\frac{GS}{2}\log(2\pi\sigma^2)+\frac{1}{2\sigma^2}\lVert Y-XW\rVert_F^2.
$$

This Gaussian model motivates squared-error estimation; it is not an assertion that normalized transcriptomic measurements are independent Gaussian counts. In particular, log transformation does not preserve linear mixing exactly, and gene-specific variance and correlated residuals may violate the working likelihood.

## 2. Identifiability and conditioning

Define $B=X^\top X$ and $C=X^\top Y$. If $X$ has full column rank, ordinary least squares has the unique solution

$$
\widehat W_0=B^{-1}C.
$$

For the singular value decomposition $X=U\Sigma V^\top$, the least-squares estimator is $V\Sigma^{-1}U^\top Y$ under full column rank. The spectral condition number satisfies

$$
\kappa_2(B)=\frac{\sigma_{\max}(X)^2}{\sigma_{\min}(X)^2}.
$$

Consequently, nearly collinear cell-type signatures amplify noise. Under the working Gaussian model, $\operatorname{Cov}(\widehat w_{0s})=\sigma^2B^{-1}$. Rank deficiency implies that expression reconstruction alone cannot identify components in $\ker(X)$. Non-negativity and spatial structure can restrict the feasible solution set but do not universally restore identifiability.

## 3. Spatial graph and Dirichlet energy

Let $A$ denote a symmetric, nonnegative adjacency matrix with zero diagonal, constructed from a symmetrized neighborhood graph. Define

$$
D=\operatorname{diag}(d_1,\ldots,d_S),\qquad d_s=\sum_r A_{sr},\qquad L=D-A.
$$

For any $v\in\mathbb R^S$,

$$
v^\top Lv=\frac12\sum_{s,r}A_{sr}(v_s-v_r)^2\geq0.
$$

Thus $L$ is positive semidefinite. Applying the identity to each row of $W$ gives

$$
\mathcal R(W)=\operatorname{tr}(WLW^\top)=\frac12\sum_{s,r}A_{sr}\lVert w_s-w_r\rVert_2^2.
$$

The trace ordering is essential: $WLW^\top$ is dimensionally valid for cell-type-by-spot matrices. The alternative $W^\top LW$ requires the opposite orientation. For a connected graph, $\ker(L)=\operatorname{span}(\mathbf 1_S)$; for multiple connected components, the null space contains one indicator vector per component. The penalty therefore does not shrink spatially constant fields.

## 4. Penalized estimation and convexity

The simplified CARD-inspired estimator solves

$$
\widehat W_\lambda\in\arg\min_{W\geq0}F_\lambda(W),\qquad F_\lambda(W)=\lVert Y-XW\rVert_F^2+\lambda\operatorname{tr}(WLW^\top).
$$

Matrix differentiation yields

$$
\nabla_W F_\lambda(W)=2X^\top(XW-Y)+2\lambda WL.
$$

For a perturbation $H$, the second directional derivative is

$$
D^2F_\lambda(W)[H,H]=2\lVert XH\rVert_F^2+2\lambda\operatorname{tr}(HLH^\top)\geq0.
$$

Hence the objective is convex for $\lambda\geq0$. Full column rank of $X$ implies strong convexity with modulus $2\lambda_{\min}(B)$ in the Frobenius norm and a unique constrained minimizer. Conversely, if $Xv=0$ for nonzero $v$, the unconstrained Hessian has the null direction $H=v\mathbf 1_S^\top$. Graph smoothing alone cannot resolve spatially constant nonidentifiability.

## 5. Sylvester equation and Kronecker representation

Without inequality constraints, stationarity gives the Sylvester equation

$$
B W+\lambda WL=C.
$$

Using column-major vectorization, $w=\operatorname{vec}(W)$ and $c=\operatorname{vec}(C)$, define

$$
Q_\lambda=I_S\otimes B+\lambda L\otimes I_K.
$$

Then $Q_\lambda w=c$ and the Hessian equals $2Q_\lambda$. If $b_i$ and $\mu_j$ are eigenvalues of $B$ and $L$, respectively, the eigenvalues of $Q_\lambda$ are $b_i+\lambda\mu_j$. This establishes the exact unconstrained conditioning formula

$$
\kappa_2(Q_\lambda)=\frac{b_{\max}+\lambda\mu_{\max}}{b_{\min}},\qquad b_{\min}>0.
$$

Although smoothing stabilizes noisy spatial modes statistically, it can increase the condition number of the optimization system. Explicit construction of the full Kronecker matrix is unnecessary: matrix-free products are available through $BH+\lambda HL$.

## 6. Graph spectral filtering

Let $B=P\operatorname{diag}(b_i)P^\top$ and $L=U\operatorname{diag}(\mu_j)U^\top$, with orthogonal eigenvector matrices. Set $Z=P^\top WU$ and $T=P^\top CU$. The Sylvester equation decouples into scalar equations:

$$
\widehat Z_{ij}=\frac{T_{ij}}{b_i+\lambda\mu_j}.
$$

Relative to the ordinary least-squares estimate, each spectral coefficient is multiplied by

$$
h_{ij}(\lambda)=\frac{b_i}{b_i+\lambda\mu_j}.
$$

For $b_i>0$, $h_{ij}(\lambda)\in(0,1]$. Modes with $\mu_j=0$ remain unchanged; high-frequency graph modes receive stronger shrinkage. In the connected-graph limit $\lambda\to\infty$, only the constant spatial mode remains. This result explains why excessive regularization can erase abrupt tissue boundaries. The spectral formula is exact for the unconstrained quadratic estimator, not for its nonnegative or post-normalized counterpart.

## 7. Conditional autoregressive interpretation

For cell type $k$, let $u_k=W_{k:}^\top$. An intrinsic Gaussian conditional autoregressive (ICAR) prior has formal density

$$
p(u_k\mid\tau)\propto\exp\left(-\frac{\tau}{2}u_k^\top Lu_k\right),\qquad \tau>0.
$$

Completing the square in $u_{ks}$ yields, for $d_s>0$,

$$
u_{ks}\mid u_{k,-s},\tau\sim N\left(\frac{\sum_r A_{sr}u_{kr}}{d_s},\frac{1}{\tau d_s}\right).
$$

The conditional mean equals a weighted neighborhood average. The intrinsic joint prior is improper because $L$ is singular. A sum-to-zero constraint on each connected component, applied to a centered spatial field, or a proper precision modification can resolve this issue. A sum-to-zero constraint should not be imposed directly on nonnegative abundance fields unless the zero field is intended.

Under the Gaussian working likelihood and independent formal ICAR penalties across cell types, the penalized negative log-posterior is proportional to $F_\lambda(W)$ with $\lambda=\sigma^2\tau$. Nonnegativity can be incorporated through restriction of the posterior support. This is a CAR-inspired formulation rather than the full probabilistic CARD model of Ma and Zhou.

## 8. Nonnegative optimization and KKT conditions

Let $M$ be the multiplier matrix for $W\geq0$. The Lagrangian is $F_\lambda(W)-\langle M,W\rangle_F$. Necessary and sufficient optimality conditions for the convex problem are

$$
W\geq0,\qquad M\geq0,\qquad \nabla_W F_\lambda(W)-M=0,\qquad M\odot W=0.
$$

At positive coordinates, the gradient vanishes; at zero coordinates, the gradient must be nonnegative. The Euclidean projection onto the nonnegative orthant is $\Pi_+(Z)=\max(Z,0)$ elementwise. A projected gradient update is

$$
W^{(t+1)}=\Pi_+\left(W^{(t)}-\eta\nabla_W F_\lambda(W^{(t)})\right).
$$

The gradient Lipschitz constant is $L_F=2(b_{\max}+\lambda\mu_{\max})$. A fixed step size $0<\eta\leq 1/L_F$ guarantees standard projected-gradient descent bounds for this convex problem. For instance, with $\eta=1/L_F$,

$$
F_\lambda(W^{(t)})-F_\lambda(W^*)\leq\frac{L_F\lVert W^{(0)}-W^*\rVert_F^2}{2t},\qquad t\geq1.
$$

This guarantee concerns projected gradient descent, not arbitrary adaptive optimizers. A useful convergence diagnostic is the projected gradient mapping $G_\eta(W)=[W-\Pi_+(W-\eta\nabla F_\lambda(W))]/\eta$, which vanishes at a constrained optimum.

## 9. Adaptive moment optimization

The report describes Adam, a learning rate of $10^{-4}$, a batch size of 256 spots, and 500 training iterations or epochs (the terminology differs across report sections). For gradient $g_t$, Adam maintains

$$
m_t=\beta_1m_{t-1}+(1-\beta_1)g_t,\qquad v_t=\beta_2v_{t-1}+(1-\beta_2)g_t^{\odot2}.
$$

Bias-corrected moments are $\widehat m_t=m_t/(1-\beta_1^t)$ and $\widehat v_t=v_t/(1-\beta_2^t)$. A projected Adam update is

$$
W^{(t)}=\Pi_+\left(W^{(t-1)}-\eta\frac{\widehat m_t}{\sqrt{\widehat v_t}+\epsilon}\right).
$$

Operations in the quotient are elementwise. A minibatch induced subgraph omits edges connecting the batch to its complement; consequently, naive spot batching need not produce an unbiased gradient of the full graph objective. A possible extension samples edges independently with known inclusion probabilities and applies inverse-probability weighting to their gradient contributions. The report does not establish that such weighting was implemented.

## 10. Compositional constraints and normalization

For a fitted column with positive total $a_s=\mathbf1^\top\widehat w_s$, define $p_s=\widehat w_s/a_s$. Then

$$
p_s\in\Delta^{K-1}=\{p\in\mathbb R^K:p\geq0,\ \mathbf1^\top p=1\}.
$$

Normalization is undefined for an all-zero column. It is also distinct from solving the original optimization problem over the simplex. An alternative estimator would impose $\mathbf1^\top W=\mathbf1_S^\top$ during fitting. Euclidean simplex projection has the form $p_i=\max(z_i-\theta,0)$, where $\theta$ is chosen so that $\sum_i p_i=1$.

The Jacobian of the post-hoc normalization map $p=w/(\mathbf1^\top w)$ at a positive-total column is

$$
J(w)=\frac{I_K-p\mathbf1^\top}{\mathbf1^\top w}.
$$

The delta method gives $\operatorname{Cov}(\widehat p)\approx J\operatorname{Cov}(\widehat w)J^\top$ away from active-set changes. This covariance is singular because the proportions sum to one. Interpretation as actual cell-number fractions requires additional assumptions concerning cell-type RNA content and reference scaling.

## 11. Bias, variance, and effective degrees of freedom

Assume the unconstrained working model $Y=XW_*+E$ with independent Gaussian entries of variance $\sigma^2$, fixed $X$ and $L$, and full column rank. Let $B_S=I_S\otimes B$ and $R=L\otimes I_K$. Then

$$
\mathbb E[\widehat w_\lambda]=Q_\lambda^{-1}B_S w_*,\qquad
\operatorname{Bias}(\widehat w_\lambda)=-\lambda Q_\lambda^{-1}Rw_*.
$$

The covariance is

$$
\operatorname{Cov}(\widehat w_\lambda)=\sigma^2 Q_\lambda^{-1}B_S Q_\lambda^{-1}.
$$

In the joint eigenbasis of Section 6, for a true coefficient $z_{ij}^*$,

$$
\operatorname{MSE}_{ij}(\lambda)=\frac{\lambda^2\mu_j^2(z_{ij}^*)^2+\sigma^2 b_i}{(b_i+\lambda\mu_j)^2}.
$$

This is an explicit bias–variance decomposition: regularization reduces variance but introduces bias in nonconstant spatial modes. It provides a theoretical explanation for the dependence of optimal smoothing on the signal-to-noise ratio and spatial structure.

Let $Z_X=I_S\otimes X$ and define the linear reconstruction smoother $H_\lambda=Z_XQ_\lambda^{-1}Z_X^\top$. Its effective degrees of freedom are

$$
\operatorname{df}(\lambda)=\operatorname{tr}(H_\lambda)=\sum_{i=1}^K\sum_{j=1}^S\frac{b_i}{b_i+\lambda\mu_j}.
$$

For a connected graph, these decrease from $KS$ at zero regularization to $K$ in the infinite-regularization limit. These formulas do not directly apply after nonnegative projection or composition normalization.

## 12. Hyperparameter selection and spatial validation

The report describes five-fold cross-validation and the candidate grid $\{0.01,0.1,1,10\}$, with $\lambda=0.1$ selected. One possible reconstruction criterion is

$$
\operatorname{CV}(\lambda)=\frac15\sum_{f=1}^5\frac{\lVert Y_{:\mathcal V_f}-X\widehat W^{(-f)}_{:\mathcal V_f}(\lambda)\rVert_F^2}{G|\mathcal V_f|}.
$$

The prediction protocol must specify how held-out composition estimates are obtained. Reconstructing a held-out expression vector using weights fitted to that same vector is not equivalent to predicting entirely unobserved expression. If the target is generalization to new tissue regions, spatially blocked validation and separation of tuning from final assessment are appropriate. If the target is transductive deconvolution on observed spots, held-out ground-truth mixtures or masked genes can define different validation tasks. The precise original validation score is not established by the report.

## 13. Evaluation metrics

For reconstructed expression $\widehat Y=X\widehat W$, pooled reconstruction RMSE is

$$
\operatorname{RMSE}_Y=\sqrt{\frac{\lVert Y-\widehat Y\rVert_F^2}{GS}}.
$$

Spot-specific explained variation is

$$
R_s^2=1-\frac{\sum_g(Y_{gs}-\widehat Y_{gs})^2}{\sum_g(Y_{gs}-\overline Y_s)^2},\qquad \overline Y_s=G^{-1}\sum_gY_{gs}.
$$

The metric is undefined for constant observed expression and may be negative. With known true proportions $P_*$, a distinct compositional error is $\operatorname{RMSE}_P=\lVert\widehat P-P_*\rVert_F/\sqrt{KS}$. A KL divergence is

$$
D_{\mathrm{KL}}(p\Vert q)=\sum_{k:p_k>0}p_k\log(p_k/q_k).
$$

It is infinite when $q_k=0<p_k$; any numerical pseudocount must be reported. Spatial roughness is measured by the Dirichlet energy in Section 3, optionally divided by total edge weight. Smaller energy indicates smoother fields on the same graph, but not necessarily more accurate compositions. Reconstruction accuracy, compositional accuracy, and spatial regularity are distinct targets.

## 14. Extensions: heterogeneous noise and adaptive spatial priors

A generalized least-squares extension replaces the reconstruction term by

$$
\operatorname{tr}[(Y-XW)^\top\Omega(Y-XW)],\qquad \Omega\succ0,
$$

where $\Omega$ is a gene precision matrix. The gradient becomes $2X^\top\Omega(XW-Y)+2\lambda WL$. A diagonal $\Omega$ allows gene-specific variance weighting.

A spatially adaptive extension replaces the global edge weights with symmetric nonnegative weights $a_{sr}^{\mathrm{ad}}$, potentially depending on tissue boundaries or external histology. Its penalty remains convex in $W$ when weights are fixed. Alternatively, graph total variation replaces squared distances by $\sum_{s<r}a_{sr}\lVert w_s-w_r\rVert_2$, encouraging piecewise constant regions and allowing sharper boundaries. Estimating weights jointly with compositions changes the optimization and may invalidate convexity guarantees.

An explicit count-based alternative could model $Y_{gs}$ before normalization through a negative binomial distribution with mean $\ell_s\sum_k X_{gk}p_{ks}$, where $\ell_s$ is a positive library-size offset and $p_s$ lies on the simplex. Reference profiles must be calibrated on a compatible count scale. These are prospective methodological directions, not methods validated in the reported experiment.

## 15. Uncertainty and limitations

Under a proper Gaussian prior and the unconstrained Gaussian working likelihood, posterior covariance is $\sigma^2 Q_\lambda^{-1}$ when the prior precision is $\lambda R/\sigma^2$ (with any needed proper modification included in $R$). This posterior covariance differs from the frequentist sampling covariance in Section 11. For a linear contrast $a^\top w$, the corresponding variance is $a^\top\Sigma a$ for the appropriate covariance matrix $\Sigma$. Active nonnegativity constraints, estimated reference signatures, graph construction, and tuning uncertainty complicate inference. Bootstrap or hierarchical modeling may be considered, with spatial dependence and reference uncertainty explicitly accounted for. No confidence intervals or posterior coverage results are claimed here.

## References

1. Ma, Y., and Zhou, X. (2022). Spatially informed cell-type deconvolution for spatial transcriptomics. *Nature Biotechnology*, 40, 1349–1359. https://doi.org/10.1038/s41587-022-01273-7
2. Besag, J. (1974). Spatial interaction and the statistical analysis of lattice systems. *Journal of the Royal Statistical Society: Series B*, 36(2), 192–236.
3. Belkin, M., Niyogi, P., and Sindhwani, V. (2006). Manifold regularization: A geometric framework for learning from labeled and unlabeled examples. *Journal of Machine Learning Research*, 7, 2399–2434.
4. Kingma, D. P., and Ba, J. (2015). Adam: A method for stochastic optimization. *International Conference on Learning Representations*. https://arxiv.org/abs/1412.6980
5. Boyd, S., and Vandenberghe, L. (2004). *Convex Optimization*. Cambridge University Press.
6. Rue, H., and Held, L. (2005). *Gaussian Markov Random Fields: Theory and Applications*. Chapman & Hall/CRC.

