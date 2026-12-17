# sMBM

**Single-sample scoring of gene-network perturbations for critical transition analysis.**  
**Note: main.m is the fundamental algorithm and V2 is the improvement**

## Method

![](./assets/smbm-workflow.png)

1. **Select a local network.** For each focal gene, select that gene and its neighbors from the supplied network.
2. **Fit two distributions.** Estimate $P_g$ from the reference samples and $Q_{g,s}$ from the reference samples augmented with query sample $s$. 
3. **Score the perturbation.** Sum the KL divergence in both directions to get one score for focal gene $g$ and sample $s$.

<p align="center">
  <img src="./assets/smbm-equation.png" alt="Symmetric KL divergence" width="450">
</p>

## V2 — Detecting coordinated changes in a gene neighborhood

An unusually large change in one gene can raise the sMBM score of every neighborhood it belongs to. Dynamical network biomarker (DNB) theory predicts that a group of genes may fluctuate together near a critical transition. [V2](./V2/) compares these two explanations for the same sample.

We standardize each gene using the healthy controls and estimate their correlation matrix $R$. To reduce the influence of noisy correlations, we use $R_\lambda=(1-\lambda)R+\lambda I$, choosing $\lambda$ by leaving out one control at a time.

For each gene $g$ and its immediate neighbors, we model a shared fluctuation with a rank-one change in covariance.

```math
\Sigma_g = \kappa (R_\lambda + v_g v_g^\top)
```

Here $\kappa$ is the case-to-control noise variance ratio. Only genes in the neighborhood have nonzero loadings in $v_g$. The diagonal term $v_{g,i}^2$ increases the variance of gene $i$, while the product $v_{g,i}v_{g,j}$ changes the covariance between two genes. Opposite signs allow one gene to rise as another falls.

To keep one gene from dominating the neighborhood fit, we limit the largest absolute loading to twice the smallest nonzero one. We also require the mean absolute correlation within the neighborhood to stay at or above its reference value.

We then fit the same model to each gene on its own. For a standardized sample $z$, the V2 score measures how much the best neighborhood fit improves the Gaussian log likelihood over the best single-gene fit.

$$
S_{\mathrm{V2}}(z) = \max\left(0,\ \hat{\ell}_{\mathrm{neighborhood}}(z) - \hat{\ell}_{\mathrm{single}}(z)\right)
$$

If one gene explains the sample just as well, the score is zero. A high score means that the expression pattern across neighboring genes provides a substantially better fit.

<p align="center">
  <img src="./assets/compare.png" alt="Comparation Between Different Method" width="1200">
</p>

