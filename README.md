# sMBM

**Single-sample scoring of gene-network perturbations for critical transition analysis.**

## Method

![sMBM workflow: fit local Gaussian models to reference samples and to reference samples plus one query sample, then sum the two directional KL divergences.](assets/smbm-workflow.png)

1. **Select a local network.** For each focal gene, select that gene and its neighbors from the supplied network. Extract expression values for this same set of genes from the reference and query samples.
2. **Fit two distributions.** Estimate $P_g$ from the reference samples and $Q_{g,s}$ from the reference samples augmented with query sample $s$. The MATLAB implementation adds a small diagonal term to stabilize the covariance estimates.
3. **Score the perturbation.** Sum the KL divergence in both directions to get one score for focal gene $g$ and sample $s$.

$$
\operatorname{symKL}(P_g, Q_{g,s})
= D_{\mathrm{KL}}(P_g \Vert Q_{g,s})
+ D_{\mathrm{KL}}(Q_{g,s} \Vert P_g).
$$



## Interpreting scores

A high score means that adding the query sample substantially changed the fitted distribution of a neighborhood. It can reflect shifts in mean expression, covariance, or both. The score describes the neighborhood centered on a gene. When comparing samples across a time course or across stages, document how the reference set was chosen and how neighborhood scores were summarized. Use the resulting patterns to prioritize neighborhoods and candidate transition points for follow-up analysis.
