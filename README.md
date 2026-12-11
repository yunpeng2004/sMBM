# sMBM

**Single-sample scoring of gene-network perturbations for critical transition analysis.**

sMBM asks how much adding one sample changes the joint expression distribution of a gene and its neighbors. It fits two local Gaussian models: one using the reference samples and one using those same reference samples plus the query sample. The symmetric Kullback–Leibler (KL) divergence between the two fits gives a perturbation score for each neighborhood.

> 中文简介：sMBM 将单个待分析样本加入参考组，在每个基因的局部网络上比较加入前后的多元高斯分布。对称 KL 散度用于衡量局部分布变化，并在有时间点或阶段标签时观察扰动随时间或阶段的变化。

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

## Inputs and outputs

| | What it represents |
| --- | --- |
| Reference expression | A gene-by-sample matrix that defines the baseline. |
| Query expression | One sample per scoring pass, with gene IDs and preprocessing aligned to the reference matrix. |
| Gene network | A neighborhood map using the same gene identifiers, or row indices mapped to those identifiers. |
| Optional sample metadata | Time points, stages, or group labels for comparing scores across samples. |
| Neighborhood scores | A perturbation score for each focal gene in each scored sample. |

## Interpreting scores

A high score means that adding the query sample substantially changed the fitted distribution of a neighborhood. It can reflect shifts in mean expression, covariance, or both. The score describes the neighborhood centered on a gene. When comparing samples across a time course or across stages, document how the reference set was chosen and how neighborhood scores were summarized. Use the resulting patterns to prioritize neighborhoods and candidate transition points for follow-up analysis.
