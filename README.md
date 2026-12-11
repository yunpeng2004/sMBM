# sMBM

**Single-sample scoring of gene-network perturbations for critical transition analysis.**

## Method

![](./assets/smbm-workflow.png)

1. **Select a local network.** For each focal gene, select that gene and its neighbors from the supplied network.
2. **Fit two distributions.** Estimate $P_g$ from the reference samples and $Q_{g,s}$ from the reference samples augmented with query sample $s$. 
3. **Score the perturbation.** Sum the KL divergence in both directions to get one score for focal gene $g$ and sample $s$.

<p align="center">
  <img src="./assets/smbm-equation.png" alt="Symmetric KL divergence equals D_KL(P_g ∥ Q_g,s) plus D_KL(Q_g,s ∥ P_g)." width="680">
</p>

