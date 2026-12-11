# sMBM

**Single-sample scoring of gene-network perturbations for critical transition analysis.**

## Method

![](./assets/smbm-workflow.png)

1. **Select a local network.** For each focal gene, select that gene and its neighbors from the supplied network.
2. **Fit two distributions.** Estimate $P_g$ from the reference samples and $Q_{g,s}$ from the reference samples augmented with query sample $s$. 
3. **Score the perturbation.** Sum the KL divergence in both directions to get one score for focal gene $g$ and sample $s$.

**symKL**(P<sub>g</sub>, Q<sub>g,s</sub>) = D<sub>KL</sub>(P<sub>g</sub> ∥ Q<sub>g,s</sub>) + D<sub>KL</sub>(Q<sub>g,s</sub> ∥ P<sub>g</sub>)
