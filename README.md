# Classical Inference under Simple and Ranked Set Sampling for the More Flexible Type-I Heavy-Tailed Weibull Distribution

This repository contains the official R scripts reproducing the theoretical shape diagnostics, Monte Carlo simulation benchmarks, and real-data applications for the **More Flexible Type-I Heavy-Tailed Weibull (MFTI-W)** distribution under **Simple Random Sampling (SRS)** and **Ranked Set Sampling (RSS)**.

---

## Repository Structure

| Script | Description | Generated Outputs |
| :--- | :--- | :--- |
| `R script for MFTIHT-W plots.R` | Evaluates the cumulative distribution function (CDF), probability density function (PDF), and hazard rate function (HRF) of the MFTI-W distribution across six parameter regimes. | Interactive PDF and HRF shape-flexibility plots. |
| `simulation script for MFTIHTW.R` | Parallel Monte Carlo simulation ($D = 500$ replications) comparing 10 frequentist estimators under balanced RSS and SRS across sample sizes $n \in \{15, 25, 50, 100\}$. | `Final_MFTIW_RSS_3.csv`, `Table_of_Rank_MFTIW_RSS_3.csv`, and 11 convergence diagnostic plots (`*.png`). |
| `script for MFTIHT-W real data application_2.R` | Applies MFTI-W and five competing lifetime models (MOW, APW, NHW, Burr-XII, Gamma) across three benchmark datasets under Full Data, SRS ($n=25$), and RSS ($k=5, c=5$). | `Table1_Model_Adequacy_SRS_RSS_MFTIW.csv`, `Table2_Parameter_Estimates_10Methods_SRS_RSS_MFTIW.csv`, `Table3_MFTIW_SRS_vs_RSS_Comparison.csv`, and diagnostic figures (`Plot1`–`Plot7`). |

---

## Model & Methodology Overview

### 1. The MFTI-W Distribution
For $x > 0$ and shape/scale parameters $\alpha > 0$, $\theta > 0$, and $b > 0$, the cumulative distribution function (CDF) and probability density function (PDF) of the MFTI-W model are:

$$G(x; \alpha, \theta, b) = \frac{\left[\exp(\theta x^{\alpha}) - 1\right]^{1/b}}{1 + \left[\exp(\theta x^{\alpha}) - 1\right]^{1/b}}$$

$$g(x; \alpha, \theta, b) = \frac{\frac{\alpha \theta}{b} x^{\alpha - 1} \exp(\theta x^{\alpha}) \left[\exp(\theta x^{\alpha}) - 1\right]^{\frac{1}{b} - 1}}{\left\{1 + \left[\exp(\theta x^{\alpha}) - 1\right]^{1/b}\right\}^2}$$

The model accommodates decreasing, increasing, bathtub, and upside-down bathtub hazard rates while avoiding parameter boundary divergence during optimization.

### 2. Estimation Methods & Sampling Designs
All scripts implement ten frequentist estimation procedures under both **SRS** and **RSS**:
* **Likelihood & Spacing Estimators:** Maximum Likelihood (`MLE`), Maximum Product of Spacings (`MPSE`), Minimum Spacing Square Distance (`MSSDE`), Minimum Spacing Square-Log Distance (`MSSLDE`), and Minimum Spacing Linex Distance (`MSLNDE`).
* **Goodness-of-Fit Distance Estimators:** Ordinary Least Squares (`OLSE`), Weighted Least Squares (`WLSE`), Anderson–Darling (`ADE`), Right-Tail Anderson–Darling (`RTADE`), and Left-Tail Anderson–Darling (`LTADE`).

### 3. Benchmark Datasets
`script for MFTIHT-W real data application_2.R` includes three classic lifetime and reliability datasets directly embedded in the script:
1. **Bladder Cancer Remission Times ($n = 128$):** Remission times (in months) of bladder cancer patients (Lee & Wang, 2003).
2. **Guinea Pig Survival Times ($n = 72$):** Survival times (in days) of guinea pigs infected with virulent tubercle bacilli (Bjerkedal, 1960).
3. **Kevlar 373/Epoxy Failure Times ($n = 76$):** Stress-rupture lifetimes at 90% stress level (Barlow et al., 1984).

---

## Requirements & Usage

### Prerequisites
Install the required R packages before running the simulation or real-data scripts:

```r
install.packages(c(
  "ggplot2", "dplyr", "tidyr", "gridExtra",
  "numDeriv", "MASS", "parallel", "doParallel", "foreach"
))
