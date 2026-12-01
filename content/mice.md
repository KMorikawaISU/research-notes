---
title: "MICE"
description: "The MICE algorithm, its assumptions, and its relation to joint-model Bayesian imputation."
tags:
  - missing-data
  - multiple-imputation
---

## 0. Why I am writing this note

MICE is widely used despite seemingly strong assumptions. I wanted to understand how it works and what its theoretical justification requires.

Noma (2017, Section 4.2, p. 75) also notes restrictive theoretical conditions alongside good empirical performance.

## 1. Setup

Use the notation in [[multiple-imputation|Multiple imputation]]. Let $Y=(Y_1,\ldots,Y_p)$ have density $f$, and let

$$
R\in\mathcal R\subseteq\{0,1\}^p,
\qquad R_j=1\ \text{if }Y_j\text{ is observed}.
$$

For a fixed pattern $r\in\mathcal R$, write

$$
Y^{(r)}=(Y_j:r_j=1),
\qquad Y^{(-r)}=(Y_j:r_j=0).
$$

Here $-r$ labels the complementary coordinates. For all coordinates except $j$, write

$$
Y_{-j}=(Y_k:k\ne j).
$$

Use $i=1,\ldots,n$ to index independent individuals; $R_{ij}=1$ means that individual $i$'s value of variable $j$ is observed. The subscript $-j$ omits one coordinate, while the superscript $(-r)$ selects the coordinates missing under pattern $r$.

## 2. What MICE does

**Multiple imputation by chained equations (MICE)**, also called **fully conditional specification (FCS)**, specifies a separate conditional model for each incomplete variable:

$$
f_j(y_j\mid y_{-j};\phi_j),
\qquad j\text{ such that }P(R_j=0)>0.
$$

Here $\phi_j$ contains the parameters of the conditional model for $Y_j$, such as regression coefficients and a residual variance. Normal regression can be used for continuous variables and logistic regression for binary variables. MICE repeatedly fits these models and updates the missing entries, accommodating nonmonotone observation patterns (van Buuren and Groothuis-Oudshoorn, 2011).

Below is the basic version that samples from parametric conditional models.

### 2.1. One chain

**Initialize.** Fill each missing entry with a starting value, denoted by $\widetilde Y_{ij}^{(0)}$. Observed entries remain equal to $Y_{ij}$ throughout.

**Cycle through the incomplete variables.** In sweep $t$, visit the incomplete variables in increasing coordinate order. Just before updating variable $j$, the current predictors are

$$
\widetilde Y_{i,-j}^{(t)}
=\bigl(
\widetilde Y_{i1}^{(t)},\ldots,
\widetilde Y_{i,j-1}^{(t)},
\widetilde Y_{i,j+1}^{(t-1)},\ldots,
\widetilde Y_{ip}^{(t-1)}
\bigr).
$$

Using a prior density $p_j(\phi_j)$, draw $\phi_j^{(t)}$ from the posterior density proportional to

$$
p_j(\phi_j)
\prod_{i:R_{ij}=1}
f_j\{Y_{ij}\mid\widetilde Y_{i,-j}^{(t)};\phi_j\}.
$$

Then update only the missing entries:

$$
\widetilde Y_{ij}^{(t)}
\sim f_j\{\,\cdot\mid\widetilde Y_{i,-j}^{(t)};\phi_j^{(t)}\},
\qquad i\text{ such that }R_{ij}=0.
$$

Each regression uses rows where **its response $Y_j$ is observed**, with current imputations for missing predictors. One parameter draw is shared across the missing entries in that update. Sampling both parameters and responses accounts for both sources of uncertainty (van Buuren, 2018, Section 4.5).

### 2.2. Multiple completed datasets

Run $M$ independent chains and retain a completed dataset from each after adequate convergence. Use $t$ for a sweep and $[m]$ for an imputation. For each fixed $r$ and each individual with $R_i=r$, the retained missing coordinates are

$$
Y_i^{(-r)[m]},\qquad m=1,\ldots,M.
$$

Combining these with the unchanged observed coordinates gives the completed row $Y_i^{[m]}$. The completed dataset consists of $Y_1^{[m]},\ldots,Y_n^{[m]}$.

Analyze each completed dataset and combine the estimates using [[rubins-rules-justification|Rubin's rules]] (Murray, 2018).

## 3. What assumptions support the method?

### 3.1. MAR and ignorability

As in [[missing-data-mechanism|Missing Data Mechanism]], write

$$
\begin{aligned}
\pi_r(y)&=P(R=r\mid Y=y),\\
\pi_r(y^{(r)})&=P\{R=r\mid Y^{(r)}=y^{(r)}\}.
\end{aligned}
$$

The same $\pi_r$ denotes two conditional probabilities, with the conditioning variables indicated by its argument. MAR requires $\pi_r(y)=\pi_r(y^{(r)})$ for every pattern and almost every $y$ under $f$. Thus the probability of a pattern may depend on the values observed under that pattern. For Bayesian ignorability, also assume distinct data-model and missingness parameters with independent priors (Rubin, 1976).

### 3.2. Correct conditional models and enough information

A standard model-correctness assumption is that, for each incomplete variable, some value of $\phi_j$ satisfies

$$
f_j(y_j\mid y_{-j};\phi_j)
=f(y_j\mid y_{-j}).
$$

The imputation models should accommodate nonlinearities and interactions in the analysis model (Bartlett et al., 2015).

The observed patterns must identify the fitted models. A basic overlap condition is

$$
P(R_j=1\mid Y_{-j}=y_{-j})>0
$$

on the region where that regression is used for imputation.

### 3.3. Compatibility and a Bayesian interpretation

The conditional models are **compatible** if they arise from one common joint model. Compatibility alone does not make MICE exactly equivalent to Bayesian imputation from that model.

Hughes et al. (2014, Proposition 1) give sufficient conditions for exact equivalence. Their **non-informative margins** condition means, roughly, that within a coherent joint model and prior, the marginal distribution of the other variables supplies no additional information about the conditional-model parameter. Under their conditions, converged MICE draws follow the joint model's posterior predictive distribution.

### 3.4. What existing theory establishes

Liu et al. (2014) give conditions for asymptotic equivalence to joint-model Bayesian imputation and, in certain cases without full compatibility, consistency of a specified combined estimator. See their Theorems 1 and 3 for the conditions.


## References

- Bartlett, J. W., Seaman, S. R., White, I. R., and Carpenter, J. R. (2015). Multiple imputation of covariates by fully conditional specification: Accommodating the substantive model. *Statistical Methods in Medical Research*, **24**, 462–487. [doi:10.1177/0962280214521348](https://doi.org/10.1177/0962280214521348).
- Hughes, R. A., White, I. R., Seaman, S. R., Carpenter, J. R., Tilling, K., and Sterne, J. A. C. (2014). Joint modelling rationale for chained equations. *BMC Medical Research Methodology*, **14**, 28. [doi:10.1186/1471-2288-14-28](https://doi.org/10.1186/1471-2288-14-28).
- Liu, J., Gelman, A., Hill, J., Su, Y.-S., and Kropko, J. (2014). On the stationary distribution of iterative imputations. *Biometrika*, **101**, 155–173. [doi:10.1093/biomet/ast044](https://doi.org/10.1093/biomet/ast044).
- Murray, J. S. (2018). Multiple imputation: A review of practical and theoretical findings. *Statistical Science*, **33**, 142–159. [doi:10.1214/18-STS644](https://doi.org/10.1214/18-STS644).
- Noma, H. (2017). 連鎖方程式による多重代入法 [Multiple imputation by chained equations; in Japanese]. *応用統計学*, **46**(2), 67–86. [doi:10.5023/jappstat.46.67](https://doi.org/10.5023/jappstat.46.67).
- Rubin, D. B. (1976). Inference and missing data. *Biometrika*, **63**, 581–592. [doi:10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581).
- van Buuren, S. (2018). *Flexible Imputation of Missing Data*, second edition. Chapman & Hall/CRC. [Section 4.5: Fully conditional specification](https://stefvanbuuren.name/fimd/sec-FCS.html).
- van Buuren, S., and Groothuis-Oudshoorn, K. (2011). mice: Multivariate Imputation by Chained Equations in R. *Journal of Statistical Software*, **45**(3), 1–67. [doi:10.18637/jss.v045.i03](https://doi.org/10.18637/jss.v045.i03).
- `mice` documentation. [Imputation by Bayesian linear regression](https://amices.org/mice/reference/mice.impute.norm.html).

## Related Notes

- [[multiple-imputation|Multiple imputation]]
- [[rubins-rules-justification|Justification of Rubin's Rules]]
