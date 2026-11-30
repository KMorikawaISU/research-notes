---
title: "Multiple Imputation Under MAR"
description: "Parametric and Dirichlet process mixture imputation, Rubin's rules, and an R and Stan numerical example."
tags:
  - missing-data
  - multiple-imputation
  - bayesian-inference
---

## 1. Setup

Let $Y=(Y_1,\ldots,Y_n)$ consist of independent $p$-dimensional observations with density $f$. Let $R$ record which entries are observed, and write $Y=(Y_{\mathrm{obs}},Y_{\mathrm{mis}})$. We assume **missing at random (MAR)**: for each missingness pattern $r$,

$$
g_\psi(r\mid Y)=g_\psi\{r\mid Y_{\mathrm{obs}}(r)\},
$$

where $g_\psi$ is the missingness mechanism. Assume also that the parameters of $f$ and $g_\psi$ are distinct and have independent priors. The mechanism can then be omitted from Bayesian inference for $f$ (Rubin, 1976). Let $Q=Q(f)$ be an identifiable scalar estimand, such as a mean, regression coefficient, or contrast.

## 2. Parametric imputation

First suppose $f=f_\theta$, with prior $p(\theta)$. The observed-data posterior is

$$
p(\theta\mid Y_{\mathrm{obs}})
\propto p(\theta)
\prod_{i=1}^n
\int f_\theta(Y_{i,\mathrm{obs}},y_{i,\mathrm{mis}})
\,dy_{i,\mathrm{mis}}.
$$

For $m=1,\ldots,M$, independently generate

$$
\theta^{(m)}\sim p(\theta\mid Y_{\mathrm{obs}}),
\qquad
Y_{i,\mathrm{mis}}^{(m)}
\sim f_{\theta^{(m)}}(\,\cdot\mid Y_{i,\mathrm{obs}}),
\quad i=1,\ldots,n.
$$

The same parameter draw is used for all observations in completed dataset $Y^{(m)}=(Y_{\mathrm{obs}},Y_{\mathrm{mis}}^{(m)})$. For example, a multivariate normal model with $\theta=(\mu,\Sigma)$ yields conditional-normal imputations.

Drawing both $\theta^{(m)}$ and the missing values propagates uncertainty about the fitted distribution and the unobserved entries. Keeping $\theta=\widehat\theta$ fixed generally omits the former and does not justify ordinary Rubin pooling (Rubin, 1987; Murray, 2018).

## 3. Bayesian nonparametric imputation

For continuous observations, a **Dirichlet process mixture (DPM)** replaces a single parametric density by

$$
f_G(y)=\int \varphi_p(y;\mu,\Sigma)\,dG(\mu,\Sigma),
\qquad G\sim\operatorname{DP}(a,G_0),
$$

where $\varphi_p$ is a multivariate normal density, $a>0$ is a concentration parameter, and $G_0$ is a base distribution on $(\mu,\Sigma)$. A draw of $G$ is discrete, giving

$$
f_G(y)=\sum_{k=1}^{\infty}w_k\varphi_p(y;\mu_k,\Sigma_k),
\qquad w_k\geq0,\quad \sum_k w_k=1.
$$

The mixture can represent skewness and multiple modes despite using Gaussian components (Escobar and West, 1995). Daniels, Linero, and Roy (2024, Chapter 6, especially Section 6.3.2) discuss DPMs in missing-data problems.

Under the same ignorability assumptions, replace the parametric draws by

$$
G^{(m)}\sim\Pi(\,\cdot\mid Y_{\mathrm{obs}}),
\qquad
Y_{i,\mathrm{mis}}^{(m)}
\sim f_{G^{(m)}}(\,\cdot\mid Y_{i,\mathrm{obs}}),
$$

where $\Pi(\,\cdot\mid Y_{\mathrm{obs}})$ is the posterior distribution of $G$. Use one shared $G^{(m)}$ per completed dataset. Conditional component probabilities are proportional to $w_k\varphi_{k,\mathrm{obs}}(Y_{i,\mathrm{obs}})$, where $\varphi_{k,\mathrm{obs}}$ is the observed-coordinate marginal of component $k$; missing entries are then drawn from that component's conditional normal distribution.

Thus imputation conditions on the observed entries rather than using the marginal mixture. Posterior computation can alternate updates of mixture parameters, allocations, and missing values. Suitable kernels or extensions are required for categorical or mixed data. These simulation descriptions idealize independent posterior draws; MCMC error and autocorrelation must be controlled in practice.

## 4. Rubin's rules

Analyze each completed dataset using the same complete-data procedure. Let $\widehat Q_m$ estimate $Q$ and let $U_m$ estimate the variance of $\widehat Q_m$ (the squared standard error). For $M\geq2$, define

$$
\overline Q=\frac{1}{M}\sum_{m=1}^M\widehat Q_m,
\qquad
\overline U=\frac{1}{M}\sum_{m=1}^M U_m,
$$

$$
B=\frac{1}{M-1}\sum_{m=1}^M(\widehat Q_m-\overline Q)^2,
\qquad
T=\overline U+\left(1+\frac{1}{M}\right)B.
$$

The pooled estimate is $\overline Q$, with standard error $\sqrt T$. For large complete-data samples, Rubin's approximate $100(1-\gamma)\%$ interval is

$$
\overline Q\ \pm\ t_{\nu,1-\gamma/2}\sqrt T,
\qquad
\nu=(M-1)\left\{1+\frac{\overline U}{(1+1/M)B}\right\}^{2},
$$

where $t_{\nu,1-\gamma/2}$ is a Student-$t$ quantile and $\nu\to\infty$ as $B\to0$. When complete-data degrees of freedom are limited, the Barnard–Rubin adjustment is preferable (Rubin, 1987; Barnard and Rubin, 1999).

## 5. Why the rules work, and when they are valid

A useful sufficient framework places imputation and analysis in one coherent Bayesian model, with

$$
\widehat Q(Y)\approx E(Q\mid Y),
\qquad U(Y)\approx\operatorname{Var}(Q\mid Y).
$$

The law of total posterior variance gives

$$
\begin{aligned}
\operatorname{Var}(Q\mid Y_{\mathrm{obs}})
={}&E\!\left\{\operatorname{Var}(Q\mid Y)\mid Y_{\mathrm{obs}}\right\}\\
&+\operatorname{Var}\!\left\{E(Q\mid Y)\mid Y_{\mathrm{obs}}\right\}.
\end{aligned}
$$

The two terms are estimated by $\overline U$ and $B$. Averaging only $M$ independent imputations introduces additional Monte Carlo variance, estimated by $B/M$, giving $T$ for inference based on the finite-$M$ pooled estimator. Thus $B$ captures missing-data uncertainty, whereas $B/M$ is the extra cost of finitely many imputations; increasing $M$ does not remove $B$ (Bartlett and Hughes, 2020, Section 2.2).

This is a **Bayesian justification**, not by itself a proof of repeated-sampling confidence coverage. Under the MAR and prior assumptions above, a standard sufficient route to approximately valid frequentist inference requires:

- **A suitable statistical model:** the model is correctly specified for the inference in question, the target is identifiable, and the relevant posterior uncertainty is calibrated to sampling uncertainty.
- **Proper imputation for the target and analysis:** imputations are proper in Rubin's sense, including propagation of both model-fitting and missing-value uncertainty; properness is relative to the estimand and response mechanism.
- **Congeniality:** a common Bayesian model reproduces the imputer's predictive distribution and the analyst's complete-data posterior moments, at least asymptotically (Meng, 1994).
- **Valid complete-data inference:** $\widehat Q$ and $U$ support valid inference with fully observed data, with the regularity and approximate normality needed for the displayed interval (Murray, 2018).

These are sufficient conditions, rather than a claim that every form of uncongeniality causes failure. A flexible DPM does **not** automatically establish congeniality or frequentist calibration for an arbitrary subsequent analysis. MAR alone is also insufficient to justify Rubin's rules.


## 6. A small numerical example in R and Stan

### Design

For each observation, write $Y_i=(Y_{i1},Y_{i2},Y_{i3})^\top$. Generate one dataset of $n=400$ observations from each of

$$
\begin{aligned}
f_{\mathrm{N}}&=N_3(-0.1\mathbf{1},C),\\
f_{\mathrm{mix}}&=0.7N_3(-\mathbf{1},S)+0.3N_3(2\mathbf{1},S),
\end{aligned}
$$

where $\mathbf{1}$ is the three-dimensional vector of ones and

$$
S=
\begin{pmatrix}
1&0.5&0.3\\
0.5&1&0.4\\
0.3&0.4&1
\end{pmatrix},
\qquad
C=S+1.89\mathbf{1}\mathbf{1}^{\top}.
$$

The two distributions therefore have the same mean and covariance but different shapes. Delete each entry independently with probability $0.3$, independently of $Y$ (**MCAR**). Both imputation models receive the same incomplete dataset within each scenario.

The targets are $E(Y_3)$, $P(Y_3>2)$, and $\beta_1$, the coefficient of $Y_1$ in the population least-squares projection of $Y_3$ on $(1,Y_1,Y_2)$. In each completed dataset, use the sample mean, the indicator mean, and OLS, respectively. Their variance estimates are the sample variance divided by $n$, $\widehat p(1-\widehat p)/(n-1)$, and the HC1 sandwich variance. Under the mixture, the projection need not equal the true conditional mean function.

### Implementation

The reported computations use **R 4.5.0 and Stan (CmdStan 2.40.0)**. R generates the data and combines the analyses; Stan samples the model posterior with NUTS. The missing entries are integrated out of the observed-data likelihood. DPM component labels are also marginalized, and conditional completed datasets are drawn in Stan's generated-quantities block (Stan Development Team).

For the single Gaussian and for each mixture component, the priors are

$$
\mu_j\sim N(0,3^2),\qquad
\log\sigma_j\sim N(0,0.5^2),\qquad
\Omega\sim\operatorname{LKJ}(2),
$$

independently, where $\Omega$ is a correlation matrix and the covariance is $\operatorname{diag}(\sigma)\Omega\operatorname{diag}(\sigma)$. The DPM uses concentration $a=1$ and a stick-breaking truncation at $K=10$, with the tenth component receiving the residual mass (Ishwaran and James, 2001).

Each fit uses four chains, each with 500 warmup and 500 post-warmup iterations. Select $M=30$ completed datasets spaced across the chains and apply Rubin's rules with the Barnard–Rubin degrees-of-freedom adjustment. The root random seed is 20261130.

### Results

**True distribution: multivariate normal.**

| Target | Truth | Imputation | Estimate | SE | 95% interval |
|---|---:|---|---:|---:|---|
| $E(Y_3)$ | -0.1000 | MVN | -0.2190 | 0.0859 | [-0.3878, -0.0501] |
| $E(Y_3)$ | -0.1000 | DPM | -0.1986 | 0.0910 | [-0.3778, -0.0195] |
| $\beta_1$ | 0.3242 | MVN | 0.2871 | 0.0764 | [0.1350, 0.4393] |
| $\beta_1$ | 0.3242 | DPM | 0.2820 | 0.1057 | [0.0694, 0.4945] |
| $P(Y_3>2)$ | 0.1084 | MVN | 0.0889 | 0.0155 | [0.0584, 0.1194] |
| $P(Y_3>2)$ | 0.1084 | DPM | 0.0917 | 0.0166 | [0.0591, 0.1244] |

**True distribution: mixture of normals.**

| Target | Truth | Imputation | Estimate | SE | 95% interval |
|---|---:|---|---:|---:|---|
| $E(Y_3)$ | -0.1000 | MVN | -0.1758 | 0.0918 | [-0.3565, 0.0049] |
| $E(Y_3)$ | -0.1000 | DPM | -0.1412 | 0.0888 | [-0.3159, 0.0335] |
| $\beta_1$ | 0.3242 | MVN | 0.3747 | 0.0703 | [0.2340, 0.5153] |
| $\beta_1$ | 0.3242 | DPM | 0.3987 | 0.0761 | [0.2463, 0.5511] |
| $P(Y_3>2)$ | 0.1509 | MVN | 0.1353 | 0.0193 | [0.0973, 0.1732] |
| $P(Y_3>2)$ | 0.1509 | DPM | 0.1502 | 0.0204 | [0.1098, 0.1905] |

For the mixture dataset, the tail-probability estimate is 0.1353 under MVN imputation and 0.1502 under DPM imputation, compared with the true value 0.1509. The DPM regression-coefficient intervals are wider in both datasets, and its slope estimate is not closer to the truth in this realization.

These are **one-dataset illustrations**, not estimates of repeated-sampling bias or coverage. They demonstrate the complete impute–analyze–pool calculation; they do not establish the validity conditions in Section 5.

### Diagnostics and reproducibility

For the label-invariant model quantities $E_f(Y_3)$, $\operatorname{Var}_f(Y_3)$, $\operatorname{Cov}_f(Y_1,Y_2)$, $P_f(Y_3>2)$, and $\beta_1$, the maximum $\widehat R$ over all four fits was 1.004 and the minimum bulk effective sample size was 811.6. There were no divergences or maximum-treedepth hits across the 16 chains. The 95th percentiles of the DPM's final stick weight were 0.000224 for the Gaussian dataset and 0.000304 for the mixture dataset. The DPM remains an explicitly truncated approximation.

[Download the R and Stan code, data, numerical results, and diagnostics](mi-stan-experiment.zip). The R driver also supports multiple independent dataset replications for a larger simulation.


## References

- Barnard, J., and Rubin, D. B. (1999). Small-sample degrees of freedom with multiple imputation. *Biometrika*, **86**(4), 948–955. [https://doi.org/10.1093/biomet/86.4.948](https://doi.org/10.1093/biomet/86.4.948).
- Bartlett, J. W., and Hughes, R. A. (2020). Bootstrap inference for multiple imputation under uncongeniality and misspecification. *Statistical Methods in Medical Research*, **29**(12), 3533–3546. [https://doi.org/10.1177/0962280220932189](https://doi.org/10.1177/0962280220932189).
- Daniels, M. J., Linero, A., and Roy, J. (2024). *Bayesian Nonparametrics for Causal Inference and Missing Data*. Chapman & Hall/CRC. Chapter 6, especially Section 6.3.2. [https://doi.org/10.1201/9780429324222](https://doi.org/10.1201/9780429324222).
- Escobar, M. D., and West, M. (1995). Bayesian density estimation and inference using mixtures. *Journal of the American Statistical Association*, **90**(430), 577–588. [https://doi.org/10.1080/01621459.1995.10476550](https://doi.org/10.1080/01621459.1995.10476550).
- Ishwaran, H., and James, L. F. (2001). Gibbs sampling methods for stick-breaking priors. *Journal of the American Statistical Association*, **96**(453), 161–173. [https://doi.org/10.1198/016214501750332758](https://doi.org/10.1198/016214501750332758).
- Meng, X.-L. (1994). Multiple-imputation inferences with uncongenial sources of input. *Statistical Science*, **9**(4), 538–558. [https://doi.org/10.1214/ss/1177010269](https://doi.org/10.1214/ss/1177010269).
- Murray, J. S. (2018). Multiple imputation: A review of practical and theoretical findings. *Statistical Science*, **33**(2), 142–159. [https://doi.org/10.1214/18-STS644](https://doi.org/10.1214/18-STS644).
- Rubin, D. B. (1976). Inference and missing data. *Biometrika*, **63**(3), 581–592. [https://doi.org/10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581).
- Rubin, D. B. (1987). *Multiple Imputation for Nonresponse in Surveys*. Wiley. [https://doi.org/10.1002/9780470316696](https://doi.org/10.1002/9780470316696).

- Stan Development Team. *Stan User's Guide*, version 2.40. [Missing Data and Partially Known Parameters](https://mc-stan.org/docs/stan-users-guide/missing-data.html); [Finite Mixtures](https://mc-stan.org/docs/stan-users-guide/finite-mixtures.html).

## Related Notes

- [[missing-data-analysis|Missing Data Analysis]]
