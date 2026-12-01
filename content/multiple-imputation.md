---
title: "Multiple Imputation"
description: "A personal motivation for multiple imputation, parametric and plug-in procedures, Dirichlet process mixtures, and Rubin's rules under MAR."
tags:
  - missing-data
  - multiple-imputation
  - bayesian-inference
---

## Step 0. Why I became interested in multiple imputation

I used to have little interest in multiple imputation (MI). If the estimand is already specified, such as a mean or a regression coefficient, I would prefer to choose an estimator suited to that target, for example a doubly robust estimator when appropriate. Estimating an entire distribution just to estimate one particular functional seemed wasteful to me.

Meeting Professor Michael Daniels at a research workshop in Oklahoma, and subsequently reading his textbook with Linero and Roy (2024), made me interested in MI. For statistical users who are less familiar with semiparametric methods, there is clear value in receiving multiple completed datasets that they can analyze using familiar methods, without having to specify a single estimand before imputation.

I also want to make the observation pattern visible in the notation. Although the usual notation for the observed and missing portions is easy to read, it does not explicitly show which coordinates are observed. For a single observation $Y$, I write $Y^{(R)}$ for the observed components under its pattern $R$, and $Y^{(-R)}$ for the missing components. The symbol $-R$ labels the complementary coordinates; it is not numerical negation.

## 1. Setup

Following the observation-pattern notation in Morikawa, Kano, and Sugasawa (2026, Section 2), let $Y\in\mathbb R^p$ be a generic observation with density $f$, and let

$$
R\in\mathcal R\subseteq\{0,1\}^p
$$

be its random observation pattern. Its $j$th coordinate equals one if variable $j$ is observed and zero otherwise. For each fixed $r\in\mathcal R$ and $y\in\mathbb R^p$, define

$$
y^{(r)}=(y_j:r_j=1),\qquad
y^{(-r)}=(y_j:r_j=0),\qquad
|r|=\sum_{j=1}^p r_j.
$$

For independent copies $(Y_i,R_i)$, $i=1,\ldots,n$, write $Y_i=(Y_{i1},\ldots,Y_{ip})$, $R_i=(R_{i1},\ldots,R_{ip})$, and

$$
\mathcal O_n=\{(R_i,Y_i^{(R_i)}):i=1,\ldots,n\},\qquad
\mathcal Y_n=(Y_1,\ldots,Y_n).
$$

Thus $R_i$ is the $p$-dimensional pattern for observation $i$, $\mathcal O_n$ is the observed sample, and $\mathcal Y_n$ is the complete sample.

As in [[missing-data-analysis|Missing Data Analysis]], use

$$
\begin{aligned}
\pi_r(y)&=P(R=r\mid Y=y),\\
\pi_r(y^{(r)})&=P\{R=r\mid Y^{(r)}=y^{(r)}\}.
\end{aligned}
$$

The same symbol $\pi_r$ denotes two generally different conditional probabilities; its argument shows which variables are conditioned on. We assume **missing at random (MAR)**:

$$
\pi_r(y)=\pi_r(y^{(r)})
\quad\text{for every }r\text{ and }f\text{-almost every }y.
$$

Assume also that the data-model and missingness parameters are distinct and have independent priors. The mechanism can then be omitted from Bayesian inference for $f$ (Rubin, 1976). For each subsequent analysis, let $Q=Q(f)$ be a scalar estimand identifiable from the observed-data distribution, such as a mean, regression coefficient, or contrast.

## 2. Parametric imputation

### 2.1. Posterior-predictive imputation

First suppose $f=f_\theta$, with prior $p(\theta)$. For a fixed $r\in\mathcal R$, the marginal density of the observed coordinates is

$$
f_\theta(y^{(r)})
=\int_{\mathbb R^{p-|r|}} f_\theta(y^{(r)},y^{(-r)})\,\mathrm d y^{(-r)}.
$$

Here $f_\theta(y^{(r)},y^{(-r)})$ places the two subvectors in their original coordinates. The integration has fixed dimension $p-|r|$. The population marginal $f_\theta(y^{(r)})$ generally differs from the density conditional on $R=r$.

The observed-data posterior, omitting the ignorable missingness mechanism, is

$$
p(\theta\mid\mathcal O_n)
\propto p(\theta)
\prod_{r\in\mathcal R}\prod_{i:R_i=r}
f_\theta\{Y_i^{(r)}\}.
$$

Each observation contributes the marginal density for its realized pattern.

For each imputation $m=1,\ldots,M$, independently draw

$$
\theta^{[m]}\sim p(\theta\mid\mathcal O_n).
$$

Then, for each fixed $r\in\mathcal R$ and each $i$ with $R_i=r$, draw

$$
Y_i^{(-r)[m]}
\sim f_{\theta^{[m]}}\{\,\cdot\mid Y_i^{(r)}\},
\qquad i\text{ such that }R_i=r.
$$

For this fixed pattern, the conditional density is

$$
f_\theta(y^{(-r)}\mid y^{(r)})
=\frac{f_\theta(y^{(r)},y^{(-r)})}{f_\theta(y^{(r)})}.
$$

The notation $Y_i^{(-r)[m]}$ separates the missing-coordinate label $(-r)$ from the imputation index $[m]$. Keep $Y_i^{(r)}$ unchanged and insert the draws in their original positions to form $Y_i^{[m]}$. The completed sample is $\mathcal Y_n^{[m]}=(Y_1^{[m]},\ldots,Y_n^{[m]})$. Use the same $\theta^{[m]}$ for every observation in this sample. For example, a multivariate normal model with $\theta=(\mu,\Sigma)$ yields conditional-normal imputations.

Drawing both the parameter and the missing values propagates uncertainty about the fitted distribution and the unobserved entries (Rubin, 1987; Murray, 2018).

### 2.2. A plug-in alternative

Instead of drawing a new parameter, one may estimate $\theta$ once from $\mathcal O_n$ and hold this estimate $\widehat\theta$ fixed across imputations. For each fixed $r\in\mathcal R$,

$$
Y_i^{(-r)[m]}
\sim f_{\widehat\theta}\{\,\cdot\mid Y_i^{(r)}\},
\qquad i\text{ such that }R_i=r,\quad m=1,\ldots,M.
$$

The missing values are still sampled independently conditional on the observed data and $\widehat\theta$. When $\widehat\theta$ is the observed-data maximum likelihood estimate, this is called **maximum likelihood multiple imputation**. Wang and Robins (1998) develop large-sample theory for parametric MI procedures including this approach.

Plug-in MI requires a variance estimator appropriate to its imputation scheme; the usual Rubin variance formula cannot generally be used unchanged. Robins and Wang (2000) develop alternative variance theory, and von Hippel and Bartlett (2021) give practical variance estimators for maximum likelihood MI.

## 3. Bayesian nonparametric imputation

For continuous observations, a **Dirichlet process mixture (DPM)** replaces a single parametric density by

$$
f(y\mid G)=\int f(y\mid\mu,\Sigma)\,\mathrm dG(\mu,\Sigma),
\qquad G\sim\operatorname{DP}(a,G_0),
$$

where $f(y\mid\mu,\Sigma)$ is the $N_p(\mu,\Sigma)$ density, $a>0$ is a concentration parameter, and $G_0$ is a base distribution on $(\mu,\Sigma)$. A draw of $G$ is discrete, giving

$$
f(y\mid G)=\sum_{k=1}^{\infty}w_k f(y\mid\mu_k,\Sigma_k),
\qquad w_k\geq0,\quad \sum_k w_k=1.
$$

The mixture can represent skewness and multiple modes despite using Gaussian components (Escobar and West, 1995). Daniels, Linero, and Roy (2024, Chapter 6, especially Section 6.3.2) discuss DPMs in missing-data problems.

Under the same ignorability assumptions, draw

$$
G^{[m]}\sim P(G\in\,\cdot\mid\mathcal O_n),
$$

from the posterior distribution of $G$. For each fixed $r\in\mathcal R$, generate

$$
Y_i^{(-r)[m]}
\sim f\{\,\cdot\mid Y_i^{(r)},G^{[m]}\},
\qquad i\text{ such that }R_i=r.
$$

Use one shared $G^{[m]}$ per completed sample. Let $K$ be the mixture-component label. For a fixed mixture draw and pattern $r$, the probability of component $k$ given the observed coordinates is

$$
P(K=k\mid Y^{(r)}=y^{(r)},G)
=\frac{w_k f(y^{(r)}\mid\mu_k,\Sigma_k)}
{\sum_{\ell=1}^{\infty}w_\ell f(y^{(r)}\mid\mu_\ell,\Sigma_\ell)}.
$$

Here $f(y^{(r)}\mid\mu_k,\Sigma_k)$ is the marginal normal density of the observed coordinates in component $k$. After selecting a component, draw the missing coordinates from its conditional normal distribution. Imputation therefore uses the mixture conditional on the observed coordinates. Suitable kernels or extensions are needed for categorical or mixed data. The descriptions above idealize independent posterior draws; MCMC error and autocorrelation must be controlled in practice.

## 4. Rubin's rules

For the posterior-predictive procedures above, analyze each $\mathcal Y_n^{[m]}$ using the same complete-data procedure. Let $\widehat Q_m$ estimate $Q$ and let $U_m$ estimate its complete-data sampling variance. For $M\geq2$, define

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

The pooled estimate is $\overline Q$, with standard error $\sqrt T$. For confidence level $1-\gamma$, where $0<\gamma<1$, Rubin's approximate interval for large complete-data samples is

$$
\overline Q\ \pm\ t_{\nu,1-\gamma/2}\sqrt T,
\qquad
\nu=(M-1)\left\{1+\frac{\overline U}{(1+1/M)B}\right\}^{2},
$$

where $t_{\nu,1-\gamma/2}$ is a Student-$t$ quantile and $\nu\to\infty$ as $B\to0$. When complete-data degrees of freedom are limited, the Barnard–Rubin adjustment accounts for them (Rubin, 1987; Barnard and Rubin, 1999). These formulas concern posterior-predictive MI; Section 2.2 describes the separate variance-estimation issue for plug-in MI.

## 5. The variance decomposition behind Rubin's rules

Suppose imputation and analysis share a coherent Bayesian model, with

$$
\widehat Q(\mathcal Y_n)\approx E(Q\mid\mathcal Y_n),
\qquad U(\mathcal Y_n)\approx\operatorname{Var}(Q\mid\mathcal Y_n).
$$

Under ignorability, the law of total posterior variance gives

$$
\begin{aligned}
\operatorname{Var}(Q\mid\mathcal O_n)
={}&E\!\left\{\operatorname{Var}(Q\mid\mathcal Y_n)\mid\mathcal O_n\right\}\\
&+\operatorname{Var}\!\left\{E(Q\mid\mathcal Y_n)\mid\mathcal O_n\right\}.
\end{aligned}
$$

The two terms are estimated by $\overline U$ and $B$. Averaging only $M$ independent imputations adds Monte Carlo variance $B/M$, which explains the expression $T=\overline U+(1+1/M)B$ for inference based on the finite-$M$ pooled estimator. Increasing $M$ removes this extra Monte Carlo error, but not the uncertainty represented by $B$ (Rubin, 1987).

The exact identities, a frequentist justification under explicit assumptions, and the derivation of the approximate degrees of freedom are given separately in [[rubins-rules-justification|Justification of Rubin's Rules]].

## References

- Barnard, J., and Rubin, D. B. (1999). Small-sample degrees of freedom with multiple imputation. *Biometrika*, **86**(4), 948–955. [https://doi.org/10.1093/biomet/86.4.948](https://doi.org/10.1093/biomet/86.4.948).
- Daniels, M. J., Linero, A., and Roy, J. (2024). *Bayesian Nonparametrics for Causal Inference and Missing Data*. Chapman & Hall/CRC. Chapter 6, especially Section 6.3.2. [https://doi.org/10.1201/9780429324222](https://doi.org/10.1201/9780429324222).
- Escobar, M. D., and West, M. (1995). Bayesian density estimation and inference using mixtures. *Journal of the American Statistical Association*, **90**(430), 577–588. [https://doi.org/10.1080/01621459.1995.10476550](https://doi.org/10.1080/01621459.1995.10476550).
- Morikawa, K., Kano, Y., and Sugasawa, S. (2026). On ignorability beyond missing at random: Completion-invariant missingness for nonmonotone missing data. *arXiv preprint*, arXiv:2611.16278. Section 2. [https://arxiv.org/abs/2611.16278](https://arxiv.org/abs/2611.16278).
- Murray, J. S. (2018). Multiple imputation: A review of practical and theoretical findings. *Statistical Science*, **33**(2), 142–159. [https://doi.org/10.1214/18-STS644](https://doi.org/10.1214/18-STS644).
- Robins, J. M., and Wang, N. (2000). Inference for imputation estimators. *Biometrika*, **87**(1), 113–124. [https://doi.org/10.1093/biomet/87.1.113](https://doi.org/10.1093/biomet/87.1.113).
- Rubin, D. B. (1976). Inference and missing data. *Biometrika*, **63**(3), 581–592. [https://doi.org/10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581).
- Rubin, D. B. (1987). *Multiple Imputation for Nonresponse in Surveys*. Wiley. [https://doi.org/10.1002/9780470316696](https://doi.org/10.1002/9780470316696).
- von Hippel, P. T., and Bartlett, J. W. (2021). Maximum likelihood multiple imputation: Faster imputations and consistent standard errors without posterior draws. *Statistical Science*, **36**(3), 400–420. [https://doi.org/10.1214/20-STS793](https://doi.org/10.1214/20-STS793).
- Wang, N., and Robins, J. M. (1998). Large-sample theory for parametric multiple imputation procedures. *Biometrika*, **85**(4), 935–948. [https://doi.org/10.1093/biomet/85.4.935](https://doi.org/10.1093/biomet/85.4.935).

## Related Notes

- [[missing-data-analysis|Missing Data Analysis]]
- [[rubins-rules-justification|Justification of Rubin's Rules]]
