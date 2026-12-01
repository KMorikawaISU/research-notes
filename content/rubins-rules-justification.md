---
title: "Rubin's Rules"
description: "A concise variance calculation and sufficient conditions for Rubin's confidence intervals, using the notation of the multiple-imputation note."
tags:
  - missing-data
  - multiple-imputation
  - statistical-theory
---

This note explains the variance formula in [[multiple-imputation|Multiple imputation]] and gives sufficient conditions for frequentist confidence intervals. It uses the same notation throughout (Rubin, 1987; Meng, 1994).

## 1. Data, estimates, and variances

For $n$ independent observations $Y_i\in\mathbb R^p$, let $R_i\in\mathcal R\subseteq\{0,1\}^p$ be individual $i$'s observation pattern: $R_{ij}=1$ means variable $j$ is observed. Following Morikawa, Kano, and Sugasawa (2026), write

$$
\mathcal O_n=\{(R_i,Y_i^{(R_i)}):i=1,\ldots,n\},
\qquad
\mathcal Y_n=(Y_1,\ldots,Y_n)
$$

for the **observed sample** and **complete sample**. For a fixed pattern $r$, $Y_i^{(r)}$ selects the observed coordinates and $Y_i^{(-r)}$ the missing ones.

Let $Q$ be a scalar estimand. Assume MAR, distinct data-model and missingness parameters, and independent priors, so that the missingness mechanism is ignorable. For this proof, imputation and analysis use the same Bayesian model. The complete-data procedure reports the posterior mean and variance

$$
\widehat Q(\mathcal Y_n)=E(Q\mid\mathcal Y_n),
\qquad
U(\mathcal Y_n)=\operatorname{Var}(Q\mid\mathcal Y_n).
$$

Generate $M\geq2$ completed samples $\mathcal Y_n^{[m]}=(Y_1^{[m]},\ldots,Y_n^{[m]})$, $m=1,\ldots,M$, independently from the posterior predictive completion law given $\mathcal O_n$. For each row with $R_i=r$, retain $Y_i^{(r)}$ and fill in $Y_i^{(-r)[m]}$. Evaluate the complete-data procedure on each completed sample:

$$
\widehat Q_m=\widehat Q(\mathcal Y_n^{[m]}),
\qquad
U_m=U(\mathcal Y_n^{[m]}).
$$

Thus $\widehat Q_m$ is the estimate from imputation $m$, and $U_m$ is its complete-data variance. Define the pooled estimate and the within-imputation variance by

$$
\overline Q=\frac1M\sum_{m=1}^M\widehat Q_m,
\qquad
\overline U=\frac1M\sum_{m=1}^M U_m.
$$

The between-imputation variance $B$ and Rubin's total variance estimate $T$ are

$$
B=\frac1{M-1}\sum_{m=1}^M(\widehat Q_m-\overline Q)^2,
\qquad
T=\overline U+\left(1+\frac1M\right)B.
$$

The reported standard error is $\sqrt T$.

## 2. Why the variance formula has this form

Assume the relevant second moments are finite. Under the shared model, total posterior variance gives

$$
\operatorname{Var}(Q\mid\mathcal O_n)
=
E(U_1\mid\mathcal O_n)
+\operatorname{Var}(\widehat Q_1\mid\mathcal O_n).
$$

Here subscript $1$ denotes any one of the identically distributed imputations. The sample variance $B$ is unbiased for the second term. Also,

$$
E(\overline Q\mid\mathcal O_n)=E(Q\mid\mathcal O_n),
\qquad
\operatorname{Var}(\overline Q\mid\mathcal O_n)
=\frac1M\operatorname{Var}(\widehat Q_1\mid\mathcal O_n).
$$

The artificial imputation draws are independent of $Q$ conditional on $\mathcal O_n$. Adding the posterior variance of $Q$ and the conditional variance of $\overline Q$ therefore proves

$$
\begin{aligned}
E(T\mid\mathcal O_n)
&=\operatorname{Var}(Q\mid\mathcal O_n)
+\frac1M\operatorname{Var}(\widehat Q_1\mid\mathcal O_n)\\
&=E\{(\overline Q-Q)^2\mid\mathcal O_n\}.
\end{aligned}
\tag{1}
$$

The last expectation averages over both the posterior of $Q$ and the imputation draws. Thus $\overline U+B$ estimates posterior uncertainty, while $B/M$ estimates the extra Monte Carlo variance from using only $M$ imputations. Equation (1) is a posterior mean-squared-error identity; frequentist coverage requires the additional step below.

## 3. Sufficient conditions for frequentist coverage

Let $Q_0$ be the fixed true value of the estimand. As $n\to\infty$, assume the posterior variance is positive and finite and the posterior mean is **frequentist calibrated**:

$$
\frac{E(Q\mid\mathcal O_n)-Q_0}
{\sqrt{\operatorname{Var}(Q\mid\mathcal O_n)}}
\xrightarrow{d}N(0,1).
\tag{2}
$$

This assumption says that the posterior standard deviation correctly scales the sampling error of its mean. In regular, correctly specified parametric models, a Bernstein–von Mises theorem together with convergence of posterior moments provides a standard route to (2) (van der Vaart, 1998, Chapter 10). For a Dirichlet process mixture, it must be justified for the particular estimand $Q$.

Let the number of imputations $M=M_n$ increase to infinity. To control Monte Carlo error, assume

$$
\frac{
E\!\left[\{\widehat Q_1-E(Q\mid\mathcal O_n)\}^{4}\mid\mathcal O_n\right]}
{\{\operatorname{Var}(Q\mid\mathcal O_n)\}^{2}}
=O_p(1),
\qquad
\frac{\operatorname{Var}(U_1\mid\mathcal O_n)}
{\{\operatorname{Var}(Q\mid\mathcal O_n)\}^{2}}
=O_p(1).
\tag{3}
$$

Here $O_p(1)$ means bounded in probability. These bounds keep the variability of the imputation summaries controlled relative to posterior uncertainty.

**Proof.** Conditional independence and total variance imply

$$
\frac{
E[\{\overline Q-E(Q\mid\mathcal O_n)\}^{2}\mid\mathcal O_n]}
{\operatorname{Var}(Q\mid\mathcal O_n)}
=
\frac{\operatorname{Var}(\widehat Q_1\mid\mathcal O_n)}
{M\operatorname{Var}(Q\mid\mathcal O_n)}
\leq\frac1M.
$$

Hence the standardized Monte Carlo error of $\overline Q$ converges to zero. The conditional variance formulas for the average $\overline U$ and sample variance $B$, together with (3), similarly give

$$
\frac{T}{\operatorname{Var}(Q\mid\mathcal O_n)}
\xrightarrow{p}1.
$$

Combining these facts with (2), Slutsky's theorem yields

$$
\frac{\overline Q-Q_0}{\sqrt T}
\xrightarrow{d}N(0,1).
\qquad\square
$$

Consequently, $\overline Q\pm z_{1-\gamma/2}\sqrt T$ has limiting coverage $1-\gamma$, where $0<\gamma<1$ and $z_{1-\gamma/2}$ is the corresponding standard normal quantile. MAR alone does not imply (2): validity also depends on the imputation model and the complete-data analysis.

## 4. The finite-$M$ interval

With large complete-data samples and finite $M$, Rubin's approximate interval is

$$
\overline Q\pm t_{\nu,1-\gamma/2}\sqrt T,
\qquad
\nu=(M-1)
\left\{1+\frac{\overline U}{(1+1/M)B}\right\}^{2},
$$

where $t_{\nu,1-\gamma/2}$ is the Student-$t$ quantile with $\nu$ degrees of freedom. If $B=0$, use the normal limit.

Under approximately conditionally normal imputation estimates, $B$ is approximately a scaled chi-square variable with $M-1$ degrees of freedom. Treating $\overline U$ as stable and matching the first two moments of $T$ gives the displayed Satterthwaite degrees of freedom (Rubin, 1987). This is an approximate interval. When the complete-data degrees of freedom are limited, the Barnard–Rubin adjustment also accounts for that uncertainty (Barnard and Rubin, 1999).

## 5. Example: a normal mean

Take $Q=\mu$, with independent $Y_i\sim N(\mu,\sigma^2)$, known $\sigma^2$, and MCAR missingness. Here $p=1$, so $R_i$ is the scalar indicator that $Y_i$ is observed. Define

$$
n_1=\sum_{i=1}^n R_i>0,\qquad
n_0=n-n_1,\qquad
\overline Y_1=\frac1{n_1}\sum_{i:R_i=1}Y_i.
$$

Thus $n_1$ and $n_0$ are the observed and missing counts, and $\overline Y_1$ is the mean of the observed values. Under a flat prior,

$$
\mu\mid\mathcal O_n\sim N(\overline Y_1,\sigma^2/n_1).
$$

For each imputation, draw one $\mu^{[m]}$ from this posterior and then draw the $n_0$ missing values independently from $N(\mu^{[m]},\sigma^2)$. The completed-sample mean and its complete-data variance estimate are

$$
\widehat\mu_m=\frac1n\sum_{i=1}^nY_i^{[m]},
\qquad U_m=\frac{\sigma^2}{n},
$$

with pooled mean $\overline\mu=M^{-1}\sum_{m=1}^M\widehat\mu_m$. Direct calculation gives

$$
\operatorname{Var}(\widehat\mu_m\mid\mathcal O_n)
=\frac{n_0^2\sigma^2/n_1+n_0\sigma^2}{n^2}
=\frac{n_0\sigma^2}{nn_1}.
$$

The first numerator term comes from the shared draw of $\mu$; the second comes from the conditional variation of the missing values. At a fixed true mean $\mu_0$, averaging over observed samples and imputations with the observation indicators held fixed gives the exact identity

$$
E_{\mu_0}(T\mid R_1,\ldots,R_n)
=\operatorname{Var}_{\mu_0}(\overline\mu\mid R_1,\ldots,R_n)
=\frac{\sigma^2}{n_1}+\frac{n_0\sigma^2}{Mnn_1}.
$$

Fixing $\mu^{[m]}=\overline Y_1$ removes the first numerator term in the between-imputation variance calculation. That plug-in procedure requires its own variance calculation; Wang and Robins (1998) develop the relevant large-sample theory.

## References

- Barnard, J., and Rubin, D. B. (1999). Small-sample degrees of freedom with multiple imputation. *Biometrika*, **86**(4), 948–955. [https://doi.org/10.1093/biomet/86.4.948](https://doi.org/10.1093/biomet/86.4.948).
- Meng, X.-L. (1994). Multiple-imputation inferences with uncongenial sources of input. *Statistical Science*, **9**(4), 538–558. [https://doi.org/10.1214/ss/1177010269](https://doi.org/10.1214/ss/1177010269).
- Morikawa, K., Kano, Y., and Sugasawa, S. (2026). On ignorability beyond missing at random: Completion-invariant missingness for nonmonotone missing data. *arXiv:2611.16278*. [https://arxiv.org/abs/2611.16278](https://arxiv.org/abs/2611.16278).
- Rubin, D. B. (1987). *Multiple Imputation for Nonresponse in Surveys*. Wiley. [https://doi.org/10.1002/9780470316696](https://doi.org/10.1002/9780470316696).
- van der Vaart, A. W. (1998). *Asymptotic Statistics*. Cambridge University Press. Chapter 10, especially Section 10.2. [https://doi.org/10.1017/CBO9780511802256](https://doi.org/10.1017/CBO9780511802256).
- Wang, N., and Robins, J. M. (1998). Large-sample theory for parametric multiple imputation procedures. *Biometrika*, **85**(4), 935–948. [https://doi.org/10.1093/biomet/85.4.935](https://doi.org/10.1093/biomet/85.4.935).

## Related Notes

- [[multiple-imputation|Multiple imputation]]
