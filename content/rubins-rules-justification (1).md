---
title: "Justification of Rubin's Rules"
description: "A conditional variance identity, a frequentist coverage theorem, and the finite-imputation approximation behind Rubin's rules."
tags:
  - missing-data
  - multiple-imputation
  - statistical-theory
---

This note gives a sufficient theoretical justification for the combining rules in [[multiple-imputation|An Outline of Conventional Multiple Imputation under MAR]]. The variance calculation and the confidence-coverage argument are separate: an identity for posterior moments does not, by itself, establish repeated-sampling coverage. The arguments below are written out explicitly; the underlying framework is due to Rubin (1987) and Meng (1994). See also Murray (2018, Sections 3.1–3.4).

## 1. Setup and assumptions

Let $Y\in\mathbb R^p$ denote a generic individual observation and let $R\in\mathcal R\subseteq\{0,1\}^p$ denote its random observation pattern. Let $(Y_i,R_i)$, $i=1,\ldots,n$, be independent and identically distributed copies of $(Y,R)$. Following the individual-level notation of Morikawa, Kano, and Sugasawa (2026, Section 2), define the complete sample and observed records by

$$
\mathcal Y_n=(Y_1,\ldots,Y_n),\qquad
O_i=(R_i,Y_i^{(R_i)}),\qquad
D_n:=\mathcal O_n=\{O_i:i=1,\ldots,n\}.
$$

For a fixed $r\in\mathcal R$, $r_j=1$ indicates that coordinate $j$ is observed. Write $|r|=\sum_{j=1}^p r_j$ and let $y^{(r)}=(y_j:r_j=1)$ and $y^{(-r)}=(y_j:r_j=0)$ be the observed and missing coordinate projections. Whenever two such coordinate blocks are assembled, they retain their original coordinate positions.

Let $Q$ be a scalar estimand. Assume MAR, distinct parameters for the data distribution and response mechanism, and independent priors, so the response mechanism can be omitted from Bayesian inference for $Q$. For the next two sections, impose a **coherent Bayesian analysis**: the imputer draws all missing coordinates jointly, conditional on $D_n$, under the same model whose complete-data posterior moments the analyst reports,

$$
a(\mathcal Y_n)=E(Q\mid\mathcal Y_n),\qquad
v(\mathcal Y_n)=\operatorname{Var}(Q\mid\mathcal Y_n).
$$

This is an exact, sufficient version of congeniality. Practical complete-data estimators and squared standard errors can replace these moments when their approximation errors are negligible at the relevant asymptotic orders. Bayesian coherence alone is not a claim of frequentist calibration.

Generate $M\geq2$ completed datasets independently from the posterior predictive completion law,

$$
\mathcal Y_n^{[m]}\sim\mathcal L(\mathcal Y_n\mid D_n),
\qquad m=1,\ldots,M.
$$

For a row $i$ with realized pattern $R_i=r$, write its imputed missing coordinates as $Y_i^{(-r)[m]}$. The completed row satisfies

$$
(Y_i^{[m]})^{(r)}=Y_i^{(r)},\qquad
(Y_i^{[m]})^{(-r)}=Y_i^{(-r)[m]}.
$$

The completed sample is $\mathcal Y_n^{[m]}=(Y_1^{[m]},\ldots,Y_n^{[m]})$. The joint draw retains the dependence between rows induced by shared model parameters. Set $a_m=a(\mathcal Y_n^{[m]})$ and $v_m=v(\mathcal Y_n^{[m]})$. Square brackets identify the imputation index. Define

$$
\bar a_M=\frac1M\sum_m a_m,\qquad
\bar v_M=\frac1M\sum_m v_m,\qquad
B_M=\frac1{M-1}\sum_m(a_m-\bar a_M)^2,
$$

$$
T_M=\bar v_M+(1+M^{-1})B_M.
$$

The predictive draws are artificial randomizations. Conditional on $D_n$, they are independent of the unknown $Q$ under its posterior distribution.

## 2. An exact conditional identity

Put

$$
q_n=E\{a(\mathcal Y_n)\mid D_n\},\qquad
U_n=E\{v(\mathcal Y_n)\mid D_n\},\qquad
b_n=\operatorname{Var}\{a(\mathcal Y_n)\mid D_n\}.
$$

The tower property and the law of total variance give

$$
q_n=E(Q\mid D_n),\qquad
V_n:=\operatorname{Var}(Q\mid D_n)=U_n+b_n.
\tag{1}
$$

**Proposition 1.** If the displayed second moments are finite, then

$$
E(T_M\mid D_n)
=E\{(\bar a_M-Q)^2\mid D_n\}
=U_n+(1+M^{-1})b_n.
\tag{2}
$$

The expectation in the middle integrates over both $Q\mid D_n$ and the independent imputation randomization.

**Proof.** Independence of the imputations yields

$$
E(\bar a_M\mid D_n)=q_n,\qquad
\operatorname{Var}(\bar a_M\mid D_n)=b_n/M.
$$

Also $E(\bar v_M\mid D_n)=U_n$. The identity

$$
\sum_m(a_m-\bar a_M)^2
=\sum_m(a_m-q_n)^2-M(\bar a_M-q_n)^2
$$

shows that $E(B_M\mid D_n)=b_n$. Therefore the first member of (2) is $U_n+(1+M^{-1})b_n$. For the second member, write

$$
\bar a_M-Q=(\bar a_M-q_n)+(q_n-Q).
$$

The cross term has conditional expectation zero because the two terms are conditionally independent and centered. Their conditional second moments are $b_n/M$ and $V_n$, respectively. Apply (1). $\square$

Equation (2) explains the two occurrences of $B_M$: one estimates the missing-data contribution to posterior uncertainty; the additional $B_M/M$ estimates uncertainty from using finitely many imputations. Increasing $M$ removes only the latter.

There is an important conditioning distinction. Generating artificial datasets does not add information about $Q$:

$$
\operatorname{Var}(Q\mid D_n,\mathcal Y_n^{[1]},\ldots,\mathcal Y_n^{[M]})=V_n.
$$

Thus $T_M$ estimates the posterior-and-imputation mean squared error of the randomized estimator, rather than a changed posterior variance after treating the artificial values as new observations. Nor does (2) alone prove frequentist coverage for a fixed true value $Q_0$.

## 3. A frequentist coverage theorem

Now let $D_n$ vary under a fixed true data-generating law with target $Q_0$. The quantities $q_n,U_n,b_n,V_n$ defined above now vary with the observed records. Here is a sufficient, explicit asymptotic result; it does not assert that every MAR model satisfies its assumptions.

**Proposition 2.** Suppose, for some $v>0$,

$$
\sqrt n(q_n-Q_0)\ \xrightarrow{d}\ N(0,v),
\qquad nV_n\ \xrightarrow{p}\ v.
\tag{3}
$$

For an independent predictive completion $\mathcal Y_n^*$, suppose also

$$
n^2E\{[a(\mathcal Y_n^*)-q_n]^4\mid D_n\}=O_p(1),
\qquad
n^2\operatorname{Var}\{v(\mathcal Y_n^*)\mid D_n\}=O_p(1).
\tag{4}
$$

If $M=M_n\to\infty$, then

$$
\frac{\bar a_{M_n}-Q_0}{\sqrt{T_{M_n}}}
\ \xrightarrow{d}\ N(0,1).
\tag{5}
$$

Consequently $\bar a_{M_n}\pm z_{1-\gamma/2}\sqrt{T_{M_n}}$ has limiting frequentist coverage $1-\gamma$.

**Proof.** Because $0\leq b_n\leq V_n$, (3) implies $nb_n=O_p(1)$. Conditional independence and Chebyshev's inequality give

$$
nE\{(\bar a_{M_n}-q_n)^2\mid D_n\}
=\frac{nb_n}{M_n}\ \xrightarrow{p}\ 0,
$$

and hence $\sqrt n(\bar a_{M_n}-q_n)=o_p(1)$. Under (4), the usual conditional variance formulas for a sample average and an unbiased sample variance give

$$
n(\bar v_{M_n}-U_n)=o_p(1),\qquad
n(B_{M_n}-b_n)=o_p(1).
$$

It follows that

$$
nT_{M_n}=n(U_n+b_n)+o_p(1)\ \xrightarrow{p}\ v.
$$

Combining this with (3) proves (5) by Slutsky's theorem. $\square$

Condition (3) is the frequentist calibration step: the posterior variance must agree, to first order, with the sampling variance of its center.

### A regular parametric case

To see how (3) arises, suppose $f=f_\theta$ and $Q=q(\theta)$. For each fixed $r\in\mathcal R$ and $x\in\mathbb R^{|r|}$, define the coordinate marginal

$$
f_\theta^{(r)}(x)
=\int_{\mathbb R^{p-|r|}} f_\theta(x,z)\,\mathrm d z.
$$

Here $f_\theta(x,z)$ places $x$ and $z$ in the coordinates selected by $r$ and its complement. The integration variable $z$ lies in a fixed space of dimension $p-|r|$. For $|r|=p$ the marginal is the full density, and for $|r|=0$ it equals one. Under MAR, the joint density of one observed record factors as

$$
p_{\theta,\psi}(r,x)
=g_\psi(r\mid x)f_\theta^{(r)}(x),
\qquad r\in\mathcal R,\quad x\in\mathbb R^{|r|}.
$$

Thus the log likelihood for $\theta$, up to an additive term independent of $\theta$, is

$$
\ell_n(\theta)
=\sum_{i=1}^n\sum_{r\in\mathcal R}
\mathbb I(R_i=r)\log f_\theta^{(r)}\{Y_i^{(r)}\}.
$$

Only the term for the realized pattern contributes for each row. Define the score for a fixed record and its information matrix by

$$
s_\theta(r,x)=\nabla_\theta\log f_\theta^{(r)}(x),
$$

$$
J=E_{\theta_0,\psi_0}\!\left[
 s_{\theta_0}(R,Y^{(R)})
 s_{\theta_0}(R,Y^{(R)})^{\top}
\right].
$$

The expectation is under the true joint law of the generic individual pair $(R,Y^{(R)})$. In general $f_\theta^{(r)}$ is not the density conditional on $R=r$.

Assume a correctly specified, identifiable, finite-dimensional model, an interior true parameter $\theta_0$, nonsingular $J$, and a prior positive and continuous near $\theta_0$. Impose the usual additional regularity conditions for the maximum likelihood estimator $\widehat\theta_n$ and a Bernstein–von Mises theorem, including convergence of the first two posterior moments. If $q$ is differentiable with $d=\nabla q(\theta_0)$ and $d^{\top}J^{-1}d>0$, these results give

$$
\sqrt n(\widehat\theta_n-\theta_0)
\xrightarrow{d}N(0,J^{-1}),
\qquad
q_n=q(\widehat\theta_n)+o_p(n^{-1/2}),
$$

$$
nV_n\xrightarrow{p}d^{\top}J^{-1}d.
$$

The delta method now gives (3) with $v=d^{\top}J^{-1}d$ (van der Vaart, 1998, Chapter 10). Convergence of posterior distributions alone is insufficient for the moment statements; the stated moment control is needed. The imputation moment bounds in (4) remain additional assumptions.

For Bayesian nonparametric models, calibration must be justified for the particular functional $Q$; flexibility of a Dirichlet process mixture alone does not establish it. Under model misspecification, posterior curvature and sampling variance can differ.

## 4. Why the finite-$M$ interval uses a $t$ approximation

For fixed $M$, $B_M$ remains noisy relative to $b_n$, even as $n$ increases. To describe the standard approximation, strengthen the regular asymptotic setting as follows: $nU_n\xrightarrow{p}u$, $nb_n\xrightarrow{p}b$, $v=u+b$, $nv_m\xrightarrow{p}u$ for each $m$, and, conditionally on $D_n$, the vector $\sqrt n(a_m-q_n)$ converges to independent $N(0,b)$ variables. The conditional convergence is in probability to this nonrandom law, so its limiting randomization is independent of the sampling limit in (3).

For $b>0$, these conditions give

$$
\sqrt n(\bar a_M-Q_0)\ \xrightarrow{d}
N\{0,u+(1+M^{-1})b\},
$$

$$
nT_M\ \xrightarrow{d}
u+(1+M^{-1})b\frac{X}{M-1},
\qquad X\sim\chi^2_{M-1},
\tag{6}
$$

with independent limiting numerator and denominator. The variance estimate in (6) is a constant plus a scaled chi-square variable; it is not generally itself scaled chi-square. Matching its first two moments to $\tau\chi^2_\nu/\nu$, where $\tau=u+(1+M^{-1})b$, yields

$$
\nu=(M-1)
\left\{1+\frac{u}{(1+M^{-1})b}\right\}^2.
$$

Replacing $u$ and $b$ by their estimates gives Rubin's familiar degrees of freedom,

$$
\widehat\nu=(M-1)
\left\{1+\frac{\bar v_M}{(1+M^{-1})B_M}\right\}^2,
$$

and the interval $\bar a_M\pm t_{\widehat\nu,1-\gamma/2}\sqrt{T_M}$. This is a Satterthwaite approximation, not an exact finite-$M$ coverage theorem. When complete-data uncertainty itself has limited degrees of freedom, the Barnard–Rubin adjustment addresses that additional source of uncertainty (Barnard and Rubin, 1999).

## 5. An exact normal-mean calculation

An algebraic example makes the variance identity concrete. Take $p=1$, let $Y_i\sim N(Q_0,\sigma^2)$ independently with known $\sigma^2$, and suppose missingness is MCAR. Define the set of observed individuals by

$$
\mathcal A=\{i:R_i=1\},\qquad k=|\mathcal A|,\qquad h=n-k.
$$

Condition on a realization of $\mathcal A$ with $k>0$, and let $\bar Y_{\mathcal A}=k^{-1}\sum_{i\in\mathcal A}Y_i$ be the mean of its observed values. Under the flat prior for $Q$,

$$
Q\mid D_n\sim N(\bar Y_{\mathcal A},\sigma^2/k).
$$

For each imputation, draw $Q^{[m]}$ from this posterior and then draw the $h$ missing values independently from $N(Q^{[m]},\sigma^2)$. The complete-data analysis reports the completed sample mean $a_m$ and $v_m=\sigma^2/n$. Direct calculation gives

$$
q_n=\bar Y_{\mathcal A},\qquad
U_n=\frac{\sigma^2}{n},\qquad
b_n=\frac{h^2\sigma^2/k+h\sigma^2}{n^2}
=\frac{h\sigma^2}{nk}.
$$

Since $\operatorname{Var}_{Q_0}(\bar Y_{\mathcal A}\mid\mathcal A)=\sigma^2/k$, averaging over both observed samples and imputations yields the exact frequentist identity

$$
\operatorname{Var}_{Q_0}(\bar a_M\mid\mathcal A)
=\frac{\sigma^2}{k}+\frac{h\sigma^2}{Mnk}
=E_{Q_0}(T_M\mid\mathcal A).
\tag{7}
$$

Both terms in the numerator of $b_n$ matter: $h^2\sigma^2/k$ comes from the shared posterior draw of $Q$, and $h\sigma^2$ comes from the residual variation of the missing values. Holding $Q=\bar Y_{\mathcal A}$ fixed removes the first term. In that plug-in procedure, applying the unchanged Rubin variance formula gives

$$
E_{Q_0}(T_M\mid\mathcal A)
-\operatorname{Var}_{Q_0}(\bar a_M\mid\mathcal A)
=-\frac{h^2\sigma^2}{n^2k}.
$$

This example illustrates why a stochastic plug-in procedure can still require a different variance calculation. It does not imply that plug-in MI cannot be valid: Wang and Robins (1998) develop its large-sample theory.

## 6. Scope

The argument establishes a sufficient route through a coherent model, calibrated posterior moments, and controlled imputation error. In Rubin's terminology, properness is relative to an estimand and response mechanism; it is not a property of a random-number algorithm in isolation (Murray, 2018, Section 3.3). MAR makes the response mechanism ignorable under the stated assumptions; it does not supply those further properties. A robust complete-data variance estimate also does not, by itself, repair an incompatible imputation model or establish the posterior-moment identities. Under uncongeniality or misspecification, Rubin's variance can be too large or too small; methods that account for the actual imputation and analysis procedures are then needed (Meng, 1994; Bartlett and Hughes, 2020).

## References

- Barnard, J., and Rubin, D. B. (1999). Small-sample degrees of freedom with multiple imputation. *Biometrika*, **86**(4), 948–955. [https://doi.org/10.1093/biomet/86.4.948](https://doi.org/10.1093/biomet/86.4.948).
- Bartlett, J. W., and Hughes, R. A. (2020). Bootstrap inference for multiple imputation under uncongeniality and misspecification. *Statistical Methods in Medical Research*, **29**(12), 3533–3546. [https://doi.org/10.1177/0962280220932189](https://doi.org/10.1177/0962280220932189).
- Meng, X.-L. (1994). Multiple-imputation inferences with uncongenial sources of input. *Statistical Science*, **9**(4), 538–558. [https://doi.org/10.1214/ss/1177010269](https://doi.org/10.1214/ss/1177010269).
- Morikawa, K., Kano, Y., and Sugasawa, S. (2026). On ignorability beyond missing at random: Completion-invariant missingness for nonmonotone missing data. *arXiv:2611.16278*. [https://arxiv.org/abs/2611.16278](https://arxiv.org/abs/2611.16278).
- Murray, J. S. (2018). Multiple imputation: A review of practical and theoretical findings. *Statistical Science*, **33**(2), 142–159. [https://doi.org/10.1214/18-STS644](https://doi.org/10.1214/18-STS644).
- Rubin, D. B. (1987). *Multiple Imputation for Nonresponse in Surveys*. Wiley. [https://doi.org/10.1002/9780470316696](https://doi.org/10.1002/9780470316696).
- van der Vaart, A. W. (1998). *Asymptotic Statistics*. Cambridge University Press. Chapter 10, especially Section 10.2. [https://doi.org/10.1017/CBO9780511802256](https://doi.org/10.1017/CBO9780511802256).
- Wang, N., and Robins, J. M. (1998). Large-sample theory for parametric multiple imputation procedures. *Biometrika*, **85**(4), 935–948. [https://doi.org/10.1093/biomet/85.4.935](https://doi.org/10.1093/biomet/85.4.935).

## Related Notes

- [[multiple-imputation|An Outline of Conventional Multiple Imputation under MAR]]
