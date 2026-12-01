---
title: "Missing Data Analysis"
description: "An introduction to missingness patterns, mechanisms, modeling strategies, and estimation, focusing on binary nonresponse."
tags:
  - missing-data
---

## 0. Scope of this note

Missing-data problems involve three separate questions: which entries are missing, how their absence depends on the data, and what assumptions make the target estimable. I summarize these distinctions here before discussing particular methods.

For estimation, I focus on **binary nonresponse**: covariates are always observed, and one outcome is either observed or missing. This is the simplest monotone setting. General longitudinal dropout requires additional sequential arguments and is outside this note's scope. Nonmonotone problems appear in the comparison table, with their identifying restrictions discussed separately in [[missing-data-mechanism|Missing Data Mechanism]]. The notation follows [[multiple-imputation|Multiple Imputation]].

## 1. Observation-pattern notation

Let $Y\in\mathbb R^p$ have density $f$, and let

$$
R\in\mathcal R\subseteq\{0,1\}^p
$$

be its observation pattern: $R_j=1$ means that $Y_j$ is observed. For a fixed $r\in\mathcal R$, write

$$
y^{(r)}=(y_j:r_j=1),\qquad
y^{(-r)}=(y_j:r_j=0),\qquad
|r|=\sum_{j=1}^p r_j.
$$

The label $-r$ selects the complementary coordinates; it is not numerical negation. Independent observations supply

$$
O_i=(R_i,Y_i^{(R_i)}),\qquad i=1,\ldots,n.
$$

Keep the conditioning variables explicit. For each pattern $r$, define

$$
\begin{aligned}
\pi_r(y)&=P(R=r\mid Y=y),\\
\pi_r(y^{(r)})&=P\{R=r\mid Y^{(r)}=y^{(r)}\}.
\end{aligned}
$$

The same symbol $\pi_r$ denotes two generally different conditional probabilities: $\pi_r(y)$ conditions on all variables, whereas $\pi_r(y^{(r)})$ conditions only on the coordinates observed under $r$. The argument indicates which conditioning variables are used. By conditional expectation,

$$
\pi_r(y^{(r)})
=E\{\pi_r(Y)\mid Y^{(r)}=y^{(r)}\}.
$$

Use $f$ for densities, with the arguments specifying the variables. In particular, $f(y^{(r)})$ is the marginal density of $Y^{(r)}$ in the full population. The joint observed-data density at pattern $r$ is

$$
f(y^{(r)},R=r)
=f(y^{(r)})\pi_r(y^{(r)}).
$$

Consequently, for $P(R=r)>0$,

$$
f(y^{(r)}\mid R=r)
=\frac{f(y^{(r)})\pi_r(y^{(r)})}{P(R=r)}.
$$

The left side is the density of $Y^{(r)}$ within that pattern. It generally differs from the population marginal $f(y^{(r)})$: observed cases need not represent the full population.

## 2. Monotone and nonmonotone patterns

Missingness is **monotone** if one common ordering of the variables makes every possible pattern satisfy

$$
r_1\geq r_2\geq\cdots\geq r_p.
$$

Thus, observing a later variable entails observing all earlier ones. Longitudinal dropout without re-entry has this structure. **Nonmonotone** patterns cannot all be arranged this way; for example, patterns $(1,0)$ and $(0,1)$ have observed-coordinate sets that are not nested. This classification concerns the arrangement of missing entries, independently of MAR or MNAR.

For the binary nonresponse setting used below, let

$$
Y=(X^\top,Z)^\top,\qquad X\in\mathbb R^{p-1},\quad Z\in\mathbb R,
\qquad R_Z=\mathbb I(Z\text{ is observed}),
$$

with $X$ always observed. The observation pattern is

$$
R=(\mathbf1_{p-1},R_Z),\qquad
\mathcal R\subseteq\{(\mathbf1_{p-1},0),(\mathbf1_{p-1},1)\}.
$$

The scalar response indicator is $R_Z$; $R$ is the full observation-pattern vector. For observation $i$, write $R_{Z,i}$.

The distinction matters even when there is no time ordering. In a survey, two items can be missing in different respondents, producing nonmonotone item nonresponse. An entire outcome block missing together can be treated as one response decision when the variables outside that block are always observed.

## 3. MCAR, MAR, and MNAR

The usual mechanism definitions impose restrictions on $\pi_r(y)=P(R=r\mid Y=y)$ for every pattern $r$ (Rubin, 1976).

- **Missing completely at random (MCAR):** $R\perp Y$, or $\pi_r(y)=P(R=r)$ for every $r$.
- **Missing at random (MAR):** for each fixed $r$, $\pi_r(y)$ depends only on $y^{(r)}$. Equivalently, $\pi_r(y)=\pi_r(y^{(r)})$ almost surely.
- **Missing not at random (MNAR):** MAR fails; for some pattern, its probability depends on values missing under that pattern, even after conditioning on its observed coordinates.

MCAR is a special case of MAR. MAR does not mean that the missingness is unrelated to the data, or that respondents form a representative subsample. Moreover, the variables allowed to explain missingness change with the pattern.

For binary nonresponse, taking $r=(\mathbf1_{p-1},1)$ and omitting the pattern subscript, write $\pi(x,z)=P(R_Z=1\mid X=x,Z=z)$ and $\pi(x)=P(R_Z=1\mid X=x)$. MCAR makes $\pi(x,z)$ constant, while MAR gives

$$
\pi(x,z)=\pi(x),\qquad R_Z\perp Z\mid X.
$$

Under MNAR, response may still depend on $z$ at fixed $x$. Therefore, a respondent-only average generally does not estimate the population mean under MAR, although a correctly specified conditional regression can still be estimated from respondents.

These conditions refer to the underlying distribution, including values that are not recorded. An observed association between response and a measured covariate can be compatible with MAR. Conversely, a good fit to the observed values does not establish that response is unrelated to the missing outcomes after conditioning.

## 4. Three ways to model the joint distribution

### 4.1. Selection models

A selection model starts with the population distribution and then describes observation:

$$
f(y,R=r)=f(y)\pi_r(y).
$$

This formulation makes the response mechanism explicit. Under MNAR, one might model $\pi(x,z)$ using the possibly unobserved outcome. Specifying a functional form does not by itself establish identification of its parameters.

### 4.2. Pattern-mixture models

A pattern-mixture model reverses the factorization:

$$
f(y,R=r)=P(R=r) f(y\mid R=r).
$$

Within each stratum, the observed-coordinate distribution is estimable, but the conditional distribution of its missing coordinates requires an extrapolation restriction. Little (1993) develops this approach and restrictions connecting incomplete patterns to more informative ones. CCMV is one example, described in the detailed note.

Selection and pattern-mixture factorizations describe the same joint law when their components agree. Their practical difference is where the analyst places restrictions; the factorization itself is not an MAR or MNAR assumption.

### 4.3. Shared-parameter models

A shared-parameter model introduces an unobserved variable $B$ and assumes $Y\perp R\mid B$:

$$
f(y,R=r)=\int f(y\mid b)P(R=r\mid B=b)f(b)\,\mathrm db,
$$

where $f(b)$ is the density of $B$. Dependence between outcomes and missingness is transmitted through $B$. With fully observed covariates, all terms can instead be conditional on $X$. Shared latent trajectories or random effects are useful in longitudinal dropout models; Wu and Carroll (1988) provide an early example. Conditional independence given an unobserved $B$ does not imply MAR given the observed data, and the latent model still needs an identification argument.

## 5. Estimation under binary nonresponse MAR

Consider $\mu=E(Z)$ and assume independent sampling, MAR, and response positivity:

$$
\pi(X)=P(R_Z=1\mid X)>0\quad\text{almost surely}.
$$

Positivity ensures that the covariate values represented in the population have respondents. For stable estimation and standard variance theory, response probabilities bounded away from zero and suitable moment conditions are common sufficient assumptions. Define

$$
m(x)=E(Z\mid X=x)=E(Z\mid X=x,R_Z=1).
$$

### 5.1. Weighting, regression, and their combination

Three basic estimators are

$$
\widehat\mu_{\mathrm{IPW}}
=\frac1n\sum_{i=1}^n\frac{R_{Z,i}Z_i}{\widehat\pi(X_i)},
\qquad
\widehat\mu_{\mathrm{OR}}
=\frac1n\sum_{i=1}^n\widehat m(X_i),
$$

and

$$
\widehat\mu_{\mathrm{DR}}
=\frac1n\sum_{i=1}^n
\left[
\widehat m(X_i)
+\frac{R_{Z,i}}{\widehat\pi(X_i)}\{Z_i-\widehat m(X_i)\}
\right].
$$

Terms multiplied by $R_{Z,i}$ are evaluated only for respondents. IPW reconstructs the population through response weights; outcome regression averages predictions over everyone's covariates. The doubly robust estimator adds a weighted residual correction (Bang and Robins, 2005).

The mean is a convenient illustration, rather than the only target. Population moments and parameters defined by estimating equations can be approached through analogous weighted and augmented equations, with the nuisance regressions chosen for the target. Imputation offers a different interface: the same completed datasets can support several subsequent analyses.

Under appropriate regularity conditions, IPW is consistent when $\widehat\pi$ consistently estimates $\pi$, and outcome regression is consistent when $\widehat m$ consistently estimates $m$. The combined estimator is consistent when either nuisance limit is correct. For limiting functions $\pi^*>0$ and $m^*$, its population bias is

$$
E\!\left[
\left\{1-\frac{\pi(X)}{\pi^*(X)}\right\}
\{m^*(X)-m(X)\}
\right],
$$

which vanishes if either component is correct. This robustness still assumes MAR and positivity.

**Consistency and valid confidence intervals are separate claims.** With cross-fitting, both nuisance estimators consistent, suitable moments, and adequate positivity, a standard sufficient rate condition for the usual efficient influence-function expansion is

$$
\|\widehat\pi-\pi\|_2\,\|\widehat m-m\|_2=o_p(n^{-1/2}),
$$

where the norms are under the distribution of $X$. The resulting influence function is

$$
m(X)-\mu+\frac{R_Z}{\pi(X)}\{Z-m(X)\}.
$$

This illustrates the orthogonal-score framework of Chernozhukov et al. (2018). When one working model remains misspecified, consistency alone does not justify estimating variance from this influence function without adjustment; inference must account for the actual nuisance estimation procedure.

### 5.2. Likelihood and multiple imputation

Let $\theta$ parameterize the complete-data model $f_\theta$, and let $\psi$ parameterize the missingness probabilities. The observed likelihood is

$$
L(\theta,\psi)
=\prod_{r\in\mathcal R}\prod_{i:R_i=r}
\int_{\mathbb R^{p-|r|}} f_\theta(Y_i^{(r)},v)
P_\psi\{R=r\mid Y^{(r)}=Y_i^{(r)},Y^{(-r)}=v\}\,\mathrm dv.
$$

Under MAR, the mechanism factors out of each integral. If $\theta$ and $\psi$ are distinct, likelihood inference for $\theta$ can use

$$
\prod_{r\in\mathcal R}\prod_{i:R_i=r}
f_\theta\{Y_i^{(r)}\}.
$$

Independent priors provide the analogous Bayesian separation (Rubin, 1976). Ignoring the mechanism and identifying the target are different issues: the chosen model, observed patterns, and support must still identify the parameter of interest. [[multiple-imputation|Multiple Imputation]] explains how posterior-predictive draws produce completed datasets under these conditions.

## 6. What changes under MNAR?

In binary nonresponse, observed data identify $\pi(x)=P(R_Z=1\mid X=x)$ and the respondent distribution $f(z\mid x,R_Z=1)$. They do not generally identify $f(z\mid x,R_Z=0)$. For $0<\pi(x,z)<1$, define the **nonresponse odds** by

$$
\operatorname{Odds}(x,z)=\frac{1-\pi(x,z)}{\pi(x,z)}.
$$

Bayes' rule gives

$$
f(z\mid x,R_Z=0)
=
\frac{f(z\mid x,R_Z=1)\operatorname{Odds}(x,z)}
{E\{\operatorname{Odds}(x,Z)\mid X=x,R_Z=1\}}.
$$

Thus, assumptions about the nonresponse odds determine how the missing-outcome distribution differs from the respondent distribution.

Under MAR, $\pi(x,z)=\pi(x)$, so $\operatorname{Odds}(x,z)$ does not depend on $z$. The odds in the numerator and denominator cancel, giving

$$
f(z\mid x,R_Z=0)=f(z\mid x,R_Z=1)=f(z\mid x).
$$

The identity therefore becomes trivial under MAR: it simply restates the equality of the conditional outcome distributions implied by MAR.

Identification under MNAR needs additional structure: an identifiable response model, suitable auxiliary information, restrictions on outcome distributions, or externally specified sensitivity parameters. Morikawa and Kim (2021) study semiparametric optimal estimation under a specified response mechanism and identification conditions. Miao and Tchetgen Tchetgen (2016) use a shadow variable: an observed variable associated with the outcome but conditionally independent of response given that outcome and other covariates. Their estimation results require the corresponding identification assumptions.

Sensitivity analysis instead varies restrictions that the observed data cannot determine and reports how conclusions change. A fitted likelihood or a narrow interval alone does not remove this dependence on assumptions.

## 7. Where the main difficulties lie

The following is a guide to the scope of existing results, rather than a ranking that applies to every problem.

| Pattern structure | MAR | MNAR |
| --- | --- | --- |
| **Monotone, including binary nonresponse** | A substantial theory covers weighting, regression, likelihood, imputation, and doubly robust estimation. Sequential extensions handle dropout (Bang and Robins, 2005). | Identification and efficient estimation are increasingly well understood under specified restrictions; examples include response-model methods and shadow-variable methods (Morikawa and Kim, 2021; Miao and Tchetgen Tchetgen, 2016). MNAR alone is insufficient. |
| **Nonmonotone** | Likelihood and semiparametric results exist. General mechanism modeling, efficient estimation, and broadly applicable nonparametric guarantees are less straightforward than in binary nonresponse. Examples include Neumann-series estimation and IPW for general MAR patterns (Chen, 2009; Sun and Tchetgen Tchetgen, 2018). | Identification is particularly demanding because several unobserved coordinates and patterns must be connected. Results exist under CCMV/pattern-graph restrictions, no self-censoring, and self-censoring with completeness (Chen, 2022; Malinsky et al., 2022; Li et al., 2023). |

These mechanisms and their relationships are developed in [[missing-data-mechanism|Missing Data Mechanism]]. In particular, CIM reduces to MAR in the **binary nonresponse setting used here**. This equivalence fails for general multistage monotone missingness; the detailed note gives a counterexample.

## References

- Bang, H., and Robins, J. M. (2005). Doubly robust estimation in missing data and causal inference models. *Biometrics*, **61**(4), 962–973. [https://doi.org/10.1111/j.1541-0420.2005.00377.x](https://doi.org/10.1111/j.1541-0420.2005.00377.x).
- Chen, H. Y. (2009). Estimation and inference based on Neumann series approximation to locally efficient score in missing data problems. *Scandinavian Journal of Statistics*, **36**(4), 713–734. [https://doi.org/10.1111/j.1467-9469.2009.00646.x](https://doi.org/10.1111/j.1467-9469.2009.00646.x).
- Chen, Y.-C. (2022). Pattern graphs: A graphical approach to nonmonotone missing data. *The Annals of Statistics*, **50**(1), 129–146. [https://doi.org/10.1214/21-AOS2094](https://doi.org/10.1214/21-AOS2094).
- Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W., and Robins, J. (2018). Double/debiased machine learning for treatment and structural parameters. *The Econometrics Journal*, **21**(1), C1–C68. [https://doi.org/10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097).
- Li, Y., Miao, W., Shpitser, I., and Tchetgen Tchetgen, E. J. (2023). A self-censoring model for multivariate nonignorable nonmonotone missing data. *Biometrics*, **79**(4), 3203–3214. [https://doi.org/10.1111/biom.13916](https://doi.org/10.1111/biom.13916).
- Little, R. J. A. (1993). Pattern-mixture models for multivariate incomplete data. *Journal of the American Statistical Association*, **88**(421), 125–134. [https://doi.org/10.1080/01621459.1993.10594302](https://doi.org/10.1080/01621459.1993.10594302).
- Malinsky, D., Shpitser, I., and Tchetgen Tchetgen, E. J. (2022). Semiparametric inference for nonmonotone missing-not-at-random data: The no self-censoring model. *Journal of the American Statistical Association*, **117**(539), 1415–1423. [https://doi.org/10.1080/01621459.2020.1862669](https://doi.org/10.1080/01621459.2020.1862669). See also the [corrected manuscript](https://arxiv.org/abs/1909.01848).
- Miao, W., and Tchetgen Tchetgen, E. J. (2016). On varieties of doubly robust estimators under missingness not at random with a shadow variable. *Biometrika*, **103**(2), 475–482. [https://doi.org/10.1093/biomet/asw016](https://doi.org/10.1093/biomet/asw016).
- Morikawa, K., and Kim, J. K. (2021). Semiparametric optimal estimation with nonignorable nonresponse data. *The Annals of Statistics*, **49**(5), 2991–3014. [https://doi.org/10.1214/21-AOS2070](https://doi.org/10.1214/21-AOS2070).
- Rubin, D. B. (1976). Inference and missing data. *Biometrika*, **63**(3), 581–592. [https://doi.org/10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581).
- Sun, B., and Tchetgen Tchetgen, E. J. (2018). On inverse probability weighting for nonmonotone missing at random data. *Journal of the American Statistical Association*, **113**(521), 369–379. [https://doi.org/10.1080/01621459.2016.1256814](https://doi.org/10.1080/01621459.2016.1256814).
- Wu, M. C., and Carroll, R. J. (1988). Estimation and comparison of changes in the presence of informative right censoring by modeling the censoring process. *Biometrics*, **44**(1), 175–188. [https://doi.org/10.2307/2531905](https://doi.org/10.2307/2531905).

## Related Notes

- [[missing-data-mechanism|Missing Data Mechanism]]
- [[multiple-imputation|Multiple Imputation]]
