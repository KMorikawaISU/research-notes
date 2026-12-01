---
title: Missing Data Mechanism
description: MAR, completion-invariant missingness, CCMV, pattern-mixture restrictions, and self-censoring models, with their assumptions and relationships.
tags:
  - missing-data
  - statistical-theory
---

## 0. Scope

This note compares assumptions used to analyze incomplete multivariate data. The introductory page, [[missing-data-analysis|Missing Data Analysis]], concentrates on binary nonresponse. Here the pattern set may be nonmonotone.

There are two separate questions: **which joint laws satisfy an assumption**, and **which complete-data quantities the observed data identify under that assumption**. Two mechanisms can generate the same observed distribution without being the same mechanism. The intersections below concern the original joint law of $(Y,R)$.

## 1. Notation

As in [[multiple-imputation|Multiple Imputation]], let

$$
Y=(Y_1,\ldots,Y_p),\qquad
R\in\mathcal R\subseteq\{0,1\}^p,\qquad
O_i=(R_i,Y_i^{(R_i)}).
$$

The components $Y^{(r)}$ and $Y^{(-r)}$ are observed and missing under the fixed pattern $r$. The symbol $-r$ labels complementary coordinates. Write $\mathbf1$ for the complete-case pattern. For each pattern $r$, define

$$
\begin{aligned}
\pi_r(y)&=P(R=r\mid Y=y),\\
\pi_r(y^{(r)})&=P\{R=r\mid Y^{(r)}=y^{(r)}\}.
\end{aligned}
$$

The same symbol $\pi_r$ denotes two generally different conditional probabilities: $\pi_r(y)$ conditions on all variables, whereas $\pi_r(y^{(r)})$ conditions only on the coordinates observed under $r$. The argument indicates which conditioning variables are used. The marginal pattern probability is written directly as $P(R=r)$. In particular,

$$
\pi_r(Y^{(r)})=E\{\pi_r(Y)\mid Y^{(r)}\}.
$$

Use $f$ for densities, with the arguments specifying the variables. In particular, $f(y^{(r)})$ is the marginal density of $Y^{(r)}$ in the full population, and

$$
f(y^{(r)},R=r)=f(y^{(r)})\pi_r(y^{(r)}).
$$

The left side is observed; its two factors need not be separately identified. In particular, $\pi_r(y^{(r)})$ is not automatically an estimable propensity score. The population marginal $f(y^{(r)})$ generally differs from the within-pattern density $f(y^{(r)}\mid R=r)$.

All equalities hold almost surely on the relevant support. Densities may also be probability mass functions. Additional positivity conditions are stated where used. Fully observed covariates are addressed in Section 7.

## 2. MCAR, MAR, and MNAR

The patternwise definitions are

$$
\begin{array}{ll}
\mathrm{MCAR}:&\pi_r(Y)=P(R=r)\quad\text{for every }r,\\[2pt]
\mathrm{MAR}:&\pi_r(Y)=\pi_r(Y^{(r)})\quad\text{for every }r.
\end{array}
$$

MNAR means that MAR fails. Thus $\mathrm{MCAR}\subseteq\mathrm{MAR}$, whereas MNAR is the complement of MAR within the chosen class of joint laws.

For a fixed pattern, MAR is equivalent to

$$
f\{y^{(-r)}\mid y^{(r)},R=r\}
=f\{y^{(-r)}\mid y^{(r)}\},
$$

where the conditional laws are defined. The comparison is with the **full-population conditional distribution**. This differs from the complete-case comparison used by CCMV below.

For likelihood inference, MAR is combined with parameter distinctness; Bayesian omission of the mechanism also uses a suitable prior factorization. These conditions concern ignorability, while identification is a separate requirement (Rubin, 1976).

## 3. Completion-invariant missingness

**CIM** imposes the single normalization identity

$$
\boxed{\sum_{r\in\mathcal R}\pi_r(Y^{(r)})=1.}
$$

Retain the observed entries and draw the missing entries from the conditional distribution under the true $f$. The resulting completed-data density is

$$
\sum_{r\in\mathcal R}
f(y^{(r)},R=r)\,
f(y^{(-r)}\mid y^{(r)})
=f(y)\sum_{r\in\mathcal R}\pi_r(y^{(r)}).
$$

Hence CIM holds exactly when this density equals $f(y)$. It preserves the distribution after pooling patterns; it need not give the true missing-value distribution within each pattern.

MAR implies CIM by summation. Under CIM, the joint density

$$
f(y)\pi_r(y^{(r)})
$$

defines a MAR counterpart with the same observed-data distribution and the same complete-data marginal. This supports inference for identified functionals of $f$; it does not assert that the actual mechanism $\pi_r(Y)$ is MAR or that its likelihood factorizes ignorably (Morikawa, Kano, and Sugasawa, 2026, Theorem 1).

### 3.1. Binary nonresponse versus general monotone missingness

If $\mathcal R=\{\mathbf1,r_0\}$, then

$$
\boxed{\mathrm{CIM}=\mathrm{MAR}.}
$$

This includes the introductory note's binary nonresponse setting. **Monotonicity alone is insufficient:** with three nested patterns $\{111,110,100\}$, CIM can hold under MNAR. See Appendix A.1 and A.4 and Morikawa, Kano, and Sugasawa (2026, Proposition 1).

## 4. Complete-case missing value restriction

The **CCMV** restriction is

$$
\boxed{
f\{y^{(-r)}\mid y^{(r)},R=r\}
=f\{y^{(-r)}\mid y^{(r)},R=\mathbf1\},
\quad r\ne\mathbf1.
}
$$

It borrows the distribution of the missing coordinates from complete cases with the same observed coordinates. It is a pattern-mixture identifying restriction (Little, 1993).

Under complete-case positivity, Bayes' formula gives the equivalent selection-odds restriction

$$
\boxed{\frac{\pi_r(y)}{\pi_{\mathbf1}(y)}=\operatorname{Odds}_r(y^{(r)}).}
$$

Consequently,

$$
\begin{aligned}
\pi_{\mathbf1}(y)
&=\left\{1+\sum_{r\ne\mathbf1}\operatorname{Odds}_r(y^{(r)})\right\}^{-1},\\
\pi_r(y)&=\operatorname{Odds}_r(y^{(r)})\pi_{\mathbf1}(y).
\end{aligned}
$$

The denominator can involve coordinates missing under $r$. Thus CCMV permits MNAR, although it also includes MCAR laws. It is neither synonymous with MAR nor disjoint from it.

### 4.1. Intersections with MAR and CIM

For a finite pattern set containing $\mathbf1$, assume

$$
\pi_{\mathbf1}(Y)>0\quad\text{almost surely}.
$$

Then the definitions imply

$$
\boxed{
\mathrm{CCMV}\cap\mathrm{CIM}
=\mathrm{CCMV}\cap\mathrm{MAR}.
}
$$

Appendix A.2 proves this directly. No Cartesian-product support assumption is needed for this equality.

To identify this intersection with MCAR, additional conditions are needed. One useful **bivariate** result assumes $Y=(Y_1,Y_2)$ and

$$
\pi_{11}(Y)>0,\qquad
P(R=00)>0,\qquad
P_{Y_1,Y_2}\sim P_{Y_1}\otimes P_{Y_2},
$$

where $\sim$ means mutual absolute continuity. Within this class,

$$
\boxed{
\mathrm{CCMV}\cap\mathrm{CIM}
=\mathrm{CCMV}\cap\mathrm{MAR}
=\mathrm{MCAR}.
}
$$

The support condition excludes deterministic or disconnected common information between the coordinates; it does **not** require independence. For densities, positivity almost everywhere on the product of the marginal supports is a familiar sufficient condition. Appendix A.3 gives the proof and an alternative without pattern $00$.

The conclusion is not a dimension-free identity: even with positive probabilities for all patterns and full product support, the intersection can contain non-MCAR laws when $p\ge3$ (Appendix A.5).

## 5. Pattern-mixture restrictions (PMR) and selection odds

Here **PMR** denotes the family of graph-based **pattern-mixture restrictions**, allowing nonregular graphs as well as regular ones. For each incomplete pattern $r$, choose a nonempty parent set $\operatorname{pa}(r)\subseteq\mathcal R\setminus\{r\}$. PMR is

$$
\boxed{
f\{y^{(-r)}\mid y^{(r)},R=r\}
=f\{y^{(-r)}\mid y^{(r)},R\in\operatorname{pa}(r)\}.
}
$$

The right side pools the parent patterns; it does not require equality with each parent separately. Under positivity $f(y^{(r)},R=r)>0$ on $\operatorname{supp}(Y^{(r)})$ for every $r$, PMR is equivalent to the selection-odds restriction

$$
\begin{aligned}
\frac{\pi_r(y)}{\sum_{s\in\operatorname{pa}(r)}\pi_s(y)}
&=\operatorname{Odds}_r(y^{(r)})\\
&=\frac{\pi_r(y^{(r)})}
{P\{R\in\operatorname{pa}(r)\mid Y^{(r)}=y^{(r)}\}},
\qquad r\ne\mathbf 1.
\end{aligned}
$$

Two choices recover familiar assumptions:

| Parent set for each incomplete pattern | Restriction |
| --- | --- |
| $\operatorname{pa}(r)=\{\mathbf 1\}$ | CCMV |
| $\operatorname{pa}(r)=\mathcal R\setminus\{r\}$ | MAR |

For the second choice, the selection odds reduce to

$$
\frac{\pi_r(y)}{1-\pi_r(y)}=\operatorname{Odds}_r(y^{(r)}),
$$

which is equivalent to MAR. Chen (2022, Section 4, "MAR and conditional independence") explicitly gives this nonregular graph representation. Thus

$$
\boxed{\mathrm{MAR}\subseteq\mathrm{PMR},\qquad
\mathrm{CCMV}\subseteq\mathrm{PMR}.}
$$

A **regular graph** additionally has $\mathbf 1$ as its unique source, and every edge $s\to r$ satisfies $s_j\ge r_j$ for all $j$, with at least one strict inequality. For a fixed regular graph, Chen proves nonparametric identification and develops weighted, regression-based, and multiply robust estimators. With general graphs, identification must be checked separately.

## 6. No self-censoring and self-censoring

Here $Y_{-j}$ and $R_{-j}$ omit coordinate $j$; these subscripts differ from the pattern label $Y^{(-r)}$. The conditions below apply to each potentially missing variable.

### 6.1. No self-censoring

The **no self-censoring (NSC)**, or **itemwise conditionally independent nonresponse (ICIN)**, restriction is

$$
\boxed{R_j\perp Y_j\mid(Y_{-j},R_{-j}),\qquad j=1,\ldots,p.}
$$

The response indicator cannot depend on its own value after conditioning on the other values and response indicators. Those other values can themselves be missing, so NSC need not be MAR.

Sadinle and Reiter (2017) study nonparametric identification under ICIN. Malinsky, Shpitser, and Tchetgen Tchetgen (2022) develop semiparametric inference under NSC. Their construction assumes that $\pi_{\mathbf1}(Y)$ is bounded away from zero and requires the relevant leave-one-out patterns: each variable must sometimes be the only missing variable. Full-support positivity $\pi_r(Y)>0$ for every pattern is a convenient stronger sufficient support condition.

NSC and CCMV are distinct models in general. Neither “no self-censoring” nor “conditionally independent” means that ordinary MAR analysis is automatically justified.

### 6.2. Self-censoring

The **self-censoring (SC)** model of Li et al. (2023) assumes

$$
\boxed{R_j\perp Y_{-j}\mid(Y_j,R_{-j}),\qquad j=1,\ldots,p.}
$$

It allows dependence on the variable's own value and on other response indicators, while excluding conditional dependence on the other values. This is weaker than the self-masking condition

$$
R_j\perp(Y_{-j},R_{-j})\mid Y_j.
$$

SC alone does not establish identification. Li et al. require the probabilities $\pi_r(y)$ to be uniformly bounded away from zero over all allowed patterns and the full support, an upward-closed pattern set

$$
r\in\mathcal R,\quad r\le s
\quad\Longrightarrow\quad s\in\mathcal R,
$$

and a complete-case **completeness** condition: for each $j$ and square-integrable $a$,

$$
\boxed{
E\{a(Y_j)\mid Y_{-j},R=\mathbf1\}=0
\quad\Longrightarrow\quad
a(Y_j)=0\ \text{a.s.}
}
$$

Completeness makes a conditional-expectation operator injective; it is stronger than requiring nonzero correlation. These support conditions need not hold for a general monotone-dropout pattern set.

For these NSC and SC semiparametric procedures, published double-robustness results retain a correctly specified odds-ratio component in addition to one of the baseline models. Their guarantees should not be replaced by an unqualified MAR-style “either propensity or regression is correct.”

SC and NSC are not logical complements. Both allow MCAR as a special case, and “censoring” here refers to item nonresponse, not survival-time right censoring.

## 7. Fully observed covariates and the nonresponse special case

If a vector $X$ is always observed, apply the relevant restrictions conditional on $X$. In this extension $Y$ denotes the potentially missing variables, and the observed row is $(X,R,Y^{(R)})$. For example,

$$
\begin{array}{ll}
\mathrm{NSC}:&R_j\perp Y_j\mid(X,Y_{-j},R_{-j}),\\[2pt]
\mathrm{SC}:&R_j\perp Y_{-j}\mid(X,Y_j,R_{-j}).
\end{array}
$$

The SC completeness condition is likewise imposed for almost every fixed $X=x$.

With only one potentially missing outcome $Z$ and response indicator $R_Z$, assume $0<P(R_Z=1\mid X)<1$ on the covariate strata under consideration. Then:

- MAR, CIM, and CCMV all reduce to $R_Z\perp Z\mid X$.
- NSC also reduces to this MAR condition.
- The SC conditional-independence statement is vacuous; it does not identify an MNAR outcome distribution.

These are direct specializations of the definitions. For multiple missing variables, none of these collapses should be assumed.

Likewise, applying the bivariate intersection result separately at each $X=x$ gives

$$
R\perp(Y_1,Y_2)\mid X.
$$

The response pattern may still depend on $X$. This is not unconditional MCAR for the full vector $(X,Y_1,Y_2)$.

## 8. Relationships to remember

![Relationships among CIM, MAR, MNAR, PMR, CCMV, and MCAR](assets/missingness_set_relationships.png)

*Bivariate setting with $\pi_r(Y)>0$ for all four patterns and $P_{Y_1,Y_2}\sim P_{Y_1}\otimes P_{Y_2}$. The orange dashed rectangle marks PMR, allowing nonregular graphs as in Section 5. It contains both MAR and CCMV and also overlaps CIM outside MAR. The CCMV/CIM intersection is MCAR. MNAR is the region outside MAR.*

| Relationship | Scope |
| --- | --- |
| $\mathrm{MCAR}\subseteq\mathrm{MAR}\subseteq\mathrm{CIM}$ | General pattern sets; strictness depends on the setting. |
| $\mathrm{CIM}=\mathrm{MAR}$ | Complete case plus exactly one incomplete pattern. |
| $\mathrm{CCMV}\cap\mathrm{CIM}=\mathrm{CCMV}\cap\mathrm{MAR}$ | Complete-case positivity. |
| The preceding intersection equals MCAR | Additional bivariate conditions in Section 4.1. |
| $\mathrm{MAR}\subseteq\mathrm{PMR}$ | General parent graphs are allowed; use $\operatorname{pa}(r)=\mathcal R\setminus\{r\}$. |
| $\mathrm{CCMV}\subseteq\mathrm{PMR}$ | Use the complete case as the sole parent of every incomplete pattern. |
| SC and NSC allow MNAR | Different itemwise restrictions, with their own identification conditions. |

CIM and the generalized PMR family have no general inclusion relationship; MAR is contained in both. These statements compare assumptions on joint laws; observed-data equivalence is a different question.

## Appendix A. Short derivations

### A.1. CIM and MAR for binary nonresponse

All equalities below hold almost surely. If $\mathcal R=\{\mathbf1,r_0\}$, then $Y^{(\mathbf1)}=Y$. Hence normalization and CIM give

$$
\begin{aligned}
\pi_{r_0}(Y)&=1-\pi_{\mathbf1}(Y)\\
&=\pi_{r_0}(Y^{(r_0)}),
\end{aligned}
$$

which is MAR. The converse follows by summing the MAR identities. The complete pattern is essential to this two-pattern argument.

### A.2. The intersection of CCMV and CIM

Assume $\pi_{\mathbf1}(Y)>0$. Under CCMV,

$$
\begin{aligned}
\pi_r(Y)
&=\operatorname{Odds}_r(Y^{(r)})\pi_{\mathbf1}(Y),\\
\pi_r(Y^{(r)})
&=\operatorname{Odds}_r(Y^{(r)})
E\{\pi_{\mathbf1}(Y)\mid Y^{(r)}\},
\qquad r\ne\mathbf1.
\end{aligned}
$$

CIM and normalization give

$$
\sum_{r\ne\mathbf1}
\{\pi_r(Y^{(r)})-\pi_r(Y)\}=0.
$$

Multiplying by $\pi_{\mathbf1}(Y)$, taking expectations, and conditioning each summand on $Y^{(r)}$ yield

$$
\begin{aligned}
0
&=\sum_{r\ne\mathbf1}E\left[
\pi_{\mathbf1}(Y)
\{\pi_r(Y^{(r)})-\pi_r(Y)\}
\right]\\
&=-\sum_{r\ne\mathbf1}E\left[
\operatorname{Odds}_r(Y^{(r)})
\operatorname{Var}\{\pi_{\mathbf1}(Y)\mid Y^{(r)}\}
\right].
\end{aligned}
$$

The expectations are finite because both products $\pi_{\mathbf1}(Y)\pi_r(Y^{(r)})$ and $\pi_{\mathbf1}(Y)\pi_r(Y)$ lie in $[0,1]$; no inverse-probability moment assumption is needed. Every nonnegative variance term must vanish. Wherever $\operatorname{Odds}_r(Y^{(r)})>0$, this gives $\pi_{\mathbf1}(Y)=E\{\pi_{\mathbf1}(Y)\mid Y^{(r)}\}$; where the odds are zero, both pattern probabilities are zero. Consequently,

$$
\pi_r(Y)=\pi_r(Y^{(r)}),
$$

so CCMV and CIM imply MAR. Since MAR implies CIM,

$$
\mathrm{CCMV}\cap\mathrm{CIM}
=\mathrm{CCMV}\cap\mathrm{MAR}.
$$

This is a direct derivation from the definitions, under complete-case positivity.

### A.3. When the bivariate intersection reduces to MCAR

Let $p=2$, allow patterns $11,10,01,00$, and assume

$$
\pi_{11}(Y)>0,\qquad P(R=00)>0,\qquad
P_{Y_1,Y_2}\sim P_{Y_1}\otimes P_{Y_2},
$$

where $\sim$ denotes mutual absolute continuity. Under CCMV and MAR, $\pi_{00}(Y)=P(R=00)>0$, while CCMV makes $\pi_{00}(Y)/\pi_{11}(Y)$ constant because pattern $00$ observes no variables. Therefore $\pi_{11}(Y)=P(R=11)$ is constant. Normalization becomes

$$
\pi_{10}(Y_1)+\pi_{01}(Y_2)=1-P(R=11)-P(R=00).
$$

Mutual absolute continuity transfers this identity to the product measure. Fubini's theorem then makes both functions constant. All pattern probabilities are constant, proving MCAR. Together with A.2,

$$
\mathrm{CCMV}\cap\mathrm{CIM}
=\mathrm{CCMV}\cap\mathrm{MAR}
=\mathrm{MCAR}
$$

within this class. The support assumption does not require independence. Alternatively, without pattern $00$, positivity of $\pi_{10}(Y)$ and $\pi_{01}(Y)$ makes $\pi_{11}(Y)$ measurable in each coordinate separately, giving the same conclusion. Conditional versions given always-observed $X$ yield $R\perp(Y_1,Y_2)\mid X$, not unconditional MCAR.

### A.4. Monotone missingness need not make CIM equivalent to MAR

Let $Y_1,Y_2,Y_3$ be independent and uniformly distributed on $[-1,1]$. For $\mathcal R=\{111,110,100\}$, define

$$
\begin{aligned}
\pi_{111}(Y)&=\frac13,\\
\pi_{110}(Y)&=\frac13+\frac{Y_3}{6},\\
\pi_{100}(Y)&=\frac13-\frac{Y_3}{6}.
\end{aligned}
$$

These probabilities are positive and sum to one. Since $E(Y_3\mid Y_1,Y_2)=E(Y_3\mid Y_1)=0$, we have $\pi_r(Y^{(r)})=1/3$ for every pattern, so CIM holds. However, $\pi_{110}(Y)$ depends on $Y_3$, which is missing under pattern $110$, so MAR fails. This is a concrete instance of the construction in Proposition 1 of Morikawa, Kano and Sugasawa (2026).

### A.5. The MCAR conclusion does not extend to arbitrary dimension

Again let $Y_1,Y_2,Y_3$ be independent and uniformly distributed on $[-1,1]$. Allow all eight patterns and set

$$
\begin{aligned}
\pi_{110}(Y)&=\frac18+\frac{Y_1}{16},\\
\pi_{100}(Y)&=\frac18-\frac{Y_1}{16},
\end{aligned}
$$

and $\pi_r(Y)=1/8$ for the other six patterns. All eight probabilities are positive and sum to one. Each depends only on observed coordinates, so MAR holds. Since $\pi_{111}(Y)=1/8$, every odds ratio $\pi_r(Y)/\pi_{111}(Y)$ also depends only on observed coordinates, proving CCMV. Yet the mechanism is not MCAR because $\pi_{110}(Y)$ varies with $Y_1$. The complete-data distribution has full product support.

## References

- Chen, Y.-C. (2022). Pattern graphs: A graphical approach to nonmonotone missing data. *The Annals of Statistics*, **50**(1), 129–146. [https://doi.org/10.1214/21-AOS2094](https://doi.org/10.1214/21-AOS2094). Section 2, especially Theorem 4 and Example 4; Section 4, "MAR and conditional independence."
- Li, Y., Miao, W., Shpitser, I., and Tchetgen Tchetgen, E. J. (2023). A self-censoring model for multivariate nonignorable nonmonotone missing data. *Biometrics*, **79**(4), 3203–3214. [https://doi.org/10.1111/biom.13916](https://doi.org/10.1111/biom.13916). Assumptions 1–2 and Theorem 2.
- Little, R. J. A. (1993). Pattern-mixture models for multivariate incomplete data. *Journal of the American Statistical Association*, **88**(421), 125–134. [https://doi.org/10.1080/01621459.1993.10594302](https://doi.org/10.1080/01621459.1993.10594302).
- Malinsky, D., Shpitser, I., and Tchetgen Tchetgen, E. J. (2022). Semiparametric inference for nonmonotone missing-not-at-random data: The no self-censoring model. *Journal of the American Statistical Association*, **117**(539), 1415–1423. [https://doi.org/10.1080/01621459.2020.1862669](https://doi.org/10.1080/01621459.2020.1862669). [Corrected author manuscript](https://arxiv.org/abs/1909.01848).
- Morikawa, K., Kano, Y., and Sugasawa, S. (2026). On ignorability beyond missing at random: Completion-invariant missingness for nonmonotone missing data. *arXiv preprint*, arXiv:2611.16278. [https://arxiv.org/abs/2611.16278](https://arxiv.org/abs/2611.16278). Section 2, Proposition 1, and Theorem 1.
- Rubin, D. B. (1976). Inference and missing data. *Biometrika*, **63**(3), 581–592. [https://doi.org/10.1093/biomet/63.3.581](https://doi.org/10.1093/biomet/63.3.581).
- Sadinle, M., and Reiter, J. P. (2017). Itemwise conditionally independent nonresponse modelling for incomplete multivariate data. *Biometrika*, **104**(1), 207–220. [https://doi.org/10.1093/biomet/asw063](https://doi.org/10.1093/biomet/asw063).

## Related Notes

- [[missing-data-analysis|Missing Data Analysis]]
- [[multiple-imputation|Multiple Imputation]]
