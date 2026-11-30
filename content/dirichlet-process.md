---
title: "The Dirichlet Process: A Study Note"
description: "Definitions, posterior updating, stick-breaking, clustering, and the connection between Dirichlet process mixtures and multiple imputation."
tags:
  - bayesian-nonparametrics
  - dirichlet-process
  - mixture-models
---

## 0. Why I am writing this note

I am not a Bayesian statistician, and I am not very familiar with Dirichlet processes. I am writing this note to organize what I have learned while studying them. My aim is to understand the definition and work through the basic calculations, especially those needed to read about Dirichlet process mixtures and their use in multiple imputation.

## 1. What is random?

Let $\Theta$ be a Borel subset of a Euclidean space. A Dirichlet process (DP) is a probability distribution over probability measures on $\Theta$. Writing

$$
G\sim\operatorname{DP}(a,G_0)
$$

means that $G$ is a random probability measure. Here $G_0$ is a probability measure on $\Theta$, called the **base distribution**, and $a>0$ is the **concentration parameter**. For a measurable set $A\subseteq\Theta$, the mass $G(A)$ is a random number in $[0,1]$. The process is indexed by measurable sets; there is no time index in this definition.

Some references instead write $\operatorname{DP}(\alpha)$ for the finite base measure $\alpha=aG_0$. Thus $\alpha(\Theta)=a$. Throughout this note, $a$ and $G_0$ are fixed; if hyperpriors are introduced, the formulas are conditional on their values.

## 2. Definition through finite partitions

Recall that a Dirichlet random vector satisfies

$$
(W_1,\ldots,W_J)\sim\operatorname{Dir}(\eta_1,\ldots,\eta_J),
\qquad W_j\geq0,\quad \sum_{j=1}^J W_j=1.
$$

For positive $\eta_j$, its density on the simplex is

$$
p(w_1,\ldots,w_J)
=\frac{\Gamma(\eta_+)}{\prod_{j=1}^J\Gamma(\eta_j)}
\prod_{j=1}^Jw_j^{\eta_j-1},
\qquad \eta_+=\sum_{j=1}^J\eta_j.
$$

The DP requires that, for **every finite measurable partition** $(A_1,\ldots,A_J)$ of $\Theta$,

$$
\boxed{
\{G(A_1),\ldots,G(A_J)\}
\sim\operatorname{Dir}\{aG_0(A_1),\ldots,aG_0(A_J)\}.
}
$$

If $G_0(A_j)=0$, interpret the corresponding coordinate as $G(A_j)=0$ almost surely. Merging partition cells adds their Dirichlet parameters, so the finite-partition specifications agree under coarsening (Ferguson, 1973, Section 3).

Applying this definition to $(A,A^c)$ gives

$$
G(A)\sim\operatorname{Beta}\{aG_0(A),a[1-G_0(A)]\},
$$

with degenerate interpretations at $G_0(A)=0$ or $1$. Consequently,

$$
E\{G(A)\}=G_0(A),\qquad
\operatorname{Var}\{G(A)\}
=\frac{G_0(A)\{1-G_0(A)\}}{a+1}.
$$

For any two measurable sets,

$$
\operatorname{Cov}\{G(A),G(B)\}
=\frac{G_0(A\cap B)-G_0(A)G_0(B)}{a+1}.
$$

Thus $G_0$ determines the prior mean masses, while $a$ controls their variability. For any fixed partition, larger $a$ makes its random masses concentrate more tightly around the corresponding $G_0$ masses.

## 3. Stick-breaking and discreteness

Sethuraman (1994) gives a constructive representation. Independently generate

$$
V_k\overset{\mathrm{iid}}{\sim}\operatorname{Beta}(1,a),\qquad
\theta_k^\star\overset{\mathrm{iid}}{\sim}G_0,
\qquad k=1,2,\ldots,
$$

with the two sequences independent. Set

$$
w_k=V_k\prod_{\ell<k}(1-V_\ell),\qquad
G=\sum_{k=1}^{\infty}w_k\delta_{\theta_k^\star},
$$

where $\delta_\theta$ is the point mass at $\theta$. Then $G\sim\operatorname{DP}(a,G_0)$. Each $V_k$ takes a fraction of the mass left by the previous breaks. The weights occur in stick-breaking order; no ordering by magnitude is imposed.

The weights sum to one almost surely. To check this, define the remaining mass after $K$ breaks by

$$
\rho_K=\prod_{k=1}^K(1-V_k),\qquad
\sum_{k=1}^K w_k=1-\rho_K.
$$

Independence gives

$$
E(\rho_K)=\left(\frac{a}{a+1}\right)^K\longrightarrow0.
$$

Since $\rho_K$ decreases to a nonnegative limit, bounded convergence implies that the limit has expectation zero and hence is zero almost surely.

This representation also shows that **a DP draw is discrete almost surely**, even when $G_0$ has a density. A continuous prior mean can therefore be the expectation of random discrete distributions. If $G_0$ has atoms, some $\theta_k^\star$ can coincide; their weights are then combined.

## 4. Posterior updating for direct draws

Suppose we directly observe draws from $G$:

$$
\theta_i\mid G\overset{\mathrm{iid}}{\sim}G,
\qquad i=1,\ldots,n.
$$

Let $\theta_{1:n}=(\theta_1,\ldots,\theta_n)$. The conjugacy theorem gives

$$
\boxed{
G\mid\theta_{1:n}
\sim\operatorname{DP}(a+n,G_n),\qquad
G_n=\frac{aG_0+\sum_{i=1}^n\delta_{\theta_i}}{a+n}.
}
$$

For a finite partition, write $N_j=\sum_{i=1}^n\mathbb I(\theta_i\in A_j)$. Its posterior cell masses have distribution

$$
\{G(A_1),\ldots,G(A_J)\}\mid\theta_{1:n}
\sim\operatorname{Dir}\{aG_0(A_1)+N_1,\ldots,aG_0(A_J)+N_J\}.
$$

This is Dirichlet–multinomial updating applied consistently across partition refinements. The process-level statement is Ferguson's (1973, Theorem 1) conjugacy result. In particular,

$$
E(G\mid\theta_{1:n})
=\frac{a}{a+n}G_0+\frac{n}{a+n}\widehat G_n,
\qquad
\widehat G_n=\frac1n\sum_{i=1}^n\delta_{\theta_i}.
$$

The prior total mass $a$ acts as a weight relative to the sample size. The posterior mean is this weighted average, whereas a posterior draw remains a random probability measure.

## 5. Prediction and clustering

Integrating out $G$ gives the Blackwell–MacQueen (1973) predictive distribution:

$$
\theta_{n+1}\mid\theta_{1:n}
\sim
\frac{a}{a+n}G_0
+\frac1{a+n}\sum_{i=1}^n\delta_{\theta_i}.
$$

Indeed, for any measurable $A$, the predictive probability is $E\{G(A)\mid\theta_{1:n}\}$. The draws are conditionally independent given $G$ and exchangeable after $G$ is integrated out.

Assume now that $G_0$ is **nonatomic**, meaning $G_0(\{\theta\})=0$ for every $\theta$. If there are $K_n$ distinct values $\xi_1,\ldots,\xi_{K_n}$ with multiplicities $n_1,\ldots,n_{K_n}$, then

$$
\Pr(\theta_{n+1}=\xi_j\mid\theta_{1:n})=\frac{n_j}{a+n},
\qquad
\Pr(\theta_{n+1}\text{ is new}\mid\theta_{1:n})=\frac{a}{a+n}.
$$

These probabilities describe the **Chinese restaurant process** for the induced partition: existing groups receive weight proportional to their sizes, and a new group receives weight $a$. With an atomic $G_0$, a draw from the base distribution can repeat an existing value, so the second probability needs modification.

Let $I_i$ indicate that draw $i$ creates a new distinct value. Since $K_n=\sum_{i=1}^n I_i$,

$$
E(K_n)=\sum_{i=1}^n\frac{a}{a+i-1}
=a\log n+O(1)
$$

for fixed $a>0$ as $n\to\infty$ (Antoniak, 1974). This is a **prior predictive** expectation. In a fitted mixture model, posterior group counts also depend on the observation likelihood.

## 6. From a DP to a mixture density

To model continuous observations, place the DP on the distribution of component parameters. Given a kernel density $k(y\mid\theta)$, use

$$
G\sim\operatorname{DP}(a,G_0),\qquad
\theta_i\mid G\overset{\mathrm{iid}}{\sim}G,\qquad
Y_i\mid\theta_i\sim k(\,\cdot\mid\theta_i),
$$

with observations conditionally independent given their parameters. Integrating out $\theta_i$ gives

$$
f_G(y)=\int k(y\mid\theta)\,\mathrm dG(\theta)
=\sum_{k=1}^{\infty}w_k k(y\mid\theta_k^\star).
$$

For Gaussian kernels, $\theta=(\mu,\Sigma)$ and

$$
f_G(y)=\sum_{k=1}^{\infty}w_k
\varphi_p(y;\mu_k,\Sigma_k),
\qquad \Sigma_k\text{ positive definite}.
$$

Here $G$ is discrete on the **component-parameter space**, while $f_G$ is a density on the **observation space**. In fact, Tonelli's theorem gives

$$
\int f_G(y)\,\mathrm d y
=\sum_{k=1}^{\infty}w_k\int k(y\mid\theta_k^\star)\,\mathrm d y
=1.
$$

Thus the observation distribution is absolutely continuous. Continuity or smoothness of the infinite-mixture density requires additional conditions; the existence of a density alone does not establish them. Gaussian DP mixtures are developed by Escobar and West (1995).

The conjugate update in Section 4 applies **conditional on the latent parameters**:

$$
G\mid\theta_{1:n},Y_{1:n}
\sim\operatorname{DP}\!\left(
a+n,\frac{aG_0+\sum_{i=1}^n\delta_{\theta_i}}{a+n}
\right).
$$

Given only $Y_{1:n}$, the posterior averages these DP laws over $\theta_{1:n}\mid Y_{1:n}$ and generally is not a single DP (Antoniak, 1974). This distinction is essential when moving from direct distribution estimation to a mixture model. Conjugacy between $G_0$ and the kernel is a separate computational choice.

## 7. A finite approximation

A common computational approximation retains $K$ atoms and assigns the remaining mass to the last one:

$$
V_1,\ldots,V_{K-1}\overset{\mathrm{iid}}{\sim}\operatorname{Beta}(1,a),
\qquad V_K=1,
$$

$$
w_k^{(K)}=V_k\prod_{\ell<k}(1-V_\ell)\quad(k<K),
\qquad
w_K^{(K)}=\prod_{\ell<K}(1-V_\ell),
$$

$$
G^{(K)}=\sum_{k=1}^K w_k^{(K)}\delta_{\theta_k^\star}.
$$

The final weight is $\rho_{K-1}$ from the infinite construction and has prior expectation $(a/(a+1))^{K-1}$. It includes all remaining mass, so the finite weights sum to one. This is a truncated approximation to the DP (Ishwaran and James, 2001, Section 3.2).

The prior residual calculation describes the approximation before observing data. In an application, the posterior mass assigned to the terminal component and the stability of the target quantities as $K$ increases help assess whether the truncation is adequate. Here $K$ is a computational limit; $K_n$ in Section 5 counts occupied latent values in a sample.

## 8. Connection to multiple imputation

For a Gaussian DP mixture, $G$ supplies a flexible joint model $f_G$ for $Y\in\mathbb R^p$ (Daniels, Linero, and Roy, 2024, Section 6.3.2). Use the individual-level observation pattern

$$
R\in\mathcal R\subseteq\{0,1\}^p,\qquad
O_i=(R_i,Y_i^{(R_i)}),\qquad
\mathcal O_n=\{O_i:i=1,\ldots,n\}.
$$

Here $R_i$ is the $p$-dimensional pattern for individual $i$. For each fixed $r\in\mathcal R$, $r_j=1$ marks an observed coordinate; $Y_i^{(r)}$ collects these coordinates and $Y_i^{(-r)}$ collects those with $r_j=0$.

Under the MAR and ignorability assumptions in [[multiple-imputation|Multiple imputation]], a posterior-predictive imputation first draws

$$
G^{[m]}\sim\Pi(\,\cdot\mid\mathcal O_n).
$$

For each fixed $r\in\mathcal R$, it then generates

$$
Y_i^{(-r)[m]}
\sim f_{G^{[m]}}\{\,\cdot\mid Y_i^{(r)}\},
\qquad i\text{ such that }R_i=r.
$$

The same $G^{[m]}$ is shared by all observations in completed dataset $m$. For a fixed mixture draw, the conditional probability of selecting component $k$ given observed coordinates $x$ is

$$
\frac{w_k\varphi_k^{(r)}(x)}
{\sum_{\ell=1}^{\infty}w_\ell\varphi_\ell^{(r)}(x)},
$$

where $\varphi_k^{(r)}$ is component $k$'s marginal density on the coordinates selected by $r$. After selecting a component, sample its missing coordinates from the conditional Gaussian distribution. Both the uncertainty in $G$ and the conditional randomness of the missing values enter the completed datasets. The conditions for pooling the resulting analyses are discussed in [[rubins-rules-justification|Justification of Rubin's Rules]].

## References

- Antoniak, C. E. (1974). Mixtures of Dirichlet processes with applications to Bayesian nonparametric problems. *The Annals of Statistics*, **2**(6), 1152–1174. [https://doi.org/10.1214/aos/1176342871](https://doi.org/10.1214/aos/1176342871).
- Blackwell, D., and MacQueen, J. B. (1973). Ferguson distributions via Pólya urn schemes. *The Annals of Statistics*, **1**(2), 353–355. [https://doi.org/10.1214/aos/1176342372](https://doi.org/10.1214/aos/1176342372).
- Daniels, M. J., Linero, A., and Roy, J. (2024). *Bayesian Nonparametrics for Causal Inference and Missing Data*. Chapman & Hall/CRC. Chapter 6, especially Section 6.3.2. [https://doi.org/10.1201/9780429324222](https://doi.org/10.1201/9780429324222).
- Escobar, M. D., and West, M. (1995). Bayesian density estimation and inference using mixtures. *Journal of the American Statistical Association*, **90**(430), 577–588. [https://doi.org/10.1080/01621459.1995.10476550](https://doi.org/10.1080/01621459.1995.10476550).
- Ferguson, T. S. (1973). A Bayesian analysis of some nonparametric problems. *The Annals of Statistics*, **1**(2), 209–230. [https://doi.org/10.1214/aos/1176342360](https://doi.org/10.1214/aos/1176342360).
- Ishwaran, H., and James, L. F. (2001). Gibbs sampling methods for stick-breaking priors. *Journal of the American Statistical Association*, **96**(453), 161–173. [https://doi.org/10.1198/016214501750332758](https://doi.org/10.1198/016214501750332758).
- Sethuraman, J. (1994). A constructive definition of Dirichlet priors. *Statistica Sinica*, **4**(2), 639–650. [Journal page](https://www3.stat.sinica.edu.tw/statistica/j4n2/j4n216/j4n216.htm).

## Related Notes

- [[multiple-imputation|Multiple imputation]]
- [[rubins-rules-justification|Justification of Rubin's Rules]]
