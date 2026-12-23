# Poisson statistics in the Quantum Sun model below the avalanche threshold

## 1. Statement

Use the model of [De Roeck and Hannani, §1.2](https://arxiv.org/pdf/2506.13511v2) and [Physics Commons PC-90672](https://github.com/OpenRSI-Foundation/physics-commons/issues/5276). The bath is a fixed self-adjoint matrix $H_B$ on $n_B\ge1$ spins, with simple eigenvalues and no pair of eigenvalues summing to zero, including repetitions. For $n>n_B$,
$$
 H_n=H_B+\sum_{i=n_B+1}^n(h_i Z_i+\alpha^{i-n_B}g_i X_1X_i),
$$
with identity extensions understood. Here $Z_i,X_i$ are Pauli matrices, and all fields $h_i$ and coefficients $g_i$ are independent uniforms on $[-1/2,1/2]$. Couple all sizes on this one infinite sequence. Set
$$
 s=1/\sqrt{12},\qquad w_n=s\sqrt{2\pi n}\,2^{-n}.
$$

**Theorem.** For every fixed $0<\alpha<1/\sqrt2$ and every such bath, the eigenvalues $E_j(H_n)$ satisfy, for nonnegative continuous compactly supported $\phi$,
$$
 \lim_{n\to\infty}\mathbb E\exp\left(-\sum_j\phi(E_j(H_n)/w_n)\right)
 =\exp\left(-\int_{\mathbb R} (1-e^{-\phi(x)})\,dx\right).
$$

In fact, for any fixed $0<p<1$ and any such $\phi$, the conditional Laplace functional converges almost surely to the same constant when the variables through site $\lfloor pn\rfloor$ are held fixed and the rest are averaged. The conditioning uses the natural common disorder sequence across sizes.

**Corollary.** For a fixed real energy $E$ the same conclusion holds with $E_j(H_n)-E$ in place of $E_j(H_n)$ if no two bath energies, allowing repetitions, sum to $2E$. Indeed use the shifted bath $H_B-EI$, which remains simple and satisfies the required no-pair condition. The scale $w_n$ is unchanged.

De Roeck and Hannani prove the zero-energy theorem for sufficiently small couplings. Their use of a cluster width to establish separation and of rank to analyze local statistics motivates the proof. [Qingyun Qian, #5564](https://github.com/OpenRSI-Foundation/physics-commons/issues/5564) presents a proof of tail localization throughout the open interval $0<\alpha<1/\sqrt2$. We use that submission's weighted resolvent estimate for a transport bound, with the argument included in [the separation lemma](separation.md). No quantitative level spacing estimate is assumed.

Our strategy is to remove a positive fraction of the last couplings **at a finite set of spectral endpoints**. This only requires a small relative perturbation at the endpoints. The remaining problem is about random signed sums shifted by the energies of an interacting system. The separation lemma shows that after discarding a vanishing fraction of those shifts, neither coincident nor opposite sign lists can contribute to the higher factorial sums.

## 2. Choice of sizes

Fix $p$ as in the conditional assertion. Put $L=\log 2$, $b=-2\log\alpha>L$. Choose $q>1$, $a$ and $c$ with
$$
 qL<a,\qquad qa<b,\qquad \max(p,L/b)<c,\qquad qc<L/a<1 .
$$
This is possible by taking $q$ sufficiently close to one and $a$ sufficiently close to $L$ from above.
Use the deterministic sequence of sizes of [separation.md](separation.md), with growth factor at most $q$. Given any large final size $n$, take $m$ the first size in that sequence at least $cn$. Write $t=n-m$ and $\rho_m=e^{-am}$. Then
$$
 cn\le m\le qcn,\qquad 2^n\alpha^{2m}\to0,\qquad
 w_n/\rho_m\to0,                                               \tag{1}
$$
where the last two limits hold exponentially fast. In particular $t$ is comparable to $n$.

The separation lemma concerns the spectrum of $H_m\oplus(-H_m)$. Its proof uses sorted transport on blocks, a bound for the perturbation on complex contours around typical levels and an estimate for analytic functions averaged over the radial part of all new couplings. Applied to the copy of $H_m$, it gives a set $\mathcal I_m$ of indices measurable with respect to the old variables, with
$$
 1-2^{-m}|\mathcal I_m|\longrightarrow0\quad\text{almost surely}.
$$
Write $e_i=E_i(H_m)$. Each retained $i$ has
$$
 |e_i-e_j|>\rho_m\quad(j\ne i),\qquad |e_i+e_j|>\rho_m\quad(\text{all }j).
                                                               \tag{2}
$$

## 3. Removing the last couplings at fixed endpoints

Write $\mathcal F_j$ for the sigma field of all variables through site $j$. For §§3–5 condition on $\mathcal F_m$, working on a full-probability event for the old spectrum along our sequence. Let
$$
 A=H_m+\sum_{l=m+1}^n h_l Z_l,\qquad H_n=A+V,\qquad
 a_{i,\sigma}=e_i+\sigma\cdot h,\quad \sigma\in\{-1,1\}^t ,
$$
where $h$ denotes the last $t$ fields. For any fixed real $x$ put $E=w_n x$ and $\eta=e^{-3n}$. With probability at least $1-2^{n+1}\eta$, every free level $a_{i,\sigma}$ has distance greater than $\eta$ from $E$, by integrating one fresh field.

In the eigenbasis of $A$ the perturbation connects signs that differ at exactly one spin. Since $t\ge2$ eventually, each such pair of sign vectors has two columns with determinant of absolute value two. Integrating those two fields gives
$$
 \mathbb E_h\!\left[\frac1{(|a_u-E|+\eta)(|a_v-E|+\eta)}\right]
 \le C\log^2(1+2/\eta)
$$
on every possible edge $uv$ of $V$. Here $u,v$ stand for full product labels. The estimate is uniform in the other fields, as the two detunings each range over an interval of length at most two when these fields vary. The entries of $V$ are independent of the fresh fields in this basis. Since the sum of squared moduli in each row is at most $C\alpha^{2m}$,
$$
 \mathbb E\sum_{u,v}\frac{|V_{uv}|^2}{(|a_u-E|+\eta)(|a_v-E|+\eta)}
 \le C n^2 2^n\alpha^{2m}=o(1).
$$
On the high-probability event above, four times the sum bounds the squared Hilbert–Schmidt norm of $|A-E|^{-1/2}V|A-E|^{-1/2}$. With probability tending to one this norm is less than one. Factoring out the positive half powers shows that $A+rV-E$ stays invertible throughout $0\le r\le1$. The number of levels below $E$ therefore agrees for $A$ and $H_n$.

The same applies simultaneously to any fixed finite list of endpoints. Consequently for nonnegative step tests supported on finitely many bounded intervals the two Laplace functionals differ by $o(1)$. It suffices to treat the free list for such tests. A squeeze by upper and lower step approximations of a continuous compactly supported test then proves the stated formula.

## 4. Two facts about the free list

First, its old energies satisfy the almost sure empirical convergence
$$
 2^{-m}\sum_i\delta_{e_i/(s\sqrt m)}\ \Longrightarrow\ N(0,1).
                                                               \tag{3}
$$
Indeed removing all interactions shifts each sorted level by at most the constant $\sum_{l>n_B}\alpha^{l-n_B}/2$. On this scale the bath shifts are negligible as well. The remaining empirical characteristic function is $\prod_{l=n_B+1}^m\cos(y h_l/(s\sqrt m))$. Expanding the logarithm at zero and using the strong law for $h_l^2$ gives $e^{-y^2/2}$.

Second, fix a positive integer $k$ and consider a $k\times t$ matrix $S$ of signs. Call it typical if the frequency of each column pattern differs from $2^{-k}$ by at most $t^{-1/4}$. Among all sign matrices the proportion failing this condition is at most $C_k\exp(-c_k\sqrt t)$ by the binomial tail bound. For typical matrices, the density of $Sh$ satisfies, uniformly in $z\in\mathbb R^k$ and the matrix,
$$
 p_S(z)=(s\sqrt{2\pi t})^{-k}
       \big(\exp(-\|z\|_2^2/(2s^2t))+o(1)\big).                \tag{4}
$$
To verify this, use the characteristic function of $Sh/(s\sqrt t)$,
$$
 \prod_{l=1}^t\operatorname{sinc}\!\left(\frac{y\cdot S_l}{2s\sqrt t}\right),
 \quad \operatorname{sinc}(u)=\sin(u)/u,\quad\operatorname{sinc}(0)=1,
$$
where $S_l$ are the columns. The covariance $SS^\top/t$ tends uniformly to the identity, so Taylor expansion gives uniform convergence on compact sets to $e^{-\|y\|_2^2/2}$. Up to $\|y\|_2\le c_k\sqrt t$ the absolute value is bounded by $e^{-c'_k\|y\|_2^2}$ by the small-argument bound for sinc. For the remaining region pick a basis of $k$ sign patterns, each occurring at least $c''_k t$ times. At least one of the corresponding arguments stays bounded away from zero there, so all but two copies of that factor give an exponentially small bound. Retain two copies in each basis direction for integration, bounding the other factors by one. Their product has integral $O_k(t^{k/2})$ by the invertible change of variables and integrability of squared sinc. Thus the convergence holds in $L^1$, proving (4) by Fourier inversion. At $k=1$ the same conclusion holds for every sign list since sinc is even.

In particular the density of each shift is bounded by $C/\sqrt t$. On any bounded interval of rescaled energies, omitting all $i\notin\mathcal I_m$ removes at most
$$
 C\,2^t w_n\,(2^m-|\mathcal I_m|)/\sqrt t=o(1)
$$
points in conditional expectation. It henceforth suffices to use the retained list.

## 5. Factorial sums

For a fixed step test put $f=1-e^{-\phi}$, supported in $[-K,K]$ and taking values in $[0,1]$. For each fixed $k$ sum the products $\prod_{l=1}^k f(a_{i_l,\sigma_l}/w_n)$ over ordered **distinct labels** in the retained list and take conditional expectation. We show that this tends to $(\int f)^k$. Rows of the sign matrix are the $\sigma_l$.

**Typical matrices.** Their rows are independent as vectors for large $t$, so indices may be chosen freely with repetitions. Conditional on the old variables, integrate the density (4) over the rescaled window. The displacement by $w_n x$ in the Gaussian factor for $|x_l|\le K$ changes that factor by $o(1)$ uniformly, since the rescaled Gaussian has bounded gradient. The total conditional contribution is
$$
 \left(\int f\right)^k
 \left[
   \sqrt{n/t}\ 2^{-m}\sum_{i\in\mathcal I_m}
                   \exp(-e_i^2/(2s^2t))
 \right]^k+o(1).
$$
Here the number of typical matrices is $(1-o(1))2^{kt}$ and $2^n w_n/(s\sqrt{2\pi t})=\sqrt{n/t}$. The bracket tends to one almost surely by (3), the discarded fraction bound and the Gaussian expectation $(1+m/t)^{-1/2}$. This calculation is uniform for $m/t$ in the compact range given by (1), or follows by passing to convergent subsequences of that ratio.

**Other full-rank matrices.** For any $r$ independent sign rows the joint density of their shifts is bounded by one, by conditioning on all but $r$ fields with an invertible integer minor. At full rank the contribution from atypical matrices is therefore bounded by
$$
 C_k e^{-c_k\sqrt t} 2^{nk}(2K w_n)^k=o(1).
$$

**Rank $r<k$.** Two equal sign rows cannot contribute. Distinct labels would require two different retained old energies within $2K w_n$ of one another. Opposite rows likewise cannot contribute by (2), even with identical old indices. In both cases use $w_n=o(\rho_m)$.

The remaining matrices number at most $C_k(2^r-1)^t$. Indeed their columns span one of finitely many $r$-planes generated by sign vectors in $\mathbb R^k$. Project onto $r$ independent row coordinates. At most $2^r$ sign columns are possible in the plane because this projection is injective there. If all $2^r$ occurred in the plane then each other coordinate, a linear form in these $r$ coordinates, would take values in $\{-1,1\}$ on their whole sign cube. Squaring the form and averaging against all pair products shows at most one coefficient is nonzero, and that coefficient is $\pm1$. This would force equal or opposite rows.

For a fixed such matrix choose the $r$ independent old indices first, in at most $2^{mr}$ ways. Every other row is a fixed linear combination of the independent rows with coefficients bounded in terms of $k$ alone, by the finite set of possible sign minors. If all tests are nonzero, the corresponding old energy must be within $C_{k,K}w_n$ of the same combination of the selected old energies. By (2) at most one retained index is possible, determined before looking at the fresh fields. Using the density bound for the $r$ independent rows gives total contribution at most
$$
 C_{k,K}(2^r-1)^t\,2^{mr} w_n^r
 \le C'_{k,K} n^{r/2}(1-2^{-r})^t=o(1).
$$
This proves the asserted factorial limits.

Finally the product of $1-f$ over the retained list is bounded above and below by the even and odd partial inclusion-exclusion sums. This follows, for example, by conditioning on the list and taking independent Bernoulli events with probabilities $f$. After conditional expectation each order $k$ has the factorial sum just computed divided by $k!$. Taking $n$ to infinity at each fixed order and then the order to infinity gives $\exp(-\int f)$. Sections 3 and 4 transfer this conclusion to $H_n$ and to the desired continuous tests.

## 6. Conditioning on a prescribed fraction

Let $Y_n$ be the exponential inside the expectation in §1 and let $\ell$ be the asserted limit. We have shown $Z_n=\mathbb E[Y_n\mid\mathcal F_{m(n)}]-\ell\to0$ almost surely. Bounded convergence gives the unconditional theorem. Since $m(n)\ge\lfloor pn\rfloor$, the tower property gives for $n\ge N$
$$
 \big|\mathbb E[Y_n\mid\mathcal F_{\lfloor pn\rfloor}]-\ell\big|
 \le\mathbb E\left[\sup_{j\ge N}|Z_j|\ \middle|\ \mathcal F_{\lfloor pn\rfloor}\right].
$$
For each fixed $N$ the right side converges almost surely to $\sup_{j\ge N}|Z_j|$ by bounded martingale convergence, since the increasing filtration generates the disorder sigma field. Letting $N$ tend to infinity proves the conditional assertion.
