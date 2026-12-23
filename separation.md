# Separation in the doubled spectrum

Use the model and notation of [the main proof](proof.md). Write
$$
 L=\log 2,\qquad b=-2\log\alpha>L.
$$
Choose $q>1$ sufficiently close to one and $a>0$ such that
$$
 qL<a,\qquad qa<b .
$$
Choose $1<q_0<q$. Starting at a sufficiently large integer, use sizes $m$ along the deterministic sequence with successor $n=\lceil q_0m\rceil\le qm$. Put $\rho_m=e^{-am}$.

**Separation lemma.** In $D_m=H_m\oplus(-H_m)$ the fraction of levels with a different level at distance $\le\rho_m$ tends to zero almost surely along this sequence.

The doubling lets us rule out close pairs and nearly opposite pairs together. Each $D_m$ has simple spectrum almost surely. With all couplings set to zero the eigenvalues are signed bath energies plus signed sums of fields, so they are distinct for generic fields by the bath assumption. The discriminant is a nonzero polynomial. Countably many sizes cause no difficulty.

The proof tracks a uniformly sampled level. The number of new spins in each block is proportional to the number already present. The radial distribution of the new couplings gives a small logarithmic loss for the width of an isolated cluster. This is the reason to use growing blocks instead of one spin at a time.

## 1. Transport and separated sets of labels

We need an estimate for the mean distance in sorted order between the spectra with and without the new couplings. We include the argument starting with the weighted resolvent estimate of [Qingyun Qian, #5564](https://github.com/QingyunQian/OpenProblemHunter/blob/67d2a451d0462ef60d0b1074fd5d250bf53f28ae/problems/PC-090672-result/proof.md).

When adding spin $k$ write $A=\operatorname{diag}(H_{k-1}+h,H_{k-1}-h)$ in the spin basis and $A+V=H_k$. The off-diagonal block $W$ of $V$ has norm $\le C\alpha^k$. For $z=x+i\eta$ let $G=(A-z)^{-1}$, $G'=(A+V-z)^{-1}$, $S=|G|^{1/2}$ and $T=SVS$. With unnormalized Hilbert–Schmidt norms,
$$
 \eta^2\|G-G'\|_{\mathrm{HS}}^2\le C\|T\|_{\mathrm{HS}}^2.         \tag{S1}
$$
Indeed $G=SUS$ with $U$ unitary. Discarding the eigenvalues of $T$ of magnitude greater than $1/2$ gives $T_0$. The resolvent $S(U^*+T_0)^{-1}S$ differs from $G$ by at most $2\|T\|_{\mathrm{HS}}/\eta$ in Hilbert–Schmidt norm. It is the resolvent of $A+S^{-1}T_0S^{-1}$, so its difference from $G'$ has operator norm at most $2/\eta$ and rank at most $4\|T\|_{\mathrm{HS}}^2$.

Let $(a_i,u_i)$ and $(b_j,v_j)$ be the two eigenpair lists and $d=2^k$. Integrating the left side in $dx/(2\pi\eta)$ and dividing by $d$ gives
$$
 M(\eta)=d^{-1}\sum_{ij}|\langle u_i,v_j\rangle|^2
       \frac{(a_i-b_j)^2}{(a_i-b_j)^2+4\eta^2}.
$$
This follows by integrating the squared difference of the scalar resolvents, or by convolution of two Cauchy densities. Conditional on $H_{k-1}$ and $g_k$, the right side before integration is bounded by the sum over old eigenvalues $E_i,E_j$ of
$$
 \frac{C|W_{ij}|^2}{
 \sqrt{(E_i+h-x)^2+\eta^2}\sqrt{(E_j-h-x)^2+\eta^2}} .
$$
All old energies are $O(k)$, with constants allowed to depend on the bath and $\alpha$. For $|x|\le C_0 k$ change from $(x,h)$ to the two detunings, with absolute Jacobian two. The integral of their inverse regularized absolute values is $O(\log^2(2+C_0 k/\eta))$ on the resulting region. For large enough $C_0$ the rest is bounded by integrating $C/x^2$ in $x$ and using the unit field interval. Thus
$$
 \mathbb E M(\eta)\le C\alpha^{2k}\eta^{-1}\log^2(2+C_0 k/\eta).
$$

Integration in $d\eta$ on $(0,\infty)$ recovers $\pi/4$ times the overlap-weighted mean absolute displacement. Use $M\le1$ below $\alpha^{2k}$, the last bound up to $1$, and $M\le \|V\|_{\mathrm{HS}}^2/(4d\eta^2)$ above $1$, by the mixed-basis identity for squared displacement. Hence the expected mean absolute displacement is at most $C k^3\alpha^{2k}$. Sorted pairing minimizes absolute cost among all couplings of two equal-weight lists, by uncrossing. This proves the same estimate for sorted transport, including after doubling.

For $m<n$ put $t=n-m$ and let $e_u$ range over the $d_m=2^{m+1}$ eigenvalues of $D_m$. The free extension of this list is
$$
 a_{u,\sigma}=e_u+\sigma\cdot h,\qquad \sigma\in\{-1,1\}^t,
 \quad h=(h_{m+1},\ldots,h_n).
$$
It is almost surely simple. In the negative copy we have flipped the new spins, so the field signs in this notation are the same in both copies. With $A$ the corresponding diagonal matrix, $D_n$ in this basis is $A+V$. The only edges of $V$ connect $\sigma$ to $\sigma^{(i)}$ differing in one coordinate $i$ and have matrix entries
$$
 \alpha^{i-n_B}g_i X_{uv},\qquad X=X_1\oplus(-X_1)
 \quad\text{in the old eigenbasis},\qquad m<i\le n .
$$
Here $X$ is unitary. Pair the free list with the eigenvalues $e'_{u,\sigma}$ of $D_n$ in sorted order. The triangle inequality and the fact that duplicating a coupling by identical shifts preserves mean cost give
$$
 \mathbb E\,d_n^{-1}\sum_{u,\sigma}|e'_{u,\sigma}-a_{u,\sigma}|
 \le C\sum_{k>m}k^3\alpha^{2k}\le C m^3 e^{-bm}.                 \tag{S2}
$$

Start at any late size $m_0$ of the sequence, giving each initial level its own color. At every step the sorted matching assigns one descendant to each $(u,\sigma)$, inheriting its color. A path starts at a uniform initial level and chooses independent uniform signs in each block. It is uniform over the levels at every size even conditional on all fields and couplings, since the matchings are bijections.

Keep all initial labels and thereafter discard a path permanently if either

- its displacement in (S2) exceeds $\rho_n$, or
- some $a_{v,\tau}$ with $\tau\ne\sigma$ lies within $4\rho_n$ of its free energy.

For the second event a fresh field has coefficient $\pm2$ in the difference, so a union bound suffices. The probability of ever being discarded is bounded by
$$
 \varepsilon(m_0)=C\sum_{m\ge m_0\ \mathrm{in\ the\ sequence}}
      (m^3 e^{-bm+an}+2^n e^{-an})\longrightarrow0.             \tag{S3}
$$
At every $m$, the kept levels of each color have separation at least $\rho_m$. For different new signs this follows from the second rule and for the same signs it follows from the old separation and $\rho_m\ge3\rho_n$.

Write $\mathcal G_m$ for the kept set and $C_*=2^{m_0+1}$ for the fixed number of colors. For every real $x$,
$$
 \#\{u\in\mathcal G_m:|e_u-x|\le3\rho_m\}\le 7C_*,
 \qquad
 \sum_{u\in\mathcal G_m}\frac1{|e_u-x|+\rho_m}
             \le C C_*m/\rho_m.                                \tag{S4}
$$
For the second bound sum the harmonic series over each separated list in an interval of length $O(m)$, using the norm bound on $D_m$.

## 2. Analytic clusters around a typical path

Consider a step from $m$ to $n$ and the path at label $u$ with new signs $\sigma$. Write $c=e_u+\sigma\cdot h$. On the event $u\in\mathcal G_m$, the following properties fail with summable probabilities in the sequence, with $m_0$ fixed.

1. At most $m^2$ old energies are within $3\rho_m$ of $e_u$.
2. All free energies with signs different from $\sigma$ have distance greater than $4\rho_m$ from $c$.
3. For some $d_0>0$ independent of $m_0$,
$$
 B=\sum_{\substack{m<i\le n\\v,w,\tau}}
 \frac{\alpha^{2(i-n_B)} |X_{vw}|^2}
 {(|a_{v,\tau}-c|+\rho_m)(|a_{w,\tau^{(i)}}-c|+\rho_m)}
 \le e^{-d_0m}.                                                \tag{S5}
$$
The sum runs over the full old and new lists. It is independent of the new coupling variables $g_i$.

For item 1, interchange the center and the other index when averaging. By (S4) the expected count times the kept indicator is at most $7C_*$. For item 2 use the bound $C2^n\rho_m$, summable since $qL<a$. For item 3 fix the old Hamiltonian, the center $u$ and the new sign list $\sigma$. If neither $\tau$ nor $\tau^{(i)}$ equals $\sigma$, the two field forms $\tau-\sigma$ and $\tau^{(i)}-\sigma$ are independent as linear forms. One coordinate is the flipped one and another is a common difference from $\sigma$. Their two-by-two minor has absolute determinant four. Integrating just these two fields costs at most $C m^2$ for the product of reciprocal denominators. If one sign list equals $\sigma$, one denominator is deterministic, and integration of the other costs $C m$. The sums of squared moduli along each row and column of $X$ equal one. Thus for each spin $i$ and sign list $\tau$ with two random denominators the sum over $v,w$ costs at most $C m^2 d_m$ before the coupling factor. For the two exceptional lists $\tau$ per spin the corresponding bound is
$$
 C m \sum_v\frac1{|e_v-e_u|+\rho_m}.
$$
Now average over the uniform old center with the kept indicator, using (S4) at $x=e_v$ in this last estimate. Summing the coupling factors gives
$$
 \mathbb E[\mathbf1_{\{u\in\mathcal G_m\}}B]
 \le C m^2 e^{-bm}(2^n+C_*/\rho_m).
$$
Since $b>a>qL$, a small $d_0>0$ works by Markov's inequality. This proves the claimed summability. No control on the local spacing of discarded labels was needed.

Assume these three properties. Choose $r\in(\rho_m,2\rho_m)$ with distance at least $\rho_m/(4m^2)$ from all the numbers $|e_v-e_u|$ in $[0,3\rho_m]$. Such a choice exists by the first property and can be made from the old spectrum alone. On $|\zeta-c|=r$, for each free energy $a_j$,
$$
 |a_j-\zeta|\ge c_0 m^{-2}(|a_j-c|+\rho_m)
$$
with an absolute $c_0>0$, by the choice of $r$ and item 2. Thus for **any** direction of new real couplings $v_i$ in the cube $[-1/2,1/2]^t$,
$$
 \big\||A-\zeta|^{-1/2} V(v)|A-\zeta|^{-1/2}\big\|_{\mathrm{HS}}^2
 \le C m^4 e^{-d_0m}.
$$
Consequently the contour stays in the resolvent set of $A+zV(v)$ for all complex $|z|\le R_m=\exp(d_0m/4)$ for large $m$. Factor out the two positive half powers and use that the remaining unperturbed diagonal is unitary.

At $z=0$ the inside labels are exactly the old cluster
$$
 \mathcal C_m=\{w: |e_w-e_u|<r\}
$$
with the same signs $\sigma$. Inside the contour there are $k=|\mathcal C_m|$ eigenvalues counted with algebraic multiplicity for all $|z|\le R_m$. At the physical real couplings the inside labels are exactly the sorted descendants of these $k$ labels with signs $\sigma$. Indeed neither real endpoint is crossed along the straight segment of real couplings. This conclusion uses no analytic labeling of individual eigenvalues.

## 3. A radial estimate

Suppose a holomorphic function $f$ on a neighborhood of $|z|\le R$ satisfies $|f|\le1$ there and $f(0)\ne0$, for large $R$. Write $A_0=-\log|f(0)|$. If $U$ on $[0,1]$ has density bounded by $t\ge1$, then
$$
 \mathbb E[(-\log|f(U)|-A_0)_+]
 \le C A_0\left(R^{-1/3}+\frac{\log(2t)}{\log R}\right).        \tag{S6}
$$
Indeed choose $r'\in[R^{1/3},R^{1/2}]$ avoiding zero moduli. By Jensen's formula in the radius $R$ disk, at most $2A_0/\log R$ zeros lie within $r'$, counting multiplicities. Divide by the corresponding disk Blaschke factors
$$
 b_\xi(z)=\frac{r'(z-\xi)}{(r')^2-\bar\xi z}.
$$
The quotient in the radius $r'$ disk is zero-free with modulus at most one. Its negative log modulus is nonnegative harmonic, bounded at zero by $A_0$. By the disk Harnack inequality its increase at any $0\le u\le1$ is at most $C A_0/r'$. For each removed factor
$$
 \log\frac{|b_\xi(0)|}{|b_\xi(u)|}
 \le \log 2+\log(1+1/|u-\xi|).
$$
The last expression has expectation at most $C\log(2t)$ by integrating its tail using $\Pr(|U-\xi|\le v)\le2tv$. Adding the positive bounds proves (S6). Zeros on the outer circle are harmless by taking interior radii tending to $R$ in Jensen's formula.

## 4. Dissolution

Write the actual new couplings as $g_i=U v_i$ with $U=2\max_{m<i\le n}|g_i|$. By homogeneity of volume in the cube the direction $v$ and $U$ are independent and $U$ has density $t u^{t-1}$ on $[0,1]$. Condition on the past, path signs, fresh fields and direction, leaving this radial variable free. All requirements in §2 are already decided.

If $k\ge2$ let $\lambda_1(z),\ldots,\lambda_k(z)$ be the cluster eigenvalues. Use the symmetric function
$$
 f(z)=k^{-1}\sum_{\ell=1}^k(\lambda_\ell(z)-c)^2
      -\left[k^{-1}\sum_{\ell=1}^k(\lambda_\ell(z)-c)\right]^2.
$$
It is holomorphic throughout the disk by contour integration of the trace of the resolvent against the first two powers, including at collisions. It has modulus at most $2r^2\le8\rho_m^2<1$ there. For real couplings this is the variance of the inside eigenvalues. At zero it is strictly positive by simplicity, and equals the variance of the old cluster since the free shift is common. Thus (S6) and Markov's inequality imply
$$
 -\log f(U)\le(1+m^{-1/3})(-\log f(0))                          \tag{S7}
$$
except with conditional probability at most $C m^{-2/3}\log(2m)$. This is summable along the geometric sequence. The estimate was made before imposing the new displacement or retention condition.

By the first Borel–Cantelli lemma, almost surely on a path never discarded, all the properties of §2 and the applicable bounds (S7) hold eventually. The level followed in $D_n$ moves at most $\rho_n$ from $c$. Its next cluster has radius at most $2\rho_n$, so lies entirely inside the current contour because $3\rho_n<\rho_m$. Hence the successive cluster sizes eventually do not increase and stabilize at a finite integer. If that integer is at least two, each next cluster consists of the entire preceding set of inside eigenvalues after transport. Its variance is exactly the preceding $f(U)$, and the next free extension leaves this variance unchanged. By (S7) the negative log variance stays bounded, since $\prod_m(1+m^{-1/3})<\infty$ over the geometric sequence. Yet the cluster radii tend to zero. This contradiction proves eventual size one.

At every sufficiently late step of such a path the center has no other level within $\rho_m$.

To pass to almost sure fractions, fix the entire disorder (all fields and couplings). By Fubini, for almost every disorder realization the preceding conclusion holds for almost every path that is never discarded, simultaneously for all late starting sizes $m_0$ on the sequence. At each size a uniform path samples the full list uniformly even with this conditioning. Thus the limsup of the fraction with a neighbor within $\rho_m$ is at most the conditional probability of ever being discarded from the chosen start, by the reverse Fatou inequality for indicators. These conditional probabilities have expectations bounded by (S3), summable over $m_0$ on the sequence by exponential decay. They therefore tend to zero almost surely as $m_0$ advances on this same sequence. This proves the lemma.
