# Two scattering events across a spectral gap

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

Equal contributions. Research note for review, 29 December 2026.

## A lossless one-dimensional chain

Use the tight-binding equation
$$
 \psi_{n+1}+\psi_{n-1}+\epsilon V_n\psi_n=\psi_n,
 \qquad n\in\mathbb Z,\qquad \epsilon>0 .
$$
The free wavenumber is $k=\pi/3$. Put $b(t)=\exp(1-1/(1-t^2))$ on $|t|<1$ and zero elsewhere. On $[-\pi,\pi]$ take the periodic filter
$$
 f(\omega)=b(6(\omega-k)/\pi)+b(6(\omega+k)/\pi),
 \qquad h_j=\int_{-\pi}^\pi f(\omega)e^{ij\omega}\frac{d\omega}{2\pi}.
$$
The real $h_j$ decrease in magnitude faster than any inverse power, by integration by parts. With independent identically distributed real innovations set
$$
 \Pr(\xi_n=0)=2/3,\quad
 \Pr(\xi_n=\sqrt3)=\Pr(\xi_n=-\sqrt3)=1/6,\qquad
 V_n=\sum_{j\in\mathbb Z}h_j\xi_{n-j}.
$$
The power spectrum $f^2$ vanishes near the momentum transfer $2k$ needed for reflection. But two transfers near $k$ can add up to $2k$. Does this second mechanism determine the infinite-chain localization length in weak disorder?

Write
$$
 T_n=\begin{pmatrix}1-\epsilon V_n&-1\\1&0\end{pmatrix},\qquad
 \gamma(\epsilon)=\lim_{N\to\infty}\frac1N
 \mathbb E\log\|T_N\cdots T_1\|_2 .
$$
The expectation is over the innovations. This limit exists by stationarity, boundedness and subadditivity. We use the Euclidean operator norm.

\newpage

# 1. The question and results

Put
$$
 C=\frac1{18}\int_0^1 \frac{b(t)^4}{(2\cos(\pi t/6)-1)^2}\,dt
 =0.02228836123634701666\ldots .
$$
**Open question.** Does the exact infinite filter on page 1 satisfy
$$
 \lim_{\epsilon\downarrow0}\frac{\gamma(\epsilon)}{\epsilon^4}=C\ ?\tag{1}
$$

Let $\mathcal T_N$ be the power transmission of a sample of sites $1,\ldots,N$ between two free leads, defined precisely on page 3. Let $\gamma^{[R]}$ use instead $V_n^{[R]}=\sum_{|j|\le R}h_j\xi_{n-j}$.

**Theorem.** For this bounded disorder the following hold.

1. For $N=\lfloor T\epsilon^{-4}\rfloor$, every fixed $T>0$,
$$
 -\tfrac12\mathbb E\log\mathcal T_N\longrightarrow CT .
 \tag{2}
$$
2. For the original infinite filter,
$$
 0\le\liminf_{\epsilon\downarrow0}\epsilon^{-4}\gamma(\epsilon)
 \le\limsup_{\epsilon\downarrow0}\epsilon^{-4}\gamma(\epsilon)\le C .
 \tag{3}
$$
3. For the growing finite radius $R=\lceil\epsilon^{-1}\rceil$,
$$
 \epsilon^{-4}\gamma^{[R]}(\epsilon)\longrightarrow C .
 \tag{4}
$$

We prove these statements without assuming a stationary phase independent of the potential. The order of limits in (1) is the length limit first. Even agreement for every fixed $T$ in (2) gives only an upper bound by subadditivity. Equation (4) uses a different order of removing the filter cutoff.

\newpage

# 2. Flux coordinates

Write $r=e^{ik}$, $d=r-\bar r=i\sqrt3$ and
$$
 P=\begin{pmatrix}1&1\\\bar r&r\end{pmatrix},\qquad
 R_0=\operatorname{diag}(r,\bar r),\qquad
 A=d^{-1}\begin{pmatrix}-1&-1\\1&1\end{pmatrix}.
$$
Then $P^{-1}T_nP=R_0\exp(\epsilon V_n A)$, since $A^2=0$. These matrices and their products belong to
$$
 G=\left\{\begin{pmatrix}\alpha&\beta\\\bar\beta&\bar\alpha\end{pmatrix}:
 |\alpha|^2-|\beta|^2=1\right\}.
$$
For the full sample product in these coordinates define $\mathcal T_N=|\alpha|^{-2}$. Solving for a pair $(1,s)$ at the entrance with outgoing pair $(t,0)$ gives $t=1/\bar\alpha$. Free propagation changes only phases.

For $M\in G$ let $F(M)=\log|\alpha|$. Direct diagonalization of $M^*M$ gives $\|M\|=|\alpha|+|\beta|$, hence
$$
 F(M)\le\log\|M\|\le F(M)+\log2 .
$$
In fact $F(M)=\log\cosh(\log\|M\|)$. If a product changes to $B^{-1}MC$ with $B,C\in G$, its $F$ changes by at most $\log\|B\|+\log\|C\|$ by submultiplicativity in both directions and the derivative bound of $\log\cosh$. Also $|F(M)-F(M')|\le\|M-M'\|$ on $G$.

For real-wave states $(z,\bar z)$, $z=|z|e^{i\theta}$, the first component is multiplied by $\alpha+\beta e^{-2i\theta}$. The uniform average of its log modulus is $F(M)$ by expanding $\log(1+(\beta/\alpha)e^{-2i\theta})$. This will let us average an initial direction, with no random phases inserted between sites.

\newpage

# 3. Removing single scattering

Use the real Lie algebra
$$
 \mathfrak g=\left\{\begin{pmatrix}ia&b'\\\bar b'&-ia\end{pmatrix}:
 a\in\mathbb R,\ b'\in\mathbb C\right\}.
$$
Exponentials of these matrices lie in $G$ by the defining symmetry and trace zero. Near identity, the matrix logarithm of a member of $G$ lies in $\mathfrak g$ by the logarithm series and determinant one.

For stationary matrix sequences define $(\mathcal L X)_n=R_0^{-1}X_{n+1}R_0$. Choose $X_n\in\mathfrak g$ with
$$
 (\mathcal L-I)X=V A .
$$
In fact, take the $(1,1)$ and $(1,2)$ entries to be linear filters of $\xi$ with respective frequency responses
$$
 \frac{-f(\omega)}{d(e^{i\omega}-1)},\qquad
 \frac{-f(\omega)}{d(e^{i\omega}r^{-2}-1)} .
$$
A response $g$ means that the coefficient of $\xi_{n-j}$ is $\int g(\omega)e^{ij\omega}d\omega/(2\pi)$. Advancing one site multiplies the response by $e^{i\omega}$. The quotients are smooth, set to zero near their denominator zeros, and the first produces a purely imaginary filter output. The other entries follow by symmetry.

Replacing each step $M_n$ by $e^{-\epsilon X_{n+1}}M_ne^{\epsilon X_n}$ makes it
$$
 R_0\exp(\epsilon^2 B_n+O(\epsilon^3)),\qquad
 B_n=\tfrac12 V_n[A,X_n] .
$$
Indeed after removing $R_0$ we multiply the three exponentials with exponents $-\epsilon(X_n+V_nA),\epsilon V_n A,\epsilon X_n$. The linear term cancels and direct multiplication gives the commutator with the indicated sign. All error bounds in individual steps are uniform in the innovations and in $n$.

\newpage

# 4. Replacing dependence on future symbols

A bounded stationary local function of radius $j$ depends at site $n$ only on symbols $\xi_{n-j},\ldots,\xi_{n+j}$ by a common rule. Use the class of sums $Y=\sum_{j\ge0}Y^{(j)}$ of such functions satisfying
$$
 \sum_{j\ge0}(1+j)^p\|Y^{(j)}\|_\infty<\infty
 \quad\text{for every integer }p\ge0 .
$$
It is closed under finite sums, conjugation and products by absolute convergence and taking the larger radius. It contains $V,X$ and all coefficients in finite Taylor expansions formed from them.

**Lemma.** For any $\mathfrak g$-valued $Y$ in the class, there is a $\mathfrak g$-valued $U$ in the same class such that
$$
 Y+(I-\mathcal L)U=D+M .
 \tag{5}
$$
Here $D$ is a constant imaginary diagonal matrix and $M$ is a bounded martingale difference in the natural filtration $\mathcal F_n=\sigma(\xi_i:i\le n)$. It belongs to the class with local pieces depending only on present and past.

**Proof.** Treat each local term of radius $j$ separately. Its mean off-diagonal can be canceled by a constant $U$, since $\mathcal L$ acts there by multiplication of the upper entry by $r^{-2}\ne1$. Leave the mean diagonal. Decompose the centered term at $n$ as the sum of
$$
 Z_{n,l}=\mathbb E[Y_n^{(j)}\mid\mathcal F_{n+l}]
          -\mathbb E[Y_n^{(j)}\mid\mathcal F_{n+l-1}],
 \qquad -j\le l\le j .
$$
This telescopes by independence. For each $l$ replace $Z_l$ by $\mathcal L^{-l}Z_l$, a martingale difference at the current site. The required correction in $U$ is the finite Laurent sum $[(\mathcal L^{-l}-I)/(I-\mathcal L)]Z_l$, with at most $|l|$ terms of norm at most $2\|Y^{(j)}\|_\infty$.

\newpage

All translated terms have radius at most $2j$. The martingale differences have no future dependence since the conditional expectations integrate out later symbols. Summing the corrections increases each shell's norm at most by a constant times $(1+j)^2$. This preserves the weighted summability and proves the lemma.

## A fourth-order approximation

Successively change basis by $e^{\epsilon^q U_n}$ for $q=2,3,4$, as on page 4. At order $q$ of the logarithm after removing $R_0$, the change is exactly $(I-\mathcal L)U$, since every cross term with a previous positive order has higher degree. Use (5) each time. Thus the transformed exact steps have the form
$$
 \widehat M_n=A_n^0+E_n,\qquad
 A_n^0=R_0\exp\left(\sum_{q=2}^4\epsilon^q(D_q+M_{q,n})\right),
 \qquad \|E_n\|\le C_1\epsilon^5 .
 \tag{6}
$$
Here $D_q,M_q$ have the properties in (5). The remainder may depend on arbitrarily distant future symbols. Uniform Taylor remainders hold by boundedness of the changes of basis and analyticity near identity. The product of the four changes and its inverse have norm $1+O(\epsilon)$. Their effects cancel at all internal boundaries of every sample.

## Martingale variance

Let $b_n=(B_n)_{12}$ and $m_n=(M_{2,n})_{12}$. Since the upper entry of $D_2$ vanishes, (5) shows that the sums of $r^{-2n}b_n$ and $r^{-2n}m_n$ from 1 to $N$ differ by a bounded endpoint term. Indeed the factor $r^{-2}$ in $\mathcal L$ makes the correction telescope. The latter sum has mean square $N\mathbb E|m_0|^2$ by martingale orthogonality, so
$$
 \sigma^2:=\mathbb E|m_0|^2
 =\lim_{N\to\infty}\frac1N\mathbb E
 \left|\sum_{n=1}^N r^{-2n}b_n\right|^2 .
 \tag{7}
$$

\newpage

# 5. Computing the coefficient

The commutator gives $b_n=V_n L_n$, where $L$ is a linear filter of the innovations with response $f g$. On the support of $f$,
$$
 g(\omega)=\frac1{d^2}\left(\frac1{e^{i\omega}r^{-2}-1}
                   -\frac1{e^{i\omega}-1}\right)
           =\frac1{d(2\cos(\omega-k)-1)}.
$$
For the last equality use $r^2-1=rd$ and $r+\bar r=1$. Only $fg$ matters and it extends smoothly by zero.

Our innovation law has mean zero, variance one and fourth moment three. Consequently its four-point expectation is the sum of the three pairings of equal indices, including when all coincide. For $b_n-\mathbb E b_n$ the internal pairing cancels. The other two give
$$
 \sigma^2=2\int_{-\pi}^\pi
 \left|f(\omega)f(2k-\omega)
 \frac{g(\omega)+g(2k-\omega)}2\right|^2\frac{d\omega}{2\pi}.
 \tag{8}
$$
For detail, the symmetrized two-input kernel has frequency response $f(u)f(v)(g(u)+g(v))/2$. Pairing across sites separated by $j$ yields twice the integral of its squared modulus against $e^{ij(u+v)}$ in the two normalized frequencies. The resulting covariance is absolutely summable by smoothness. Summing its Fourier series at $2k$ gives (8) via (7), since the partial-sum covariance weights are $1-|j|/N$ for $|j|<N$. The mean itself has bounded oscillatory sum.

Only the band near $+k$ contributes. There $g(2k-\omega)=g(\omega)$ and $f(2k-\omega)=f(\omega)$. The band near $-k$ reflects to a neighborhood of $\pi$ missing both bands. With $|d|^2=3$ and $t=6(\omega-k)/\pi$ this gives
$$
 \sigma^2/2=C>0.
$$

\newpage

# 6. Growth of the adapted approximation

Start at a deterministic unit direction and let $q_n=e^{-2i\theta_n}$ use the angle entering site $n$ for $A_n^0$. Thus $q_n$ is $\mathcal F_{n-1}$-measurable. Write the upper row of $D_2+M_{2,n}$ as $(ia_n,m_n)$ and denote the upper off-diagonal of the full exponent in (6) by $v_n$. The one-step log growth is
$$
 \operatorname{Re}(v_n q_n)+\epsilon^4
 \left(\frac{|m_n|^2}{2}-
 \operatorname{Re}\left(ia_nm_n q_n+\frac{m_n^2 q_n^2}2\right)\right)
 +O(\epsilon^5).
 \tag{9}
$$
Indeed the square of the order-two matrix is $(|m_n|^2-a_n^2)I$. Expand the exponential and then the logarithm of the first-component multiplier from page 3. The leading term in (9) has expectation zero, since each off-diagonal coefficient is a martingale difference.

## Oscillatory terms

For $l=1,2$ and a bounded coefficient $Y_n$ made from $a_n,m_n$ by multiplication,
$$
 \left|\frac1N\sum_{n=1}^N\mathbb E[Y_n q_n^l]\right|
 \lesssim \epsilon^2+1/N .
 \tag{10}
$$
Indeed $q_{n+1}^l=r^{-2l}q_n^l+O(\epsilon^2)$ and $r^{-2l}\ne1$. Summing gives $|\sum_{n=1}^N q_n^l|=O(1+N\epsilon^2)$ pathwise, also on any subinterval with its own length. The mean of $Y$ is therefore harmless. For each centered local term of radius $j$ replace $q_n^l$ by $r^{-2lj}q_{n-j}^l$ when $n>j$. The latter is independent of that term and the error is $O(j\epsilon^2)$. The first $j$ sites cost at most a fraction $j/N$ times the uniform norm. Summing the weighted bounds from page 5 proves (10).

\newpage

Summing (9), then averaging over initial angles, gives
$$
 \mathbb E F(A_N^0\cdots A_1^0)
 =C N\epsilon^4+O(N\epsilon^5+\epsilon^4).
 \tag{11}
$$
All constants are independent of $N$. The proof of (11) uses exact adaptation.

# 7. Returning to the exact sample

For $b\ge a$, put $S_{b:a}=A_b^0\cdots A_a^0$. Conditional on $\mathcal F_{n-1}$ the expectation of $(A_n^0)^*A_n^0$ is bounded above by $(1+C_2\epsilon^4)I$. The terms linear in the exponent vanish because the constant part is anti-Hermitian and the random part is centered conditionally. The quadratic and higher terms are uniformly $O(\epsilon^4)$. Thus for $j=b-a+1$,
$$
 \mathbb E[\|S_{b:a}\|\mid\mathcal F_{a-1}]
 \le \sqrt2\,e^{C_2\epsilon^4 j}.
$$
Apply the quadratic estimate iteratively to the two initial coordinate vectors, then use Cauchy–Schwarz. The same upper bound is valid for an empty product. For several disjoint time intervals the expectation of the product of their norms is bounded by the product of these bounds, by conditioning from the last interval backwards.

Expand the product of the exact transformed steps (6). Each term using $l\ge1$ error factors has norm bounded by $(C_1\epsilon^5)^l$ times a product of $l+1$ disjoint adapted interval norms. This replaces every potentially nonadapted factor by a deterministic bound **before** conditioning. Therefore
$$
 \mathbb E\|\widehat M_N\cdots\widehat M_1-S_{N:1}\|
 \le \sqrt2 e^{C_2\epsilon^4 N}
 \left[(1+\sqrt2 C_1\epsilon^5)^N-1\right].
 \tag{12}
$$
For $N=\lfloor T\epsilon^{-4}\rfloor$ this tends to zero. Page 3 controls both the difference of $F$ and the $O(\epsilon)$ endpoint changes. Equation (11) now proves (2).

\newpage

By fixed conjugacy the exponent can also be defined using the flux-coordinate products. At each finite $N$ their expected log norm divided by $N$ is an upper bound for the exponent. For $N$ as in (2) this gives
$$
 \limsup_{\epsilon\downarrow0}\epsilon^{-4}\gamma(\epsilon)
 \le C+(\log 2)/T .
$$
Let $T\to\infty$. Determinant one gives nonnegativity, proving (3).

# 8. The growing finite cutoff

For $R=\lceil\epsilon^{-1}\rceil$, the difference $V_n^{[R]}-V_n$ is uniformly smaller than every fixed power of $\epsilon$ in the limit, by the fast decay of $h_j$. In every change of basis above, replace its generator by the sum of its local pieces of radii $\le R$. These changes still belong to $G$ since the generators' pieces can be taken in $\mathfrak g$ by real-linear projection. This replacement has the same superpolynomial precision. Thus the new transformed steps $\widetilde M_n$ satisfy
$$
 \|\widetilde M_n-A_n^0\|=O(\epsilon^5)
$$
with the **same** adapted matrices as before. The exact steps $\widetilde M_n$ use innovations only through site $n+R+1$, accounting for the basis change at the next site.

The new entering phases $q_n$ are no longer adapted. Nevertheless they satisfy $q_{n+1}=r^{-2}q_n+O(\epsilon^2)$ and (9) still holds with uniform remainder. This follows by smooth dependence of the unit direction and the log growth on a step near $R_0$. Take $L=R+1$. The entering phase $q_{n-L}$ for $n>L$ is measurable through site $n-1$. Starting there, evolve the next $L$ steps with $A_j^0$ in place of $\widetilde M_j$. This gives a surrogate $q'_n$ measurable through site $n-1$, since all these approximate steps use no later symbols.

\newpage

The phase action on the circle is Lipschitz with constant $1+O(\epsilon^2)$, uniformly, by the explicit fractional linear action of a step differing from the rotation by $O(\epsilon^2)$. For example, on $|q|=1$ it sends $q$ to $(\bar\beta+\bar\alpha q)/(\alpha+\beta q)$, so the chordal distance ratio is at most $(|\alpha|-|\beta|)^{-2}$. Consequently
$$
 |q_n-q'_n|\lesssim L\epsilon^5 e^{C_3 L\epsilon^2}=O(\epsilon^4).
$$
Now $\mathbb E[v_nq'_n]=0$, so the first term of (9) contributes $O(\epsilon^6)$ per site after the first $L$.

For the oscillatory terms (10), replace the phase for a centered piece of radius $j$ by the phase $j+L$ steps earlier with its rotation factor. That phase is measurable through site $n-j-1$, independent of the local term at $n$. Just as in (10), the resulting bound on the average is
$$
 O((1+L)(\epsilon^2+1/N)).
$$
Use the direct uniform bound on the first $L$ sites for the linear term in (9). Thus
$$
 \frac1N\mathbb E F(\widetilde M_N\cdots\widetilde M_1)
 = C\epsilon^4+O(\epsilon^5+L\epsilon^2/N)
$$
since $L=O(\epsilon^{-1})$. The endpoint changes are bounded independently of $N$ and the difference between $F$ and log norm is bounded. Sending $N$ to infinity first proves (4).

## The unresolved step

For the full filter the phase $L$ sites back can still depend on the current symbol. The preceding independence argument no longer applies. The right side of (12) grows with $N$ at fixed disorder. Neither estimate yields a uniform lower bound after taking the infinite-length limit. A possible resolution would control this residual phase dependence in the long-run average, or show a mechanism by which it changes the exponent.

\newpage

# 9. Context and checks

An apparent cutoff in the single-scattering rate can conceal localization at much longer lengths. The fourth-order mechanism has a substantial literature.

* L. Tessieri, [Delocalisation phenomena in one-dimensional models with long-range correlated disorder](https://arxiv.org/abs/cond-mat/0206383), studies continuous models and a perturbative fourth-order crossover. E. Gurevich and O. Kenneth, [Lyapunov exponent for the laser speckle potential](https://arxiv.org/abs/0901.3125), and P. Lugan et al., [One-dimensional Anderson localization in certain correlated random potentials](https://arxiv.org/abs/0902.0107), analyze weak-disorder expansions for continuum scattering.
* C. Sadel and H. Schulz-Baldes, [Positive Lyapunov exponents and localization bounds for strongly mixing potentials](https://arxiv.org/abs/math-ph/0702052), especially (2), (5)–(6), treat the discrete chain. The correlation-based expansion there is at second order. Their quasi-local condition requires exponential decay of variations on the symbolic space. This fails for our filter on the stated innovations. Indeed varying one remote symbol gives a variation at least a constant times the absolute filter coefficient. Exponential decay would make $f$ real analytic, impossible for a nonzero function vanishing on an open arc.
* A. Dikopoltsev et al., [Observation of Anderson localization beyond the spectrum of the disorder](https://doi.org/10.1126/sciadv.abn7769), experimentally probe scattering beyond the single-event spectral range. Such a finite sample comparison does not take the order of limits in (1).

We found no proof or disproof of (1). The numerical checker encloses the proposed coefficient. Independent algebra and direct real-space sums check the sign and factor of two in (8). No finite measurement or calculation of the coefficient decides the open lower bound. We claim no conclusion on spectral type or dynamical localization.

**Credit.** Xinglang Zhang and Zhiqing Cui contributed equally. OpenAI Codex (gpt-6.3-astra high) assisted with exploration, derivations, checks and drafting.
