# A density correction for the quietest synchrotron bunch

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## 1. Main results

Consider [Physics Commons PC-91309](https://github.com/OpenRSI-Foundation/physics-commons/issues/12035). For $N$ equal charges on a ring with Lorentz factor $N^{1/3}$ minimize the normalized radiation $R_N$ in the proposal. The free parameters are the angular phases in turns. Take any exact global minimizer, remove its largest cyclic gap $g_1$, and measure distance from either end in units of $1/N$ turn. Write
$$
  0=x_1\le\cdots\le x_N=D=N(1-g_1),\qquad
  b=L=\tfrac12\log N+\tfrac74\log(\tfrac12\log N).
$$
Count all labels even at coincidences. The following constants will be used throughout:
$$
 a=\tfrac23,\qquad c=\frac3{2(6\pi)^{4/3}},\qquad
 P=\frac3{8\sqrt\pi}.
$$

**Whole bunch.** Define for $0<t<1$
$$
 W(t)=6c\left(t^{-1/3}+(1-t)^{-1/3}-1\right),\qquad
 Z(t)=\frac1a\log\frac{2aP}{W(t)} .
$$
Uniformly in the minimizer and $0\le r\le s\le1$,
$$
 \#\{i:rD\le x_i\le sD\}
  =D\left(b(s-r)+\int_r^s Z(t)\,dt+o(1)\right).               \tag{1}
$$
Thus
$$
             (1-g_1)^{-1}=L+\int_0^1 Z(t)\,dt+o(1).
$$
This identifies the bounded correction to the inverse occupied length. The local correction is largest at the center. The error in (1) is additive on scale $D$ even for short test intervals.

\newpage

**Power.** Let $k_N(x)=K_N(x/N)$ be the pair kernel of the proposal, normalized to $k_N(0)=1$. Set
$$
 F_N(d)=\int_0^d\int_0^d k_N(x-y)\,dx\,dy,\qquad D_0=N/L .
$$
Then
$$
 \min N R_N
 = L^2F_N(D_0)+L D_0^{2/3}
   \left(\int_0^1 W(t)(Z(t)+1/a)\,dt+o(1)\right).            \tag{2}
$$
The first term keeps the exact finite-period continuum energy.

**Edge limit.** First take any subsequential locally finite edge limit $\nu$ as $N$ grows, with the same units and origin as for (1). Now let $R$ grow. Set
$$
 b_R=\tfrac12\log R+\tfrac94\log\log R,\qquad
 Z_e(t)=\frac1a\log\frac{aP}{6\sqrt2\,c}+\tfrac12\log t.
$$
Then uniformly in the edge limit and $0\le r\le s\le1$,
$$
 \nu([rR,sR])=R\left(b_R(s-r)+\int_r^s Z_e(t)\,dt+o(1)\right).
                                                                 \tag{3}
$$
In particular the linear term in the count through $R$ has coefficient $Z_e(1)-1/2$. This is an iterated limit.

These results leave open whether the first gap at the edge, or the rescaled second-largest cyclic gap $N g_2$, has a universal limit. Across up to a constant times the typical density in consecutive labels, (23) below gives a mean distance error smaller than a typical single spacing. The new ingredient is a sharp lower bound for the energy of a discrete configuration relative to a flat density. A nonnegative test function vanishes at all nonzero multiples of the trial spacing and matches the high-frequency exponential tail of the spectrum. It gives a family of tangent bounds, one for every bounded correction to the trial density.

\newpage

## 2. Prior inputs and conventions

We build on three earlier submissions. Here are the precise inputs used, including two estimates on distributions of spacings from the third submission.

* [Zhang and Cui, proposal](https://github.com/DelicateNorman/quiet-synchrotron-arc/blob/5aea23851fabcb69fdd8b50312f68b970d977014/proof.md), Sections 2–4 and 7–8. We use the exact energy, real and Fourier kernel bounds, $N/D=L+O(1)$, and a fixed upper bound on the scaled internal gaps. In particular $D=o(N)$.
* [Cao, #13876](https://github.com/OpenRSI-Foundation/physics-commons/issues/13876), [Sections 2 and 7](https://github.com/gitchw/physics-commons-contributions/blob/4c57d3eea6b6da23e179e15ac6a75b7cbcf8511d/pc91309/proof.md). The number of labels in any bounded neighborhood of either end is uniformly bounded. Edge limits exist along subsequences, are locally finite on the half-line and admit every finite replacement, including one changing the count. This last assertion is (18) there.
* [Damböck, #14081](https://github.com/OpenRSI-Foundation/physics-commons/issues/14081), [bulk (1)](https://github.com/JD-AI-Research-Labs/physics-commons-pc91309/blob/34897649c6376870c48497b0467f7b6f08da07f2/bulk.md) and [edge profile (1)](https://github.com/JD-AI-Research-Labs/physics-commons-pc91309/blob/34897649c6376870c48497b0467f7b6f08da07f2/profile.md). With $d_i=x_{i+1}-x_i$, the bounds needed are
$$
 \sum_{i<N}(L d_i-1)_+^2=O(N/L^2),\qquad
 \sum_{x_i\le R}|b_Rd_i-1|=O(R).                              \tag{4}
$$
The first concerns the finite bunch. The second concerns the infinite edge array. The comments on the earlier submissions also discuss joint growing-rank estimates. We need only the two separate statements above.

In the finite problem the kernel $k_N$ lives on a circle of length $N$. The energy of a finite real measure $\rho$ is
$$
 E(\rho)=\iint \kappa(x-y)\,d\rho(x)d\rho(y)
          =\int p(\xi)|\widehat\rho(\xi)|^2\,d\omega(\xi),
$$
where $\kappa=k_N$, $\omega=N^{-1}\sum_{n\in\mathbb Z}\delta_{n/N}$, and $p(n/N)=Np_{|n|}/2$ at nonzero modes in terms of the question's single-charge powers, with $p(0)=0$. The Fourier convention throughout is $e^{-2\pi i x\xi}$. Thus if $\mu$ counts the particles, $E(\mu)=N R_N$.

\newpage

For the edge problem $\kappa=k=\lim k_N$ on the line, $p=\widehat k$, $d\omega=d\xi$. Energy will only be assigned to finite measures. For $j=0,1,2$ the real space estimates in the range $|x|\le N/2$ or on the line, respectively, are
$$
 |\kappa^{(j)}(x)|\le C(1+|x|)^{-4/3-j},
 \qquad \kappa(x)\sim -c|x|^{-4/3}
$$
where the equivalence is at infinity, restricted to $|x|=o(N)$ in the finite case. Both kernels have mean zero. The bounds follow by the three ranges of the proposal, Section 3, as detailed in [the density note](https://github.com/JD-AI-Research-Labs/physics-commons-pc91309/blob/34897649c6376870c48497b0467f7b6f08da07f2/density.md).

### The spectral constant

Write $\alpha=2N(\operatorname{arctanh}(N^{-1/3})-N^{-1/3})$ on the circle, $\alpha=a$ on the line. Thus $\alpha=a+O(N^{-2/3})$ in the former case. We use
$$
 \begin{aligned}
 p(\xi)&\asymp |\xi|^{1/3}(1+|\xi|)^{1/6}e^{-\alpha|\xi|},\\
 p(\xi)&=(P+o(1))|\xi|^{1/2}e^{-\alpha|\xi|}
                             \qquad (|\xi|\to\infty).            
 \end{aligned}\tag{5}
$$
The first bound is the proposal's (10) with the signed-frequency factor $1/2$. For both statements the line versions follow by taking the limit along $n/N\to\xi>0$, by dominated convergence on centered periods extended by zero, and then a diagonal choice for growing $\xi$. We verify the second bound uniformly when $N\to\infty$, $n/N\to+\infty$.

\newpage

Put $\nu_*=2n$, $d=N^{-1/3}$, $\beta=\sqrt{1-d^2}$ and $t=\operatorname{arctanh}d$. Shift the integer-order Bessel integral
$$
 J_{\nu_*}(\nu_* v)=\frac1{2\pi}\int_{-\pi}^{\pi}
                   e^{i\nu_*(\theta-v\sin\theta)}\,d\theta
$$
to height $t$. The vertical sides cancel by periodicity. At $v=\beta$ the exponent becomes
$$
 -\nu_*(t-d)-\nu_*d(1-\cos\theta)+i\nu_*(\theta-\sin\theta).
$$
Set $B=e^{-\nu_*(t-d)}/\sqrt{2\pi\nu_* d}$. We have
$$
 J'_{\nu_*}(\nu_*\beta)\sim B\sinh t,\qquad
 \int_0^\beta J_{\nu_*}(\nu_* v)\,dv\sim\frac{B}{\nu_*\sinh t}.
$$
Indeed scale $\theta=u/\sqrt{\nu_*d}$. The phase tends to zero at fixed $u$ since $\nu_*d^3\to\infty$, and Gaussian domination holds. The derivative factor $-i\sin(\theta+it)$ divided by $\sinh t$ tends to one and is bounded by $1+C|u|$. For the integral also change variables to $w=\nu_*(\beta-v)\sinh t$. The additional factor is
$$
                \exp(-w\cos\theta+iw\coth t\sin\theta).
$$
On $|\theta|\le\pi/3$ its modulus is at most $e^{-w/2}$ and it tends to $e^{-w}$ at fixed $u,w$. On the rest, the combined modulus after removing $e^{-\nu_*(t-d)}$ is at most $e^{-\nu_* d/2}$ since $0\le w\le\nu_*d$. The scaled domain there has only polynomial volume in $\nu_*d$.

Substitution in the single-charge formula shows the subtracted term is asymptotically half the first term, since $\sinh t=d/\beta$. Including both normalizations gives $P=3/(8\sqrt\pi)$ in (5).

\newpage

## 3. A sharp lower bound above a flat background

We give one argument for both geometries. The observation scale $R$ is $D$ for a finite minimizer and the radius used in (3) on the line. Use $b=L$ or $b=b_R$, respectively. Then
$$
  b\sim\tfrac12\log R,\qquad 2P b^{3/2}e^{-\alpha b}R^{1/3}\to A,
  \qquad
  A=\begin{cases}2P&\text{circle},\\ P/\sqrt2&\text{line}.\end{cases}
                                                                    \tag{6}
$$
For the circle use $D\sim N/L$ and the precise logarithm in $L$. On the line use $e^{-a b_R}=R^{-1/3}(\log R)^{-3/2}$.

Consider a finite counting measure $\mu$ on $[0,u]$, $1\le u/R\le3$, with
$$
 \sigma=\mu-b{\bf1}_{[0,u]}\,dx,\qquad
             |\sigma(I)|\le C R\quad(I\subset[0,u]\text{ an interval}).
                                                                    \tag{7}
$$
Write $t=x/R$. Suppose $u/R\to l$ along a sequence. For smooth $f$ suppose
$$
       \frac1R\int f(x/R)\,d\sigma(x)\ \to\ \int f(t)\,dM(t)
$$
for a finite signed measure $M$ on $[0,l]$. Such limits for smooth tests will follow from spreading the mass over gaps. Set $H=b R^{2/3}$, $F(z)=A e^{-az}$.

We claim that for every continuous function $z$ on $[0,l]$,
$$
 \liminf\frac{E(\sigma)}H\ \ge\
 \int_0^l (1+a z)F(z)\,dt-\int_{[0,l]} a F(z)\,dM .              \tag{8}
$$
For $dM=m(t)dt$, the right side integrates the tangent to $F$ at $z(t)$ evaluated at $m(t)$. The measure form keeps any concentrations in the test.

\newpage

### Constructing the test

Take a fixed real number $z$, set $q=b+z$, $p_q=P\sqrt q e^{-\alpha q}$. Use the line function
$$
 Q_q(x)=C_q\left(\frac{\sin(\pi qx)}{\pi qx}\right)^2
                  \frac{\alpha^2}{\alpha^2+4\pi^2x^2}
$$
with $C_q>0$ chosen so that $\widehat Q_q(q)=p_q$. Its transform is proportional to
$$
          \int_{-q}^q (q-|v|)e^{-\alpha|\xi-v|}\,dv .
$$
Indeed the squared sinc gives the triangle divided by $q^2$, and the other factor gives $(\alpha/2)e^{-\alpha|\xi|}$. At $q$ the displayed integral is $(1-e^{-\alpha q})^2/\alpha^2$ and at zero it is $2q/\alpha-2(1-e^{-\alpha q})/\alpha^2$. Thus
$$
 \begin{aligned}
 \widehat Q_q(0)&=(2\alpha q+O(1))p_q,\qquad C_q=O(q^2p_q),\\
 \widehat Q_q(\xi)&\le p_q e^{\alpha(q-|\xi|)}
                      \quad\text{with equality for }|\xi|\ge q,\\
 Q_q(0)&=q\left(\widehat Q_q(0)+\frac{2p_q}{1-e^{-\alpha q}}\right).
 \end{aligned}                                                       \tag{9}
$$
The inequality follows by replacing $|\xi-v|$ by $\xi-v$ for $\xi\ge0$. The last line follows by periodizing at spacing $1/q$, since $Q_q$ vanishes at all nonzero multiples of that spacing. Both series converge absolutely.

On the circle use the periodization of $Q_q$ with period $N$ when forming energies, retaining the line transform in (9) at the discrete frequencies. All terms of the periodization are nonnegative.

\newpage

### Spectral comparison and localization

For finitely many fixed choices $z_j$ let $B(\xi)=\max_j\widehat Q_{b+z_j}(\xi)$. For sufficiently large fixed $C$,
$$
 B\le(1+o(1))p \quad(|\xi|\ge C/R),\qquad B=O(R^{-1/3})\ \text{everywhere}.
                                                                    \tag{10}
$$
Indeed the peak is at zero by nonnegativity in real space. The range $C/R\le|\xi|\le1$ uses the first bound of (5). From $1$ to $b-\sqrt b$ the same comparison absorbs every polynomial factor in $b$ by the exponential margin. In the remaining range use the second bound in (5) with (9), since $\sqrt{q/|\xi|}\le1+o(1)$ there. On $|\xi|<C/R$, integration by parts in (7) gives $|\widehat\sigma|\le C'R$. The $\omega$ mass of this band is $O(1/R)$ also on the circle. Hence
$$
       \int B|\widehat\sigma|^2\,d\omega\le(1+o(1))E(\sigma)+O(R^{2/3}).
$$

Choose fixed smooth nonnegative compactly supported functions $\chi_j$ of $t$, with $\sum\chi_j^2=1$ on $[0,3]$ and $\sum\chi_j^2\le1$ everywhere. Write $\chi_{j,R}(x)=\chi_j(x/R)$, periodized on the circle. With $E_Q$ denoting the corresponding quadratic form, we have along sequences where $E(\sigma)=O(H)$
$$
        \sum_j E_{Q_{b+z_j}}(\chi_{j,R}\sigma)
                                  \le E(\sigma)+o(H).             \tag{11}
$$
To see this, commute the multiplier $\sqrt B$ through each cutoff. For $m_j=\sqrt{\widehat Q_{b+z_j}}$ the convolution formula gives $|m_j'|\le(\alpha/2)m_j$, and $\int m_j^2\,d\omega=O(b R^{-1/3})$ by (9) or periodization. This bound holds also on a translated frequency grid, by the logarithmic derivative bound.

\newpage

Consequently for every shift $s$,
$$
 \|\sqrt{B(\cdot-s)}-\sqrt B\|_{L^2(\omega)}
                      \le C |s|\sqrt b R^{-1/6},
$$
by integrating derivatives and bounding a difference of maxima by the sum of the differences in absolute value. The commutator applied to $\sigma$ has Fourier transform
$$
 \int\widehat\chi_{j,R}(s)
       \big(\sqrt{B(\xi)}-\sqrt{B(\xi-s)}\big)
                            \widehat\sigma(\xi-s)\,d\omega(s).
$$
Its $L^2$ norm is $O(b^{3/2}R^{-1/6})=o(\sqrt H)$ by the variation bound $O(bR)$, Minkowski and
$\int |s|\,R|\widehat\chi_j(Rs)|\,d\omega(s)=O(1/R)$.
Here $\widehat\chi_j$ is the line transform. By Plancherel, apply the norm estimate and the bound on $\sum\chi_j^2$ to the terms with $\sqrt B$ acting first. Squaring the combined norm gives (11).

### The diagonal contribution

Write $\chi=\chi_{j,R}$ and $q=b+z_j$. Positivity of $Q_q$ and $\chi$ permits retaining only the individual self terms in the particle square, even with repeated labels. Thus
$$
 \begin{aligned}
 E_{Q_q}(\chi\sigma)\ \ge\ &
       [Q_q(0)-2b\widehat Q_q(0)]\int\chi^2\,d\sigma\\
       &+b[Q_q(0)-b\widehat Q_q(0)]\int_0^u\chi^2\,dx-o(H).
 \end{aligned}                                                     \tag{12}
$$
Here $Q_q(0)$ denotes the line value. In the negative cross term one can extend the continuous background over the whole line or circle. Replacing the second cutoff by the first costs $O(R^{-1}\int |x|Q_q(x)dx)$ per convolution. In the continuous square the two ends additionally cost $O(\int |x|Q_q(x)dx)$ before multiplication by $b^2$. For the latter lower bound use just the principal copy of the line kernel. These errors are admissible since the absolute first moment is $O(C_q)$ by the explicit formula.

\newpage

By (6) and (9),
$$
 \begin{aligned}
 \frac R H[Q_q(0)-2b\widehat Q_q(0)]&\to -a F(z_j),\\
 \frac{bR}H[Q_q(0)-b\widehat Q_q(0)]&\to (1+a z_j)F(z_j).
 \end{aligned}
$$
In fact $Q_q(0)-b\widehat Q_q(0)=z_j\widehat Q_q(0)+2q p_q/(1-e^{-\alpha q})$. This $z_j$ term is needed in the intercept. Summing (12) and using (11) proves (8) with both coefficients on the right averaged using the weights $\chi_j^2$. Only sequences with bounded energy ratio need be considered when taking a finite lower limit. Use successively finer smooth partitions and sample $z$ on each patch, after constant extension if needed. For each partition the cutoffs are fixed as $R$ grows. Uniform continuity and finiteness of $M$ prove (8).

## 4. Matching upper bound by random translations

Let a fixed finite number of intervals partition $[0,u]$, with their lengths divided by $R$ converging to positive numbers. On one interval of length $d$ take $m$ equally spaced labels with $m/d=q=b+z+o(1)$, and a common uniform offset in a cell. Its mean measure is $q$ times length there. If $\eta$ denotes the difference from its mean then
$$
          \mathbb E E(\eta) \le H\left((d/R)F(z)+o(1)\right).       \tag{13}
$$

To verify this let $s=\xi/q$. The variance of the Fourier integral equals
$$
 \left|\sum_{j=0}^{m-1}e^{-2\pi i j s}\right|^2
 \left(1-\left|\frac{\sin\pi s}{\pi s}\right|^2\right).
$$
For $|s|\le1/2$ it is bounded by a constant by the geometric series and the second factor. This costs $O(1)$ since $\int p\,d\omega=\kappa(0)=1$.

\newpage

On the other cells $|s-j|\le1/2$, $j\ne0$, omit the second factor. Where $|\xi-jq|\ge R^{-1/4}$ the squared sum is at most $Cq^2 R^{1/2}$ by the geometric series. Even integrated over all these regions this costs $o(H)$. On $|\xi-jq|< R^{-1/4}$ use (5), giving the upper bound
$$
             (P+o(1))\sqrt{|j|q}\exp(-\alpha |j|q)
$$
on $p$, uniformly in $j\ne0$.

The integral of the squared sum on an entire cell with length measure $d\xi$ is $mq$. The grid integral is at most $mq+O(m^2/N)=mq(1+o(1))$ on the circle. Indeed the variation per period is $O(m^2)$ by Cauchy–Schwarz on the sum and its derivative and orthogonality, and the endpoint supremum is at most $m^2$. The relative error is $O(d/N)$. Summing in $j$, only $j=\pm1$ contribute at leading order. The result is at most
$$
            2m q(P+o(1))\sqrt q e^{-\alpha q}+o(H),
$$
which gives (13) by (6).

Choose offsets independently on different intervals. The centered terms have zero mean and their expected energies add. The remaining deterministic difference from the background of density $b$ is a bounded step function with a fixed number of jumps. Its quadratic energy is $O(R^{2/3})=o(H)$. Indeed an interval of length $d=O(R)$ has energy $O((1+d)^{2/3})$ by the zero mean and the kernel decay, and we may use Cauchy–Schwarz for the positive form. Consequently the mean total discrepancy energy divided by $H$ is at most $\int_0^l F(z(t))dt+o(1)$ for a step profile of corrections. The notation uses the limiting interval endpoints.

\newpage

## 5. The linear energy on the finite arc

Take $R=D$, $u=D$, $b=L$, $\mu$ the particle measure. To construct the limits $M$ of Section 3, spread each particle except the last uniformly on its following gap, leaving it in place for zero gap, and leave the last in place. Denote the result by $\bar\mu$ and write $\bar\sigma=\bar\mu-b{\bf1}_{[0,D]}dx$. Distribution functions change by at most one. On a positive gap the new density is $1/d_i$, so the negative part of $\bar\sigma$ has density $g=(b-1/d_i)_+$ there. By (4)
$$
             \int g^2\,dx\le b\sum_i(b d_i-1)_+^2=O(D).
$$
Indeed only $d_i>1/b$ contribute. The negative mass is $O(D)$, and $\bar\sigma$ has total mass $N-bD=O(D)$, so its total variation is $O(D)$. This proves (7). Pass to a weak subsequential limit $M$ of the pushforward of $\bar\sigma/D$ under $x\mapsto x/D$. Integration by parts gives the same limit for $\sigma/D$ on smooth tests. The rescaled negative densities are bounded in $L^2[0,1]$.

### The change of occupied length

With $U_d={\bf1}_{[0,d]}dx$, define
$$
 J_N(x)=\int_0^x k_N(y)dy\qquad(0\le x\le N/2).
$$
By zero mean, kernel decay and the asymptotic in Section 2,
$$
 |J_N(x)|\le C(1+x)^{-1/3},\qquad
 J_N(x)\sim3c x^{-1/3}\quad(1\ll x\ll N),
$$
where the second range means $x\to\infty$, $x/N\to0$. Indeed integrate the negative tail from $x$ to $N/2$, first up to a large fixed multiple of $x$ and then bound the rest.

\newpage

On $[0,D]$ the flat potential is
$$
 V_D(x)=(k_N*U_D)(x)=J_N(x)+J_N(D-x).
$$
As $F_N'(d)=2J_N(d)$, $D/D_0\to1$ and $b(D-D_0)=-(N-bD)$, we have
$$
 \frac{b^2(F_N(D)-F_N(D_0))}{H}\longrightarrow-6c\,M([0,1]).
                                                                    \tag{14}
$$
Here and below $H=b D^{2/3}$. The minus one in the definition of $W$ comes precisely from this change of length.

The exact energy expansion is
$$
       E(\mu)=b^2 F_N(D)+2b\int V_D\,d\sigma+E(\sigma).
$$
Replacing $\sigma$ by $\bar\sigma$ in the integral costs $O(1)$ before the factor $2b$, since $\int|k_N|$ is bounded. At interior $t$,
$$
  2 D^{1/3} V_D(tD)\to W(t)+6c
$$
uniformly on compact subintervals and also in $L^2(0,1)$ by the displayed bound on $J_N$. Thus in the pairing with the negative densities we can use weak $L^2$ convergence along a further subsequence. For the positive part we obtain the lower bound by truncation at any fixed height, including at the ends. In detail, for any fixed truncation height, outside bounded physical neighborhoods of the ends the truncated weights converge uniformly to the truncated limiting weight. This follows from the asymptotic for $J_N$ along every diverging distance $o(N)$ and its positivity beyond a sufficiently large fixed distance in this range. In the bounded neighborhoods the original particle counts are uniformly bounded, as are the spread counts there. Even using the full $O(D^{1/3})$ weight on these neighborhoods costs $o(1)$ after division of the measure by $D$. The truncated limiting weight extends continuously to the endpoints by its upper cutoff.

\newpage

Consequently, taking the height to infinity after the limit and using (14),
$$
 \liminf\frac{E(\mu)-b^2 F_N(D_0)-E(\sigma)}H
                   \ge\int_{[0,1]} W\,dM.                       \tag{15}
$$
We interpret $W=+\infty$ at either end. The negative part gives a finite integral by the $L^2$ bound. If a positive limiting mass were at an endpoint the right side would be infinite.

For an upper comparison take any bounded step function $z$ with fixed partition of $[0,1]$ into intervals of positive lengths $l_j$. Put
$$
           d=\frac{N}{b+\int_0^1 z(t)\,dt}.
$$
Use the random grids of Section 4 on the corresponding subintervals of $[0,d]$. Choose integers $m_j=l_j d(b+z_j)+O(1)$ summing to $N$ by rounding and adjusting finitely many units. This fixes the correct particle number. Here $d$ is the chosen length of the background, which need not equal the distance between the first and last random labels. It satisfies $d/D\to1$.

The mean discrepancy from $b U_d$ has density $z(x/d)+o(1)$ uniformly. The calculation in (14) therefore applies with limiting total correction $\int z$, and the linear integral passes to the limit by the integrable majorant. Using (13) and minimality gives
$$
 \limsup\frac{E(\mu)-b^2F_N(D_0)}H
        \le\int_0^1\left(W(t)z(t)+F(z(t))\right)dt .             \tag{16}
$$
In particular the discrepancy energy is $O(H)$ by (15), also directly by the estimates for the negative part and bounded end neighborhoods.

\newpage

## 6. The linear energy in the edge problem

Here $R\to\infty$ after passage to a limiting edge measure $\nu$ on $[0,\infty)$. Write $b=b_R$. Spread it as before to obtain $\bar\nu$. From (4) we have
$$
 |\bar\nu-b\,dx|([0,s])\le C s(1+|\log(s/R)|),\qquad s\ge4.    \tag{17}
$$
Indeed with $b_s$ in place of $b$ the bound $Cs$ holds by charging each gap its full absolute error, and $|b_s-b_R|\le C|\log(s/R)|$. For bounded $s$ the mass of $\nu$ is bounded and the background costs $O(b)$. These estimates also prove (7) for each prefix of length between $2R$ and $3R$.

Choose a cut $u\in[2R,3R]$ such that
$$
             |\bar\nu-b\,dx|([u-s,u+s])\le C s\quad(0<s\le R).
$$
This follows by the interval maximal inequality on $[0,4R]$ and (17), as in the regular cut of the edge profile proof. Explicitly, the triples of a disjoint subfamily of any finite family of offending intervals cover their union. Their total length is bounded by a constant times the variation divided by the chosen threshold. A large enough threshold leaves a positive measure of cuts, and we may avoid every atom. The argument applies first to open violating intervals enlarged slightly if needed, using the measure restricted to $[0,4R]$.

Set $\mu=\nu|_{[0,u]}$, $\sigma=\mu-bU_u$, and
$$
                 \tau=(\nu-b\,dx)|_{(u,\infty)} .
$$
Take subsequences with $u/R\to l\in[2,3]$ and a weak limit $M$ for the rescaled restriction of $(\bar\nu-b\,dx)/R$ to the prefix. The difference between cumulative counts of original and spread measures is bounded by one, so again smooth tests give the same result for the original signed discrepancy.

\newpage

### The error from the distant tail

We need the improvement over the coarser estimate in which an entire factor of $b$ may be lost. Specifically
$$
                       \left|\int(k*\tau)\,d\sigma\right|=O(R^{2/3}).
                                                                    \tag{18}
$$
In distances $x,y$ on opposite sides of the cut, the cumulative discrepancies through $x$ on the prefix and $y$ on the tail have moduli bounded by
$$
 C(1+\min(x,R)),\qquad C(1+y)(1+\log_+(y/R)),
$$
respectively, by the regular cut, (17) and bounded cumulative spreading error. Extend the first cumulative function constantly beyond the prefix and use $\log_+ v=\max(0,\log v)$. Two integrations by parts with $k(x+y)$ bound the absolute value by
$$
 C\int_0^\infty\int_0^\infty
 \frac{(1+\min(x,R))(1+y)(1+\log_+(y/R))}
 {(1+x+y)^{10/3}}\,dx\,dy=O(R^{2/3}).
$$
For example group by $s=x+y$, bounding the numerator by $C(1+\min(s,R))(1+s)(1+\log_+(s/R))$ and integrating with the extra factor $s$. The decay justifies passage at infinity, or one can use the representation of $k(x+y)$ as the double integral of $k''$ over larger arguments. The same estimate holds if the prefix discrepancy is any bounded step density on this interval, by the same cumulative bound.

### Fixed half-line background

Set $V(x)=\int_0^\infty k(x-y)dy=\int_0^x k(y)dy$ for $x\ge0$. Thus
$$
 |V(x)|\le C(1+x)^{-1/3},\qquad V(x)\sim3c x^{-1/3}.
$$
After scaling, let $W(t)=6c t^{-1/3}$ for this section. Then
$$
              \frac{2b}{H}\int V\,d\sigma\ \to\ \int_0^l W\,dM .
                                                                    \tag{19}
$$

\newpage

Indeed spreading costs $O(1)$ in the unscaled pairing since $V$ has bounded variation. In a dyadic shell $s/2\le x\le s$ for $4\le s\le R$ the scaled absolute contribution of the spread discrepancy is at most
$C(s/R)^{2/3}(1+\log(R/s))$ by (17). Bounded $x$ costs $O(bR^{-2/3})$. This gives uniform control at zero, and elsewhere the scaled potential converges uniformly. In particular $M$ has no atom at zero and $W$ is integrable against $|M|$.

Use finite replacement on $[0,u]$ with any finite competitor $\mu'$ there. If $\sigma'=\mu'-bU_u$, the energies to compare, with their common terms omitted, are
$$
 \begin{aligned}
 {\cal J}(\sigma)&= E(\sigma)+2b\int V\,d\sigma
                              +2\int(k*\tau)\,d\sigma,\\
 {\cal J}(\sigma')&= E(\sigma')+2b\int V\,d\sigma'
                              +2\int(k*\tau)\,d\sigma'.
 \end{aligned}
$$
Indeed $bU_u$ and the true exterior population give exactly the field $bV+k*\tau$. Thus ${\cal J}(\sigma)\le{\cal J}(\sigma')$. There is no energy of an infinite background in this comparison.

As before, on each interval of a fixed step partition use an independently shifted grid of density $b+z_j+o(1)$. Use proportional endpoints in $[0,u]$ tending after scaling to the step endpoints in $[0,l]$. Round the counts independently since the replacement may change their sum. Its mean discrepancy is a bounded step density, so the tail term costs $O(R^{2/3})$ by (18). Equations (13), (18) and (19) give
$$
 \limsup\frac{{\cal J}(\sigma)}H\le\int_0^l(Wz+F(z))\,dt,\qquad
 \lim\frac{{\cal J}(\sigma)-E(\sigma)}H=\int_0^l W\,dM.          \tag{20}
$$
This also bounds $E(\sigma)/H$.

\newpage

## 7. Selection of the density

Use the appropriate $W,l,A$ in each case. Denote by $J$ the limit along any further converging subsequence of the normalized energy in (16) or (20). It is bounded on both sides by the preceding estimates. The lower bound (8) and the two linear comparisons yield
$$
 J\ge \int_0^l(1+a z) F(z)\,dt+\int_{[0,l]}(W-a F(z))\,dM
                                                                    \tag{21}
$$
for continuous $z$. The upper bound is $J\le\int_0^l(W z+F(z))dt$ for bounded step functions. Also $\int W\,d|M|<\infty$ by (15) or (19).

Write $Z=a^{-1}\log(aA/W)$ in either case. This is the unique minimizer of the scalar expression $Wz+F(z)$. Truncate from below at $-B$ and extend continuously to any singular endpoint at this truncated value. Use these tests in (21) and use step approximations to the same functions in the upper bound. On passing to the limit $B\to\infty$ the bounds coincide, so
$$
                     J=\int_0^l W(Z+1/a)\,dt .
$$
Here $aF(\max(Z,-B))\le W$, and $W(1+|\log W|)$ is integrable in length. These bounds justify the two limits. In the finite problem $H/(L D_0^{2/3})\to1$, giving (2).

Now perturb the truncated functions in (21) by $\epsilon f$ with $f$ continuous, then let $B\to\infty$. The same domination applies for bounded $\epsilon$. Equality at zero and both signs of $\epsilon$ force zero first derivative, namely
$$
                    a\int W f\,dM-a\int W f Z\,dt=0 .
$$
The weight is bounded below by a positive constant and neither measure charges its singular endpoints. Hence $dM=Z(t)dt$. With (6) this gives exactly the functions in (1) and (3).

\newpage

### Uniform interval counts

Weak convergence of signed measures alone would allow opposite concentrated masses to cancel across an interval endpoint. In the finite problem the negative densities have the uniform $L^2$ bound of Section 5. Thus every subsequential weak limit of the negative parts is nonatomic. The signed limit just identified is nonatomic, so the same holds for the positive parts.

For the edge problem the needed nonconcentration follows from the estimate used to prove (4). For clarity, we detail the deduction. On the prefix used in Section 6 take $\Lambda=b-C_0$ with fixed $C_0>0$. For every gap starting at $x_i\le R$ we have
$$
 \sum_{x_i\le R}\min\{(\Lambda d_i-1)_+,1\}^2
                   \le C+C e^{-a C_0}R/b                       \tag{22}
$$
for sufficiently large $R$, with $C$ independent of $C_0$. Indeed [the sampling bound](https://github.com/JD-AI-Research-Labs/physics-commons-pc91309/blob/34897649c6376870c48497b0467f7b6f08da07f2/sampling.md) applied to $\sigma$ bounds the squared samples by
$C\Lambda^{-7/2}e^{a\Lambda}E(\sigma)$.
Here samples are at $x_i+\min(d_i/2,3/(4\Lambda))$ for gaps of length at least $1/\Lambda$, with the test
$\cos^2(\pi y)/(y^2-1/4)$ scaled by $\Lambda$. On the positive point measure each sample bounds the required truncated excess from below up to a fixed factor. The flat background has total squared sample cost $O(1)$ by the zero integral and quadratic decay of the test, summing inverse squared distances in mesh units to both ends since the sample sites are separated by at least $1/\Lambda$. This proves (22) by $E(\sigma)=O(H)$ and (6). The same argument applies through $3R/2$ since $u\ge2R$ and all gaps are bounded.

\newpage

Through $3R/2$ the positive excesses at density $\Lambda$ have sum at most
$$
                    C R e^{-aC_0/2}+o_{C_0}(R).
$$
For $d_i\le2/\Lambda$ use Cauchy–Schwarz in (22) and the $O(bR)$ gap count. For larger gaps use the bound $d_i=O(1)$, which costs at most $O(b)$ per unit contribution in (22). Thus on any interval of scaled length $\delta$ in $[0,3/2]$ the negative mass of the spread discrepancy divided by $R$ is at most
$$
               C_0\delta+C e^{-aC_0/2}+o_{C_0}(1).
$$
Indeed lowering $b$ by $C_0$ reduces this density by at most $C_0$. Taking $C_0$ large and then $\delta$ small excludes atoms at every point of $[0,1]$ in a weak limit of these negative parts. The positive parts have the same property by the signed limit.

In both settings take further subsequences on which the two parts converge separately. Convergence of their distribution functions is uniform on the required interval by monotonicity and continuity of the limits there, using the measures on the full real line extended by zero. Thus signed masses converge uniformly on all subintervals of $[0,1]$, also with closed endpoints. The bounded spreading error divided by $R$ tends to zero. The argument applies along every sequence of minimizers or edge profiles, proving uniformity in (1) and (3).


\newpage

## 8. Local spacing across a growing number of labels

The sharpness of the lower bound gives information on distances of order one in the scaled coordinate, much smaller than the intervals tested in (1) and (3).

In the two settings use $R=D$ or the edge radius, and the respective $b,Z$ from Section 7. Fix $0<r<s<1$ and $C>0$. Put $I=\{i:rR\le x_i\le sR\}$ and $q_i=b+Z(x_i/R)$. Then
$$
 \max_{1\le m\le C b}
      \frac1{bR}\sum_{i\in I}
            \left|q_i(x_{i+m}-x_i)-m\right|\longrightarrow0 .       \tag{23}
$$
The maximum is over integers and the referenced labels exist for large $R$ by the count estimates. In particular for $m$ comparable to $b$ the mean absolute distance error relative to $m/q_i$ is $o(1/b)$, smaller than a typical single spacing. The density correction matters at this precision.

### Off-diagonal terms

We first prove convergence in proportion of labels, uniformly in $m$. Split $I$ into consecutive blocks of $n=\lceil Cb\rceil+1$ starting labels and discard the last incomplete block for this step. Extend each block forward to twice its size, so every tested pair from that block is included. The extensions have bounded overlap and all labels lie in a fixed compact subinterval of $(0,1)$ in the $t$ coordinate by the uniform gap bound. There are order $R$ blocks.

In this larger interior range we have
$$
 \sum |b d_i-1|=O(R),\qquad \#\{i:b d_i>5/4\}=o(R).
$$
For the finite case use (4), Cauchy–Schwarz and $|bD-N|=O(D)$. For the edge case use (4) and (22) with a fixed $C_0$. Thus at cost $O(R/K)+o(R)$ blocks we can require the sum of absolute deviations on an extended block to be at most a fixed large $K$, and all $bd_i\le5/4$. Call these blocks good. Their physical lengths are bounded uniformly as $R$ grows.

\newpage

For a good extended block $B$ with first label $h$, use $q=q_h$ and write
$$
       T_B=\sum_{i<j\ \text{in }B}
            \left(\frac{\sin(\pi q(x_j-x_i))}
                       {\pi q(x_j-x_i)}\right)^2 .
$$
The summand at coincidence is one. We claim
$$
                         \sum_{B\ {\rm good}}T_B=o(R).             \tag{24}
$$

Indeed (12) remains valid with the additional nonnegative term
$$
 \sum_{i\ne j}\chi(x_i)\chi(x_j)Q_{b+z_*}(x_i-x_j)
$$
on its right for the chosen patch correction $z_*$. Use the line value also on the circle. By equality in Section 7 the sum of all these additional terms divided by $H$ has arbitrarily small limit superior when the lower tests approach $Z$. More explicitly, truncate $Z$ from below, approximate by the fixed smooth partitions of Section 3, then take $R\to\infty$ at each fixed choice. The limit superior is bounded by the difference between the final energy limit and the corresponding partition version of (21). This difference tends to zero by Section 7.

On every patch meeting the interior blocks, take $|b+z_*-q|\le\epsilon$ by using sufficiently high truncation and sufficiently fine fixed patches, and then large $R$. By (9), $C_{b+z_*}\ge c_1 H/R$ on these patches for a fixed $c_1>0$. The rational factor in $Q$ is bounded below on the block lengths. For any tested separation $y\ge0$, the squared sinc for $q$ is bounded by a constant times that for $b+z_*$ plus $O(\epsilon^2/b^2)$ by the Lipschitz bound on sine. There are $O(b^2)$ pairs per block. The sum over patches of $\chi(x_i)\chi(x_j)$ tends uniformly to one for such pairs by smoothness. Thus bounded overlap gives (24) on letting the partition error and $\epsilon$ go to zero.

\newpage

### Lifting the phases

The sine alone cannot distinguish an integer error. We give the details of how the pair estimate removes that ambiguity.

On one good extended block put
$$
            v_i=q x_i-i,\qquad f_i=\exp(2\pi i_{\rm c} v_i),
            \qquad i_{\rm c}=\sqrt{-1}.
$$
Since $q(x_j-x_i)\le C_K(j-i)$, we have
$$
         \sum_{i<j}\frac{|f_i-f_j|^2}{(j-i)^2}\le C_K T_B .
$$
For any nonempty subinterval $J$ of consecutive indices the mean $f_J$ therefore satisfies
$$
 \frac1{|J|}\sum_{i\in J}|f_i-f_J|^2
       =\frac1{|J|^2}\sum_{i<j\ \text{in }J}|f_i-f_j|^2
       \le C_K T_B.
$$
In particular every $|f_J|^2\ge1-C_K T_B$. When $T_B$ is small, neighboring interval means obtained by changing either endpoint by one differ by $O_K(\sqrt{T_B})$, by the last estimate on the larger interval and the fact that the smaller contains at least half its indices.

View the intervals $[i,j]$ as vertices of the triangular grid $i\le j$. Include edges between neighboring vertices as above and also along the boundary between consecutive singleton intervals. The latter means are also close by passing through the interval of size two. After normalizing all means to modulus one, lift their arguments in turns using the shortest differences on edges. This is consistent once $T_B$ is small. Indeed each elementary square and each triangle against the singleton boundary has total increment an integer of magnitude less than one. These faces fill the triangle, so the increments around every loop vanish.

On the singletons the lifted values are $v_i$ up to a common integer. To see this, every adjacent $q d_i$ lies in $[0,1.4]$ for large $R$. The sinc squared has only one zero there, at one. Thus all adjacent $q d_i$ are uniformly close to one for small $T_B$, so the true differences $v_{i+1}-v_i$ already use the shortest lift.

\newpage

Fix a small $\eta>0$. Except for at most $C_K T_B |B|/\eta^2$ indices in this block, every interval $J$ containing the index has $|f_J-f_B|\le\eta$. Indeed apply the interval maximal bound to $|f_i-f_B|^2$, using the mean square estimate for $B$ and disjoint intervals with their triples. If both indices $i<j$ are outside that exceptional set, go from $[i,i]$ through $[i,j]$ to $[j,j]$ by increasing the right endpoint and then the left. Every mean on this path is in the disk of radius $\eta$ about $f_B$. The lifted endpoint difference thus has magnitude $O(\eta)$, since a single continuous argument works in the disk.

By (24) the blocks with $T_B$ above any fixed small threshold number $o(R)$. In the others, the exceptional indices total $o(bR)$ for fixed $\eta,K$. For any fixed shift $m$ each exceptional index spoils at most two starting indices in a block. Also $|q_i-q_h|=o(1)$ there by the bounded physical lengths. Letting $\eta$ decrease and $K$ increase gives convergence in proportion uniformly over the indicated $m$.

### From proportion to mean

Write $e_i=q_i(x_{i+m}-x_i)-m$. Uniformly for $m\le Cb$,
$$
 \sum_{i\in I}e_i
   =m\left(\sum_{i\in I}q_i d_i-|I|\right)+O(b^3)=o(bR).
$$
Indeed for a shift by at most $m$ we lose $O(m)$ boundary terms, each $O(b)$ by the gap bound, and changing the interior coefficients costs $O(m/R)$ per unit length by smoothness of $Z$ there. Sum over the $m$ shifts. The expression in parentheses is $o(R)$ by (1) or (3) and direct integration of $b+Z(x/R)$ over the gaps, with bounded gap lengths and endpoint error $O(b)$.

\newpage

The positive parts of the errors are uniformly integrable in label average. In detail, for a set $S\subset I$ of $o(bR)$ starting indices, bound
$$
 \sum_{i\in S}(e_i)_+
   \le \sum_{i\in S}\sum_{j=i}^{i+m-1}
                      \big((b d_j-1)_++C' d_j\big).
$$
In the finite case the terms $(b d_j-1)_+$ have total squared sum $O(R/b)$ by (4), so Cauchy–Schwarz on each shift gives $o(R)$ per shift. Also $d_j\le (1+(b d_j-1)_+)/b$, giving the same conclusion.

In the edge case first use density $b-C_0$ as at the end of Section 7. The positive excess sum over any one shift is at most $C R e^{-a C_0/2}+o_{C_0}(R)$ at that lower density. On the same shift the sum of $d_j$ is at most this bound plus $|S|$, all divided by $b-C_0$, hence is $o(R)$ for fixed $C_0$. This covers both the extra $C'd_j$ and the cost of restoring $C_0$. Now take $C_0$ large. In either case the full double sum is $o(bR)$. Convergence in proportion shows that the positive errors sum to $o(bR)$, and the signed estimate gives the same for the negative errors. This proves (23).

## 9. Scope

The new terms describe the number of labels through a fraction of the bunch and through a large distance on the limiting half-line. The spacing result controls fixed physical distances in label average. A fixed finite group of exceptional labels could be invisible at these precisions. For example (23) does not supply the exponentially precise matches of long consecutive blocks in [Damböck’s conditional criterion](https://github.com/JD-AI-Research-Labs/physics-commons-pc91309/blob/34897649c6376870c48497b0467f7b6f08da07f2/blocks.md). Selection of the terminal spacing remains open.

The supporting scripts check constants, Fourier calculations and finite phase arrays. The proof uses no numerical optimization and makes no initial assumption that individual local gaps agree with a lattice.
