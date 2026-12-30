# Can two dwell times suffice for a noisy qubit?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A qubit experiences pure dephasing from a single random telegraph source. Ideal instantaneous $\pi$ pulses reverse the sign of the frequency shift. Regular alternation is a natural strategy, but a sensor that also has to retain a static signal may value the two signs differently. We compare entire pulse periods using their long-time conditional coherence.

## Model

Use time units in which the classical states $+1,-1$ switch out at rates $1-\eta,1+\eta$, respectively, with $0\le\eta<1$. For a fixed noise amplitude $v>0$ the phase accumulates at rate $v$ times the source state times the current modulation sign. Write
$$
 A=\begin{pmatrix}
       \eta+iv &\sqrt{1-\eta^2}\\
       \sqrt{1-\eta^2}&-\eta-iv
    \end{pmatrix},\qquad E(t)=e^{tA}.
$$
A period consists of $N$ positive pairs of times $(a_j,b_j)$. Each pair spends $a_j$ with positive modulation and $b_j$ with negative modulation, with a pulse at each change, including the end of the period. Set
$$
   X=\sum_j a_j,\quad Y=\sum_j b_j,\quad
   U=E(b_N)^* E(a_N)\cdots E(b_1)^* E(a_1).
$$
The physical conditional coherence propagator for one period is similar to $e^{-X-Y}U$. Thus its slowest exponential attenuation per period, in logarithmic units, is $X+Y-\log\rho(U)$ where $\rho$ denotes spectral radius. We derive this formula in Section 2.

Define
$$
            z=\sqrt{1-v^2+2i\eta v},\qquad
            \alpha=\operatorname{Re}z,\quad \beta=\operatorname{Im}z
$$
with both parts nonnegative. The attenuation rate without pulses is $1-\alpha$. In this model $\alpha<1$, since $(1-v^2)^2+4\eta^2v^2<(1+v^2)^2$.

\newpage

# 1. Question and results

Choose reference attenuation rates $1-p,1-q$ satisfying
$$
                         \alpha<p,q<1 .
$$
Define the advantage over the two references per pulse pair by
$$
       G_N=\frac{\log\rho(U)-pX-qY}{N}.
$$
The reference log loss $(1-p)X+(1-q)Y$ is a linear combination of the duration $X+Y$ and the signed duration $X-Y$ that controls response to a static signal. One interpretation of the supremum of $G_N$ is the largest added log loss per pulse pair that a sequence can tolerate while still meeting this weighted comparison.

**Is it true that for all $0<\eta<1$, $v>0$, $\alpha<p,q<1$**
$$
        G_N\ \le\ \sup_{a,b>0}
            \bigl[\log\rho(E(b)^*E(a))-pa-qb\bigr]           \tag{1}
$$
**for every period and every positive choice of its dwell times?**

The right side compares with the best repeated pair. Its two times may differ.

## Results for review

**Theorem 1.** For $\eta=0$ inequality (1) holds. There is a unique best pair, given by a scalar quadrature, and every maximizing period repeats it. This includes the oscillatory regime $v>1$.

**Theorem 2.** For each $0<\eta<1$, $v>0$ and $\alpha<p<1$ the conclusion holds at $q=p$ and in an open neighborhood in the full parameter space. At equality of rates the best pair has equal times. A single strictly decreasing branch of the derivative of a scalar function determines these times, including for large $v$.

**Theorem 3.** Section 8 certifies four more families of parameter values where (1) holds strictly except for the maximizing pair repeated. Their rates differ and we give the maximizing times explicitly. These examples use two inner products, one for each kind of switching point. Section 9 also certifies four small rectangles of prescribed rates.

\newpage

# 2. Conditional coherence

Let $\xi_t=\pm1$ be the classical source and $y(t)=\pm1$ the prescribed sign. For initial probabilities on the source states let
$$
   c_j(t)=\mathbb E\left[
      \exp\left(iv\int_0^t y(s)\xi_s\,ds\right){\bf1}_{\xi_t=j}\right].
$$
On an interval of sign $y$ the forward equation with the phase term is
$$
   \dot c=\left[
       \begin{pmatrix}
       \eta-1&1+\eta\\1-\eta&-1-\eta
       \end{pmatrix}
         +ivy\begin{pmatrix}1&0\\0&-1\end{pmatrix}\right]c .
$$
Changing coordinates by dividing each component by the square root of its stationary probability $(1\pm\eta)/2$ symmetrizes the off-diagonal entries. The two generators become $-I+A$ and $-I+A^*$ as stated. See [1, Section II A] for a treatment of pure dephasing under pulse sequences for a single asymmetric source.

The spectral radius gives the exponential rate of the norms of iterates, with the standard $n$th root limit for matrix powers. We optimize this conditional rate. It need not describe a particular scalar measurement with vanishing overlap on a slow mode. Exponential rates ignore any polynomial factors at a multiple eigenvalue. Since $A^2=z^2 I$, the source with constant modulation has the rate stated on the first page.

## Pair formula and existence

The determinant of $E$ is one, and
$$
           E(t)=I\cosh(zt)+A\frac{\sinh(zt)}z ,
$$
using the continuous limit for $z=0$. Half the trace of one pair is
$$
  \cosh(za)\cosh(\bar z b)
     +(1+v^2)\frac{\sinh(za)}{z}\frac{\sinh(\bar z b)}{\bar z}.
$$
The two eigenvalues have product one. As either time tends to infinity the objective tends to minus infinity, by $\|E(t)\|\le C(1+t)e^{\alpha t}$. It is nonpositive on the axes. It is positive for equal small times $t$, since $\log\|E(t)\|=t+O(t^2)$ by the largest eigenvalue of the Hermitian part of $A$. This proves interior attainment on the right of (1). Here and below an unqualified norm is Euclidean.

\newpage

# 3. Equal source switching rates

Suppose $\eta=0$. Diagonalize the real off-diagonal part of $A$ by the orthonormal sum and difference basis. Multiplying the second basis vector by $i$ makes the two generators real,
$$
             \begin{pmatrix}1&-v\\ v&-1\end{pmatrix}
                    \quad\text{and its transpose}.
$$
Represent a nonzero real solution by its log radius $r$ and direction $\theta$ modulo $\pi$. For sign $\sigma$ the equations are
$$
           r'=\cos(2\theta),\qquad
           \theta'=\sigma v-\sin(2\theta).                   \tag{2}
$$
A period with nonpositive advantage already satisfies strict inequality. For positive advantage the real period matrix of determinant one has a real eigenvalue of modulus greater than one. Follow its line over a period. The change in $r$ is then $\log\rho(U)$.

## An invariant interval when $v\le1$

Put $\theta_0=\tfrac12\arcsin v$. The interval $[-\theta_0,\theta_0]$ is invariant. The period map takes it into its interior because both signs occur. It has a fixed direction there by continuity. On this interval $r'\ge\alpha$, with strict inequality in the interior. This fixed line therefore realizes the spectral radius, so we may use it for the calculation.

In the interior, a positive interval increases $\theta$ and a negative interval decreases it. During a period the forward and backward counts of passages across a given direction agree except at endpoints of pieces. Denote their common value by $m(\theta)$, between zero and $N$. By changing variable separately in (2), the total advantage is
$$
        N G_N=\int m(\theta)W(\theta)\,d\theta,\qquad
        W(\theta)=\frac{\cos(2\theta)-p}{v-\sin(2\theta)}
                    +\frac{\cos(2\theta)-q}{v+\sin(2\theta)} .        \tag{3}
$$

\newpage

## A rotating direction when $v>1$

Here the two speeds have opposite signs everywhere on the projective circle. First remove as many full turns as possible inside each individual time interval. For either sign, a full turn costs time $\pi/\sqrt{v^2-1}$ and its matrix is $-I$, by the exponential formula. It contributes zero radial growth with strictly positive time charge.

On the residual arcs let $m_+,m_-$ be the two passage counts. Their difference is a constant integer almost everywhere. This is the degree of the closed path of directions. The constant excess of one count contributes the corresponding number of entire turns to the integrals, again giving a nonpositive advantage. With $m=\min(m_+,m_-)$, the right side of (3) on the full circle consequently gives an upper bound. Each residual arc has length below $\pi$ in direction, so $m\le N$.

## Attainment and equality

In both cases the positive set of $W$ is a single proper open arc $(l,u)$ around zero. Indeed the sign is the sign of
$$
       2v\cos(2\theta)-(p-q)\sin(2\theta)-v(p+q).
$$
This is positive at zero. On the invariant interval it is negative at both ends since $p,q>\alpha$. On the full circle it is negative at $\pi/2$. It has at most two zeros on a projective period.

Thus $G_N\le\int_l^u W(\theta)\,d\theta$. This is realized on one pair by traversing that arc forwards and back, with times
$$
          a=\int_l^u\frac{d\theta}{v-\sin(2\theta)},\qquad
          b=\int_l^u\frac{d\theta}{v+\sin(2\theta)}.
$$
The resulting eigenline gives an expanding multiplier since the advantage is positive, so it realizes the spectral radius. Equality requires no removed turns or excess passages, and $m=N$ on this arc and zero off it, up to null sets. Each of the $N$ passages of each sign must therefore traverse the entire arc with the stated endpoints. This proves Theorem 1.

\newpage
# 4. Asymmetric source, equal references

Assume $0<\eta<1$ throughout the rest of the note. Both $\alpha$ and $\beta$ are strictly positive. Write
$$
        L(t)=\log\|E(t)\|,\qquad
        c=\frac12\left(1+\frac{1+v^2}{|z|^2}\right)>1.
$$
Since the singular values are reciprocal, the exponential formula gives
$$
    \cosh(2L)=\tfrac12\operatorname{tr}(E^*E)
           =c\cosh(2\alpha t)-(c-1)\cos(2\beta t).           \tag{4}
$$
In particular $L$ is smooth for $t>0$, with distinct singular values.

For $p=q$ one immediately has
$$
         G_N\le 2\max_{t>0}(L(t)-pt),
$$
by the product norm bound. A maximizing time repeated for both signs attains the right side, by the definition of singular value.

## A strict maximum

We need more than existence in order to allow different reference rates. Put $\tau=\pi/(2\beta)$. We prove
$$
        0<t<\tau,\quad L'(t)\ge\alpha
                        \quad\Longrightarrow\quad L''(t)<0 . \tag{5}
$$
Here $L'(0+)=1$. At $t=\tau$ one has $L'(\tau)<\alpha$. In fact
$$
          L(t)\le R(t)=\operatorname{arcosh}(\sqrt c\,\cosh(\alpha t)),
$$
by (4), with equality at $\tau$, and $R'(t)<\alpha$. This bound also excludes all times after $\tau$ for $p>\alpha$.

Consequently (5) implies that $L(t)-pt$ has a unique maximizing time $t_*$, in $(0,\tau)$ with $L'(t_*)=p$ and $L''(t_*)<0$. Indeed the derivative can cross the level $p$ only downwards. This proves the equal-reference assertion including uniqueness of every dwell time.

\newpage

# 5. Proof of the curvature bound

Use
$$
    C=\cosh(2\alpha t),\quad S=\sinh(2\alpha t),\qquad
    D=\cos(2\beta t),\quad T=\sin(2\beta t).
$$
Write $F=cC-(c-1)D$ and $B=c\alpha S+(c-1)\beta T$. Thus $L'=B/\sqrt{F^2-1}$. If $L'\ge\alpha$, expanding the squares gives
$$
 \begin{aligned}
 0\le\frac{B^2-\alpha^2(F^2-1)}{c(c-1)}
   ={}&2\alpha[\alpha(CD-1)+\beta ST]\\
      &+(1-1/c)(\alpha^2+\beta^2)T^2 .
 \end{aligned}
$$
Replace $1-1/c$ by one. This strictly increases the right side at every point of $(0,\tau)$ and factors as $(\alpha S+\beta T)^2-\alpha^2(C-D)^2$. Hence
$$
                   \alpha S+\beta T>\alpha(C-D).             \tag{6}
$$
A second expansion gives
$$
  L''=\frac{2c(c-1)}{(F^2-1)^{3/2}}
       \left[(\alpha^2+\beta^2)(C-D)
        -F\bigl((\alpha^2-\beta^2)(CD-1)+2\alpha\beta ST\bigr)\right].
$$
To read the sign set
$$
  x=\tanh(\alpha t),\quad y=\tan(\beta t),\quad
  \lambda=\beta/\alpha,\quad
  \phi=\arctan(y/x),\quad \psi=\arctan\lambda .
$$
The two ratios $(CD-1)/(C-D)$ and $ST/(C-D)$ are $\cos(2\phi)$ and $\sin(2\phi)$ by the double-angle formulas. Thus $L''$ has the sign of
$$
                      1-F\cos(2(\phi-\psi)).
$$
Here $0<\phi-\psi<\pi/2$ since $y>\beta t$ and $x<\alpha t$. Since $F>C=(1+x^2)/(1-x^2)$ it suffices to prove $\tan(\phi-\psi)<x$.

\newpage

## Finishing the trigonometric estimate

The target and (6) in these coordinates read, respectively,
$$
              y-x^2<\lambda x(1+y),\qquad
              y^2-x<\lambda y(1+x).                          \tag{7}
$$
If $xy\ge1$, the second implies the first by
$$
      (y^2-x)x(1+y)-(y-x^2)y(1+x)=(x^2+y^2)(xy-1).
$$

If $xy<1$, use $\lambda=\arctan y/\operatorname{artanh}x$ and
$$
       \frac{x}{\operatorname{artanh}x}>1-x^2 .
$$
For $0<y\le1$, $\arctan y>y/(1+y)$ by differentiation. Hence $\lambda x(1+y)>y(1-x^2)\ge y-x^2$.

For $y>1$, one has $\arctan y>3y/(2(1+y))$. The difference is positive at one and in the limit at infinity, with derivative changing sign only from positive to negative on this interval. Thus
$$
          \lambda x(1+y)>\tfrac32 y(1-x^2)
                          \ge y(1-x^3)>y-x^2 .
$$
This proves (7) and completes the proof of (5).

# 6. A two-norm test

For a positive definite Hermitian matrix $M$ write $\|x\|_M^2=x^*Mx$. For two such matrices $M_1,M_2$, let
$$
  L_+(t)=\log\|E(t)\|_{M_1\to M_2},\qquad
  L_-(t)=\log\|E(t)^*\|_{M_2\to M_1}.
$$
A period always satisfies
$$
      N G_N\le\sum_j[L_+(a_j)-pa_j+L_-(b_j)-qb_j].           \tag{8}
$$
In an optimal repeated pair, it would be useful for these two one-variable maxima to be attained on the same two vectors that generate the expanding mode of the pair. We now construct forms that make this possible.

\newpage
## Adapting the forms to one pair

Fix a pair $(a,b)$ and write
$$
     J=E(a),\quad K=E(b)^*,\qquad
     P=KJ,\qquad g(a,b)=\log\rho(P).
$$
Suppose $P$ has an eigenvalue $\lambda$ with $|\lambda|>1$. It is simple and strictly dominant. Take right and left eigenvectors $x,u$ with
$$
            Px=\lambda x,\quad u^*P=\lambda u^*,\quad
                   x^*x=1,\quad u^*x=1 .
$$
Set
$$
            n=\|Jx\|,\quad y=Jx/n,\quad w=nK^*u/\bar\lambda.
$$
Then $w^*y=1$ and $w^*J=nu^*$. By left and right eigenvector differentiation,
$$
         g_a=\operatorname{Re}(u^*Ax),\qquad
         g_b=\operatorname{Re}(w^*A^*y).                     \tag{9}
$$
Take $p=g_a,\ q=g_b$, so the pair is stationary. Define
$$
    d=(g-pa-qb)/2,\quad r=\log n-pa-d ,
$$
and introduce
$$
 \begin{aligned}
             M_1&=e^r uu^*+e^{-r}(I-xx^*),\\
             M_2&=e^{-r}ww^*+e^r(I-yy^*).
 \end{aligned}                                               \tag{10}
$$
They are positive definite of determinant one, seen in orthonormal bases beginning with $x$ and $y$, respectively.

Provided $p,q>\alpha$ and $d>0$, the log norms of $J,K$ between these spaces are
$$
                    L_+(a)=pa+d,\qquad L_-(b)=qb+d .
$$
Indeed $J$ takes $x$ to $ny$ and $J^*M_2Jx=n^2e^{-2r}M_1x$. Thus $x$ realizes a singular value $ne^{-r}=e^{pa+d}>1$. It is the larger one since the two singular values have product one. Similarly $Ky=\lambda x/n$, so $y$ realizes $|\lambda|e^r/n=e^{qb+d}>1$.

\newpage

In particular $g(a,b)=L_+(a)+L_-(b)$. With the forms now fixed the right side majorizes $g$ at all other pairs by the operator norm. The functions are smooth near the given pair by simplicity. First derivatives therefore agree,
$$
                L_+'(a)=p,\qquad L_-'(b)=q .                 \tag{11}
$$
If each adjusted function $L_+(t)-pt$ and $L_-(t)-qt$ has strict global maximum over $t\ge0$ $d$ at its indicated time, then (8) gives (1) with equality only for repetitions of $(a,b)$, at value $2d$.

# 7. Persistence for unequal rates

Suppose the preceding strict test succeeds at parameters with $\alpha<p,q<1$, and the two second derivatives at the maximizing times are strictly negative. Then (1) and uniqueness persist on an open neighborhood in $(\eta,v,p,q)$.

Indeed the Hessian of $g-pa-qb$ in the times is bounded above in quadratic form by the diagonal matrix of those second derivatives, using the majorization with equality. It is negative definite. The implicit function theorem continues the stationary pair for all nearby parameters. Its eigenvalue and eigenvectors can be chosen smoothly locally by simplicity, so (9)–(11) apply with forms varying continuously and smoothly. The two second derivatives stay strictly negative throughout fixed small time neighborhoods, preserving the strict maxima there.

To see global persistence, the formula for $E$ gives a uniform bound $L_\pm(t)\le \alpha t+C$ near these parameters. The forms remain uniformly equivalent to the Euclidean one and $|z|$ stays away from zero. Since $p,q$ stay strictly above $\alpha$, sufficiently large times are excluded uniformly. On the remaining compact set outside the small neighborhoods use strictness, including comparison at $t=0$, and continuity.

For $p=q$ take $(a,b)=(t_*,t_*)$ from Section 4. In that case $P=J^*J$, $u=x$, $w=y$, $r=0$ and the two forms are the identity. Stationarity holds by the Euclidean upper bound with equality, and Section 4 gives the strict curvatures and global inequalities. This proves Theorem 2.

\newpage

# 8. Four asymmetric examples

For each row of the table below use the indicated $\eta,v,a,b$ as exact decimal inputs. Define the rates $p,q$ by (9), using the dominant eigenvalue of the indicated pair. The last three columns give approximations.

| $\eta$ | $v$ | $a$ | $b$ | $p$ | $q$ | $2d$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.4 | 1.5 | 0.6 | 0.5 | 0.63080 | 0.93508 | 0.15579 |
| 0.2 | 1.2 | 0.9 | 0.7 | 0.57060 | 0.85416 | 0.28997 |
| 0.3 | 0.7 | 1.5 | 1.0 | 0.80457 | 0.89238 | 0.21158 |
| 0.5 | 1.0 | 1.2 | 0.9 | 0.73177 | 0.85080 | 0.25340 |

**Theorem 3.** For each row $\alpha<p<q<1$ and the best advantage over all periods equals $2d>0$, attained only by repeating $(a,b)$. Moreover (1) and uniqueness hold throughout an open neighborhood of the corresponding $(\eta,v,p,q)$.

## Scalar checks

Use first $Z=A$, $z_0=z$, $M=M_1$, $N=M_2$, $p_0=p$, $t_0=a$, and then $Z=A^*$, $z_0=\bar z$, $M=M_2$, $N=M_1$, $p_0=q$, $t_0=b$. In either case the corresponding log norm $L_0$ satisfies
$$
 \begin{aligned}
       F(t)&=\cosh(2L_0(t))
         =\tfrac12\operatorname{tr}(M^{-1}e^{tZ^*}N e^{tZ})\\
       &=c_1\cosh(2\alpha t)+c_2\sinh(2\alpha t)
                +c_3\cos(2\beta t)+c_4\sin(2\beta t).
 \end{aligned}                                               \tag{12}
$$
The first equality uses the unit determinants. For the coefficients put $W=Z/z_0$ and $[X,Y]=\operatorname{tr}(M^{-1}X^*NY)/2$. Direct expansion gives
$$
 c_1=\tfrac12([I,I]+[W,W]),\qquad
 c_3=\tfrac12([I,I]-[W,W]),\qquad
 c_2+i c_4=[I,W]\ \text{or}\ \overline{[I,W]} .
$$
Specifically take the conjugate for $z_0=z$ and the unmodified value for $z_0=\bar z$.

\newpage

## Certifying the maxima

It suffices to check positivity away from $t_0$ of
$$
                  D(t)=\cosh(2p_0 t+2d)-F(t).
$$
Here $p_0t+d>0$ for $t\ge0$. By (11), $D(t_0)=D'(t_0)=0$ exactly. Around $t_0$ certify $D''>0$ throughout a closed interval of positive radius. This also proves strict negative curvature of $L_0$ at $t_0$ by the chain rule. In the tail $t\ge T$ use
$$
         \tfrac12\exp(2d+2(p_0-\alpha)T)>
                       |c_1|+|c_2|+|c_3|+|c_4| .
$$
Then $D>0$ there by comparison with $e^{2\alpha t}$. On each remaining interval $I_0$ with midpoint $m_0$ use the mean value enclosure
$$
                D(m_0)+D'(I_0)(I_0-m_0).
$$

The supplied **verify.py** uses Arb real and complex balls at 256-bit precision. With $P$ as in Section 6 it computes the projector
$$
             Q=(P-\lambda^{-1}I)/(\lambda-\lambda^{-1}),
$$
normalizes its first column as $x$ and takes $u=Q^*x$. It checks $|\lambda|>1$, the strict inequalities on the rates and $d$, the curvature neighborhoods, the tail comparisons and the compact part by bisection. In all there are 390 intervals in those compact parts. Arithmetic enclosures of $D(t_0)$ and $D'(t_0)$ must contain zero as consistency checks. The exact identities used here follow analytically from the construction.

This proves Theorem 3 by Sections 6 and 7. The argument provides sufficient tests for a repeated pair. We do not know that every optimal pair satisfies these tests or that an arbitrary sequence can always be bounded using such inner products.

\newpage

# 9. Prescribed reference rates

We also solve examples in the opposite direction, prescribing the two rates before the times. In the table all inputs are exact decimals.

| $\eta$ | $v$ | $p_0$ | $q_0$ | $a_0$ | $b_0$ |
|---:|---:|---:|---:|---:|---:|
| 0.4 | 1.5 | 0.63 | 0.93 | 0.6039698801008234 | 0.5044544174113662 |
| 0.2 | 1.2 | 0.57 | 0.85 | 0.9035306968557208 | 0.7046755092448586 |
| 0.3 | 0.7 | 0.80 | 0.90 | 1.5513136585259855 | 0.97451822364871 |
| 0.5 | 1.0 | 0.73 | 0.85 | 1.2111795630015678 | 0.9040830052423323 |

**Theorem 4.** For each row with $|p-p_0|,|q-q_0|\le10^{-12}$, (1) holds. There is a unique best pair within $10^{-10}$ in each coordinate of $(a_0,b_0)$. Only repetitions of that pair attain equality.

**Proof.** Put $s=(p,q)^T$, $x=(a,b)^T$ and use $x_0=(a_0,b_0)^T$ as center. Write $B$ for the closed square of radius $R=10^{-10}$ in maximum norm. Set $J=\nabla^2 g$ and $C=J(x_0)^{-1}$. In **boxes.py** we evaluate the half trace $h$ from Section 2 and use $w=\sqrt{h^2-1}$ with positive real part. We check that $h^2-1$ stays in the open right half-plane and $|h+w|>1$. Thus $g=\log|h+w|$ and
$$
      g_i=\operatorname{Re}\frac{h_i}{w},\qquad
      J_{ij}=\operatorname{Re}\left(\frac{h_{ij}}w-
                         \frac{h h_i h_j}{w^3}\right).
$$
For both rows $i$ the verifier checks over the respective boxes
$$
   \left|\big[C(\nabla g(x_0)-s)\big]_i\right|
        + R\sum_j \sup_{x\in B}|[I-CJ(x)]_{ij}| < R .
$$
Hence $x\mapsto x-C(\nabla g(x)-s)$ contracts $B$ strictly into itself, giving a stationary pair. Applying the Section 8 test with the entire time box gives strict optimality at the induced rates of every pair in the box, in particular the stationary one. The identities at each maximizing time still hold pointwise. The four tests use 430 compact subintervals in total.

\newpage

# 10. Checks and context

\includegraphics[width=\linewidth]{envelopes.png}

For rows one and three in Section 8, the dotted line marks $d$ and the dots give the maximizing times. The plots use a generalized Hermitian eigenvalue solver to evaluate the norms directly.

## Numerical checks

Starting with the original generators in Section 2, we checked all eight examples and the quadratures for $\eta=0$ at $v=0.6,1,1.5,5$, using both 55 and 85 decimal digits. We also tried to find counterexamples at 36 parameter choices with asymmetric switching. Local searches in bounded time ranges for $N=2,3,4$ gave no advantages exceeding the best single-pair values found by more than $10^{-8}$. These calculations give no upper bound.

## Related work

[1] G. Ramon, [Non-Gaussian signatures and collective effects in charge noise affecting a dynamically-decoupled qubit](https://arxiv.org/abs/1507.02352v3). Section II A gives asymmetric telegraph dynamics and pulse calculations.

[2] G. Ramon, [Dynamical decoupling of a singlet-triplet qubit afflicted by a charge fluctuator](https://arxiv.org/abs/1206.0075v2). This treats more general pulse protocols and discusses unequal intervals.

[3] Ł. Cywiński, R. M. Lutchyn, C. P. Nave and S. Das Sarma, [How to Enhance Dephasing Time in Superconducting Qubits](https://arxiv.org/abs/0712.2225v2). This studies the response to designed sequences, including random telegraph noise.

Our question concerns unrestricted periodic timing with a weighted long-time objective. We found no answer to (1) in these works.
