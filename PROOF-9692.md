# Automatic smoothness for a grazing foliation of a $C^2$ billiard

Solution to [PC-9692](https://openrsi.foundation/openrsi-physics/commons/p/PC-009692).

**Theorem.** Suppose a strictly convex planar table has a $C^2$ boundary of positive curvature. If every orbit in an invariant annulus containing all sufficiently grazing collisions has nonpositive second variation of length on all its finite pieces with fixed endpoints, the boundary is $C^\infty$.

**Application.** The continuous foliation in the question implies the hypothesis of the theorem. Hence the table is smooth. Applying [Continuous Phase Foliations Create Analytic Caustic Collars, Theorem 1.1](https://github.com/openai/math/tree/main/preprints/Continuous-Phase-Foliations-Create-Analytic-Caustic-Collars-September-24-2026) gives an ellipse, including a circle. This last step uses the smooth rigidity theorem of the September 2026 preprint, which depends on [its companion manuscript](https://github.com/openai/math/tree/main/preprints/Rigidity-of-Smooth-Billiards-with-a-Continuous-Caustic-Collar-September-24-2026). We prove the entire gain from continuous curvature to smoothness independently of both manuscripts.

The companion section (`C1-9692.md`, Part II) gives continuous positive curvature even for a strictly convex regular $C^1$ boundary with a full strip of invariant graphs. It is optional for the question as posed.

We average the second variation over the collision space. For the low frequencies of curvature a formal interpolating Hamiltonian supplies a test Jacobi field to arbitrary order. A second test selects spatial frequencies making nearly one turn along one short chord. The unperturbed cost of this test vanishes quadratically at resonance. Its coupling to curvature stays nonzero. The sign of the second variation then gives an estimate at every frequency scale.

## 1. The quadratic form

Rescale the boundary to length $2\pi$, with positive arclength coordinate $x\in\mathbb T=\mathbb R/(2\pi\mathbb Z)$, where $\mathbb Z$ denotes the integers. Write $k(x)>0$ for the continuous curvature. For a short positive chord from $x$ to $y=x+ht$, let $\ell$ be its length. Write $\theta,\theta'$ for the angles the chord makes with the two positive tangents, measured from the first tangent to the chord and from the chord to the second tangent. Set
\[
 A=2\theta/h,\quad B=2\theta'/h,\qquad
 g=2\sin\theta/\ell,\quad g'=2\sin\theta'/\ell .
\]
The prime distinguishes endpoints. In particular $\partial_t A=g'$ and $-\partial_x B$ at fixed $y$ is $g/h$. The map takes $(x,A)$ to $(y,B)$.

For the application, [Birkhoff's graph theorem](https://www.numdam.org/article/PMIHES_2009__109__1_0.pdf) for a monotone area-preserving twist map makes each invariant essential circle a graph. In $(x,-\cos\theta)$ the map is a $C^1$ area-preserving diffeomorphism on the open cylinder. The mixed chord derivative below gives strict twist. The map extends continuously at both ends, and finite invariant area gives the intersection property. This step requires no product parametrization of the leaves.

The angular coordinate on a leaf is continuous and leaf graphs are ordered. A product annulus as in the smooth theorem is automatic. Take finitely many graphs such that at each base point some selected graph is below the given strip height. This follows by compactness, taking a leaf through a point of the strip over each base point. The lowest selected graph lies inside the strip. The open region below it is filled by entire leaves. Parameterize them by the angle over one base point. At any other base point the evaluation in this parameter is an increasing bijection of intervals, hence continuous. Convergence along monotone parameter sequences is uniform by Dini's theorem. This gives joint continuity and the inverse is continuous by strict order, giving the required homeomorphism.

In $p=-\cos\theta$ the generating function is chord length, with $\ell_x=p,\ \ell_y=-p'$ and $\ell_{xy}>0$. For a graph with function $p_0$, let $W$ be a primitive of $p_0$ on the lifted line. For fixed $x$, the function
\[
                        \ell(x,y)+W(y)-W(x)
\]
is maximal at the graph successor $y=F(x)$ on $x<y<x+2\pi$. Indeed its $y$ derivative equals $\ell_y(x,y)-\ell_y(F^{-1}(y),y)$ and changes from positive to negative there since $F$ is increasing. The maximum is constant in $x$ by differentiation of the maximum with unique continuous maximizer. Thus finite pieces on the graph maximize length under sufficiently small changes with fixed ends. This argument does not differentiate the leaves.

Take a test $z(x,a)$ supported on a fixed compact subinterval of $0<a<\infty$, extended by zero. Vary each interior vertex by $z(x,2\theta/h)/\sin\theta$ in arclength. The second variation on one edge with the two endpoint variations so chosen is
\[
 \frac{(z(x,A)+z(y,B))^2}{\ell}
    -k(x)\frac{z(x,A)^2}{\sin\theta}
    -k(y)\frac{z(y,B)^2}{\sin\theta'} .
\]
Integrate over the invariant annulus with measure $\sin\theta\,dx\,d\theta$ and divide by the number of edges and by $h$. At fixed small $h$ the two end errors vanish in the long-orbit limit. Whenever a test occurs the trajectory belongs to this annulus. The edge measure in endpoint coordinates is $\sin\theta\sin\theta'\,dx\,dy/\ell$. Thus
\[
 \mathcal B_k(z,z):=\int_{\mathbb T}\!\!\int_0^\infty
  \frac{gg'}4\, |z(x,A)+z(x+ht,B)|^2\,dt\,dx
          -\int_{\mathbb T}\!\!\int_0^\infty k(x)|z(x,a)|^2\,da\,dx
                  \le 0 .                                             \tag{1}
\]
We use real tests and symmetric bilinear polarization. Complex notation below is for the Fourier calculations. Only $t$ in a fixed compact subinterval of $(0,\infty)$ occurs in the first integral, by the uniform bounds on curvature and strict convexity. The formula there is understood on this interval, enlarged slightly if necessary. Constants in norm bounds absorb the length of the circle.

For any smooth positive surrogate curvature $u$ sufficiently close in $C^0$ to $k$, the same formula defines $\mathcal B_u$. Use the local arc with tangent angle increment $\int_x^y u$, even if the curve does not close. Its chord data are periodic in $x$. We need no sign assumption for this surrogate.

Here are two useful descriptions of the form. For a curvature $u$, write
\[
 P(v)=\int_0^v u(x+htw)\,dw,\qquad
 C=\int_0^1 e^{ihtP(v)}\,dv .
\]
Then $\ell=ht|C|$, $A=2\arg C/h$, $B=2tP(1)-A$. These formulas extend smoothly to $h=0$ as functions of $h,t$ and the continuous primitive $P$. For instance use $\arg C=\Im\log C$ near $1$ and divide out $h$. At zero, keeping the entire profile $U(w)=u(x+htw)$ as independent input, they become
\[
  g=A/t=2\int_0^1(1-w)U(w)\,dw,\qquad
  g'=B/t=2\int_0^1 w U(w)\,dw.                                      \tag{2}
\]
The coefficient functions and their first two derivatives in $P$ are uniformly bounded on our compact $t$ ranges for bounded curvature.

Alternatively write $\mathcal B_u(z,w)=\langle L_u z,w\rangle_{dx\,da}$. Changing variables at the two endpoints shows
\[
 L_u z=\tfrac14\{g_+(z+z\circ T_h)+g_-(z+z\circ T_h^{-1})\}-u z,       \tag{3}
\]
where $T_h$ is the collision map in $(x,a)$ coordinates and $g_\pm=2\sin(ha/2)/\ell_\pm$ for the two chords meeting at $(x,a)$. In (3) the maps and lengths use $u$. The equation $L_u z=0$ is the Jacobi equation for the arclength component $z/\sin(ha/2)$ of a transported tangent vector, by the same length Hessian. For a constant curvature $u=c$ one has $A=B=ct$, $g=g'=c$ exactly. Then
\[
                \mathcal B_c(w,w)
        =-\frac{c}{4}\int |w(x+ha/c,a)-w(x,a)|^2\,dx\,da.            \tag{4}
\]

## 2. The frequency scale

Use $h=2^{-j}$ and let $D=-i\partial_x$. Choose an even smooth real cutoff $\chi$, one for $|\xi|\le1/8$, zero for $|\xi|\ge1/4$. Define
\[
       u=\chi(hD)k,\qquad r=k-u,\qquad q=(h\partial_x)^{-1}r .
\]
Use the zero-mean inverse. Fix an integer $m\ge2$, as large as desired. Our basic error size is
\[
          E^2=h^{2m}+\|(h\partial_x)^m u\|_2^2+\|q\|_2^2.              \tag{5}
\]
We will show that for the sharp Fourier projection $P_h$ onto $1\le |hn|<2$,
\[
                         \|P_h k\|_2=o(E).                            \tag{6}
\]
All little-oh estimates are for this fixed continuous curvature as $h\downarrow0$. They need no assumed modulus of continuity.

Write $D_h=h\partial_x$. Periodized Schwartz kernels for smooth frequency cutoffs give
\[
 \|u-k\|_\infty=o(1),\quad \|D_h^b u\|_\infty=o(1)\ (b\ge1),\quad
 \|D_h^b u\|_2\le C_b E\ (b\ge m).
\]
The first two follow by approximating $k$ by a trigonometric polynomial and using uniform $L^1$ bounds on the kernels. We have $E=o(1)$ by Parseval and $\|P_h k\|_2=\|P_h r\|_2\le2E$.

For any integer $b\ge1$ and $0<d\le\min(b,m)$,
\[
  \|D_h^b u\|_{2m/d}=O(E^{d/m}),\qquad
  \|D_h^b u\|_{2m/d}=o(E^{d/m})\ \text{if }d<\min(b,m).              \tag{7}
\]
Use the one-dimensional Gagliardo–Nirenberg inequality between $\|u\|_\infty$ and $\|\partial_x^m u\|_2$ for $b\le m$, and the preceding $L^2$ bound for $b\ge m$. Interpolate with the vanishing sup norm if $d<\min(b,m)$.

Consequently a product of factors $D_h^{b_i}u$ with $b_i>0$ and $\sum b_i\ge m$ is $O(E)$ in $L^2$. If $\sum b_i>m$ and there are at least two factors it is $o(E)$. Indeed distribute weight $m$ among the factors with each share strictly between zero and $\min(b_i,m)$ in this last case, and use Hölder. A prefactor $h^p$ counts as $p$ orders in the $O(E)$ estimate since $h^m\le E$. With $p>0$ and total order strictly above $m$ one gets $o(E)$ by saving a positive power of $h$. Factors may be evaluated at different arguments provided all changes of the $x$ variable have Jacobians uniformly bounded above and below by positive constants.

We also use an integrated version for fixed shifts $x\mapsto x+htv$, $v$ bounded. If the total order counting $h^p$ is at least $2m$, the integral in $x$ of such a product against a bounded smooth function of undifferentiated profiles is $O(E^2)$. Here coefficients may use the arc integrals of §1. If $p+\sum\min(b_i,m)\ge2m$, distribute weight $2m$ and apply (7). Otherwise exactly one $b_i$ exceeds $m$. Integrate by parts on that factor with $D_h$, moving orders to the other factors or differentiating the coefficient until the displayed condition holds. Each differentiated profile in the coefficient supplies one normalized derivative at a fixed shift. All coefficients used this way are formed by smooth functions and compact integrals with uniformly bounded derivatives. The same proof applies after integration in such auxiliary variables.

## 3. A smooth test with small quadratic form

We need tests $z$ depending on $u$ for which
\[
 \begin{aligned}
 & z(x,a)=Z(u(x),a)+o(1),\qquad Z(c,a)=\frac{a^2}{c}\,F(a^3/(3c)),\\
 &|\mathcal B_k(z,z)|\le C_m E^2,\\
 &\|L_u z\|_2=O(E),\qquad
 \|\mathbf1_{\{|hD|\ge1/2\}} L_u z\|_2=o(E).
 \end{aligned}\tag{8}
\]
Here $F$ is any fixed smooth cutoff compactly supported in $(0,\infty)$. The first estimate holds uniformly with any fixed number of $a$ derivatives. We take $F=1$ on a large enough compact interval later, independently of the resonance width. We give the construction and the needed uniformity details.

### 3.1. Formal Jacobi field

Temporarily take $u$ fixed and smooth and use a formal step $s$ in place of $h$. We use the interpolating Hamiltonian idea of the Lazutkin and Marvizi–Melrose theory. The local proof here explains the derivative count.

The map $T_s$ is formally the identity modulo $s$, including at $a=0$. Indeed solve $A_s(x,t)=a$ near $t=a/u$ and use $(x+st,B_s(x,t))$. Its preserved two-form in these coordinates is $m_s(a)\,dx\wedge da$, where $m_s=2\sin(sa/2)/s$. The formal vector field $X_s$ given on functions by
\[
                  X_s=s^{-1}\log T_s^*
\]
commutes with pullback, and preserves the two-form infinitesimally. To see this, the coefficients of $\exp(v\log T_s^*)$ are polynomials in $v$ and agree with ordinary iterates at nonnegative integer $v$. Thus the multiplicative and pullback identities, including commutation with exterior differentiation and preservation of the two-form, hold polynomially. Differentiating at $v=0$ proves the assertions. The construction can be done on the lift with periodic displacement.

The vector field has a local Hamiltonian with a fixed normalization,
\[
              H_s(x,a)=\int_0^a m_s(b) X_s^x(x,b)\,db .
\]
Indeed $\partial_x H_s=-m_s X_s^a$ by preservation of the form and vanishing of $m_s$ at zero. Hence $X_s H_s=0$, which implies $T_s^* H_s=H_s$. The invariant vector field $F(H_s)X_s$ gives the formal solution
\[
                    z_s=m_s X_s^x F(H_s),\qquad L_{u,s} z_s=0 .       \tag{9}
\]
In detail, its pushforward equals itself, so the arclength components at three successive vertices solve the linearization of $\ell_y(x_-,x)+\ell_x(x,x_+)=0$. Multiplying the arclength variation by $m_s$ gives exactly (3). Since $X_0^x=a/u$, the first term is $Z$ in (8).

The coefficient of $s^j$ in $z_s$ is a finite sum of smooth functions of $(u,a)$ times products of $\partial_x^{b_i}u$, $b_i\ge1$, with $\sum b_i\le j$. To check the count, $A_s,B_s$ and the inverse step $t(x,a)$ have at most $j$ derivatives in their coefficient of order $j$. This follows by Taylor expansion of the primitive in §1 and implicit substitution. The $x$ displacement starts with an extra factor $s$, so at order $j$ it uses at most $j-1$ derivatives, while the angle displacement may use $j$. Composition preserves both bounds since each $x$ differentiation is accompanied by an $x$ displacement. The coefficient of the logarithm on $x$ is a finite linear combination of corresponding coefficients for iterates. Dividing by $s$ gives the claimed count for $X_s^x$, and the rest follows by multiplication, angular integration and Taylor expansion. The coefficients of $z_s$ are supported in a fixed compact angle interval because $u$ ranges over a fixed positive compact interval and each term contains a derivative of $F$ of some order, possibly zero, evaluated at $a^3/(3u)$.

Take for $z$ the truncation through degree $2m$ evaluated at $s=h$ with $u=\chi(hD)k$. Every term of positive degree contains a positive power of $h$ or a positive normalized derivative of $u$. Thus $z=Z+o(1)$ with any fixed number of $a$ derivatives, and $D_h^j z=o(1)$ uniformly for each $j>0$, also after angular differentiation.

### 3.2. Remainders for the smoothed curvature

For each $h$ hold $u$ fixed while expanding in $s$ from $0$ to $h$, using this polynomial test with argument $s$. For the quadratic form with curvature $u$, use the fixed-$t$ integral (1). Its Taylor coefficients through degree $2m-1$ integrate to zero by (9). The integral remainder has total order at least $2m$ in the sense of §2.

Indeed at $s=\sigma h$, $0\le\sigma\le1$, write the coefficient of the test of order $l$ using
\[
         \sigma^l h^{l-\sum b_i}\prod_i D_h^{b_i}u .
\]
At most $l$ derivatives in $\sigma$ can hit $\sigma^l$. Every derivative hitting an arc profile or an endpoint at a fixed $t$ supplies one normalized derivative. A derivative hitting an explicit $s$ supplies $h$. Thus $2m$ derivatives give the stated order. All shifts are fixed multiples of $h$ for fixed $\sigma,t$ and integration variables. The integrated estimate in §2 gives
\[
                       |\mathcal B_u(z,z)|\le C_m E^2.                 \tag{10}
\]

For $L_u z$ use (3) and the Taylor remainder after order $m$. It has total order at least $m+1$. In this argument the implicit chord step $t=t(x,a,\sigma)$ depends on $x$. We detail why the same counting works and why the high-frequency projection is smaller.

1. For the forward step $A_{\sigma h}(x,t)=a$, the derivative in $t$ is $u(x)+o(1)$ uniformly, by the primitive formula and $D_h u=o(1)$. Also $D_h t=o(1)$ by implicit differentiation. Thus arguments $x+\sigma htv$ have Jacobians $1+o(1)$. The backward statement follows by reversing the arc. In partial derivatives at fixed $t$, a derivative in $t$ costs no negative order, as it can only add normalized derivatives to smooth coefficients. Each $\sigma$ derivative at fixed $t$ adds at least one order in the chord formulas. Implicit differentiation divides by $\partial_t A$ and gives total order at least $j$ for $\partial_\sigma^j t$ by induction. The same applies to the other endpoint data. All estimates remain uniform on compact $a$ intervals relevant to (3).

2. Terms containing a positive power of $h$ or at least two differentiated factors are $o(E)$ in $L^2$ by (7). The other terms are bounded integrals of
\[
                 c_h(x,a)\,(D_h^b u)(x+h d_h(x,a)),\qquad b\ge m+1 .
\]
Here the auxiliary variables are suppressed. The coefficients and shifts have uniform limits continuous in $x$, uniformly for the compact parameters. In fact undifferentiated profiles converge to $k(x)$, the step to $a/k(x)$ and the denominator to $k(x)$. Normalized derivatives that occur in bounded coefficients tend uniformly to zero. This gives $O(E)$ in $L^2$. The part with $|hD|\ge1/2$ is $o(E)$. To verify it, partition $x$ by a finite smooth partition of unity so fine that on each patch the coefficients and shifts can be frozen with error at most $\delta$. Replacing an argument by a frozen shift costs at most $C\delta E$ globally in $L^2$, since
\[
       \left\|\sup_{|b'|\le C}|D_h^{b+1}u(x+h b')|\right\|_2
                         \le C' E
\]
by the fundamental theorem of calculus and the same bound on the next derivative. The frozen terms are translates with spectrum in $|hn|\le1/4$ multiplied by fixed smooth cutoffs. Their frequencies beyond $1/2$ in scaled units have $o(E)$ norm by the summable Fourier tails of the cutoffs. First take $h\to0$ for this fixed partition, then $\delta\to0$. These two steps give the last line of (8).

### 3.3. Return to continuous curvature

In (1) the primitive of the change from $u$ to $k$ at fixed $t$ is
\[
               \Delta P(v)=\frac{q(x+htv)-q(x)}{t}.
\]
It is $O(E)$ in $L^2_x$ uniformly in $v,t$, and $o(1)$ in sup norm by $\|r\|_\infty=o(1)$. For the first integral in (1) the quadratic Taylor remainder in this change is $O(E^2)$ after integration.


Indeed at each $x,t$ this remainder is bounded by
\[
                 C_*\left(|\Delta P(1)|^2+\int_0^1|\Delta P(v)|^2\,dv\right).
\]
Use the expression for the chord average $C$ in §1. Each first derivative uses an integral linear in the change of the primitive or the endpoint value. A second derivative adds products of such terms and integrals of squares. The angular derivatives of $z$ are bounded.

The linear change, including the diagonal term, is of the form $\int r(x)b_h(x)\,dx$. To see this, expand $\Delta P$ as an integral of $r(x+htw)$ and translate $x$ by $-htw$. The coefficient $b_h$ is built by smooth operations and compact integrations from shifted profiles of $u$, the arc data at fixed $t$, and shifted tests $z$ and their angular derivatives. Therefore
\[
                       \|D_h^{m+1}b_h\|_2=O(E)
\]
by (7). Each derivative adds at least one order, and all shifts are fixed for fixed integration variables. Since $r=D_h q$ vanishes on $|hn|\le1/8$, Plancherel gives
\[
               \left|\int r b_h\,dx\right|
                     \le 8^m \|q\|_2\,\|D_h^{m+1}b_h\|_2=O(E^2).
\]
This proves (8). The use of a primitive in this argument is important. We do not assume an $O(E)$ bound on $\|r\|_2$.

## 4. Fourier multipliers with slowly varying coefficients

Write $f=P_h k$. For smooth symbols supported on compact sets in angle and frequency set
\[
  \operatorname{Op}_h(b)f(x,a)=
          \sum_{n\in\mathbb Z} b(u(x),a,hn)\,\widehat f(n)e^{inx}.
\]
Use a fixed compact positive interval $I$ containing the ranges of $u,k$ in its interior for small $h$. We use this notation also for symbols without $a$ or with another compact real parameter such as $t$.

Here are the elementary estimates we use. For any fixed smooth symbols, compositions and adjoints at fixed $a$ are given by products and conjugates up to $o(1)$ in $L^2$ operator norm, uniformly in $a$. The statement includes symbols constant in frequency outside a compact set. Indeed extend smoothly in $c$ beyond $I$ with a cutoff and use a periodic Fourier expansion in $c$. The series of operator norms converges uniformly, since each term is a bounded multiplier in $x$ times a Fourier multiplier with rapidly decreasing norm in the expansion index. In each fixed term the spatial multiplier converges uniformly to a continuous function of $x$. Its commutator with any of the fixed smooth Fourier multipliers at scale $h$ tends to zero in norm. This follows by approximating the continuous function by a trigonometric polynomial, since each fixed frequency shift changes the symbol uniformly by $O(h)$. Truncating the series proves both assertions. The same proof applies whenever the symbol depends smoothly on $c$ up to the ends of $I$.

In particular
\[
       \|\operatorname{Op}_h(b)\|_{L^2_x\to L^2_{x,a}}^2
          \le \sup_{c\in I,\xi}\int |b(c,a,\xi)|^2\,da+o(1).           \tag{11}
\]
Indeed the product with its adjoint in the order $T^*T$ has symbol $S=\int |b|^2\,da$ up to the norm error above. For every fixed $\delta>0$ apply the same rule to $\sqrt{\sup S+\delta-S}$. This is smooth on a neighborhood of $I$, and its squared operator is nonnegative up to $o(1)$. Send $\delta$ to zero after $h$. The same argument bounds the quadratic form of a real scalar symbol between its infimum and supremum up to $o(1)$. In particular these principal bounds do not contain derivatives of the symbols.

For compact frequency support, $D_h\operatorname{Op}_h(b)=\operatorname{Op}_h(i\xi b)+o(1)$ by $D_h u=o(1)$. This holds also with angular derivatives. Put $w=\operatorname{Op}_h(b)f$. The following facts will be used:
\[
 \begin{aligned}
 &\|\mathbf1_{\{|hD|<1/2\}}w\|_{L^2_{x,a}}=o_b(E),\\
 &\left\|\sup_a|\partial_a^i D_h^j w(x,a)|\right\|_{L^2_x}=O_b(E)
           \quad (i,j\ \text{fixed}),\\
 &w(x+ht,a)=\operatorname{Op}_h(e^{it\xi} b)f(x,a)+o_b(E)
                         \quad (|t|\le C).
 \end{aligned}                                                        \tag{12}
\]
The first assertion follows by the same finite Fourier approximations since $f$ has frequencies $|hn|\ge1$. The second follows by angular Sobolev embedding and the derivative bounds for $u$. In the last assertion the error has the preceding supremum norm bound with little-oh, also for any fixed indicated derivatives. In the Fourier series in $c$ the difference comes from replacing $u(x+ht)$ by $u(x)$. Their difference and its normalized derivatives tend uniformly to zero. These arguments work as well when an angle argument in a symbol is set equal to $t u(x)$, by smooth substitution. All estimates here are for fixed symbols. We first let $h$ tend to zero and only then narrow the resonance.


## 5. A test at one full turn

Fix an even smooth frequency cutoff $\chi_1$ supported in $1/2<|\xi|<3$, equal to one on $1\le|\xi|\le2$. Write $\lambda=a\xi/c$. Choose $F$ in (8) equal to one on the compact range of $a^3/(3c)$ for $c\in I$, $1/2\le|\xi|\le3$, $||\lambda|-2\pi|\le 1$. Let $\rho$ be smooth, nonnegative, supported in $(-1,1)$ and of integral one. For $0<\eta<1$ take
\[
       b(c,a,\xi)=-\chi_1(\xi)\frac{|\xi|}{c Z(c,a)}
                        \rho\left(\frac{|\lambda|-2\pi}{\eta}\right),
       \qquad w=\operatorname{Op}_h(b) f .                            \tag{13}
\]
The symbol is extended by zero off the indicated support. It is real and even in frequency. Its sup norm is bounded independently of $\eta$ and
\[
                        -\int Z(c,a)b(c,a,\xi)\,da=\eta\chi_1(\xi).
\]
We prove
\[
 \begin{aligned}
 |\mathcal B_k(w,w)|&\le C\eta^3 E^2+o_\eta(E^2),\\
 \mathcal B_k(z,w)&=\eta\|f\|_2^2+O(\eta^2 E^2)+o_\eta(E^2).
 \end{aligned}\tag{14}
\]
Constants outside the little-oh terms are independent of $\eta$.

### 5.1. Quadratic cost

In (1), at each $x$ put $c=u(x)$. Uniformly on the relevant $t$ interval, $g,g'=c+o(1)$ and $A,B=tc+o(1)$ for the actual boundary. By the angular derivative bound in (12) these replacements cost $o_\eta(E^2)$ in the form. The same holds for $k\mapsto u$ in the diagonal integral. The symbol of the sum of the endpoint tests in this expression is $(1+e^{it\xi})b(c,tc,\xi)$ by (12). Thus the resulting quadratic form on $f$ has real principal symbol
\[
 \int\frac{c^2}{4}|1+e^{it\xi}|^2 b(c,tc,\xi)^2\,dt
           -c\int b(c,a,\xi)^2\,da
       =-c\int\sin^2(a\xi/(2c))\,b(c,a,\xi)^2\,da .
\]
The sine is $O(\eta)$ on the support, of angular length $O(\eta)$. The first inequality in (14) follows from the real symbol bound in §4.

### 5.2. Coupling to curvature

First $\mathcal B_u(z,w)=o_\eta(E^2)$ by the last two bounds in (8) and the low-frequency projection bound in (12), splitting the pairing at $|hn|=1/2$. Compute the first change in (1) at $u$ in the direction $r$ with both tests held fixed. In the edge integral the remainder is $o_\eta(E^2)$. Indeed the quadratic bound from §3.3 now carries one extra factor
\[
              \sum_{j=0}^2\sup_a
                  \big(|\partial_a^j w(x,a)|+|\partial_a^j w(x+ht,a)|\big).
\]
This has $L^2_x$ norm $O_\eta(E)$, while each primitive change has $L^2_x$ norm $O(E)$ and sup norm $o(1)$.

In the first derivative of the edge integral we can use the limiting data (2) at the constant profile $c=u(x)$. More explicitly put
\[
 U=2\int_0^1(1-v)r(x+htv)\,dv,\qquad
 V=2\int_0^1 v r(x+htv)\,dv .
\]
The variations of $g,g',A,B$ are $U,V,tU,tV$ up to $o(E)$ in $L^2_x$. Indeed the first derivatives of the primitive formulas converge uniformly in their endpoint and integral coefficients to those at $h=0$. Apply them to $\Delta P$ from §3.3, using $U=2\int_0^1\Delta P(v)\,dv$ and $V=2\Delta P(1)-U$. In particular $\|U\|_2+\|V\|_2=O(E)$ uniformly in $t$. The unvaried chord data, $z$ and its angular derivatives can be replaced with sup norm error $o(1)$. Replacing the angles in $w$ and its first angular derivative costs $o_\eta(E)$ in $L^2_x$ by (12). All of these replacements cost $o_\eta(E^2)$ in the pairing.

Writing $a=tc$, $Z=Z(c,a)$, $w_1=w(x,a)$, $w_2=w(x+ht,a)$ and using a dot for angular differentiation of $w$, we obtain the edge contribution
\[
 \int\!\!\int\left[
  \left(\frac{cZ}{2}+\frac{c^2t Z_a}{4}\right)(U+V)(w_1+w_2)
       +\frac{c^2t Z}{2}(U\dot w_1+V\dot w_2)\right]\,dx\,dt.           \tag{15}
\]
The diagonal contribution is $-\int r(x)Z(u(x),a)w(x,a)\,dx\,da$ up to $o_\eta(E^2)$. Here we moved one $D_h$ off $q$ by integration by parts, using $z-Z=o(1)$ also with one normalized derivative and (12).


To write (15) as a pairing against $r$, insert the two integrals defining $U,V$ and translate $x$ by $-htv$. In the resulting integral one may replace each shifted coefficient $u(x-htv)$ by $u(x)$, including in the angle $t u(x-htv)$. The errors in the coefficients and in one normalized derivative are $o(1)$. Use the last bound in (12) with shifts $-tv$ and $t(1-v)$ for the two tests. After these substitutions the error in the function paired with $r$ is $o_\eta(E)$ in $L^2_x$ also after one $D_h$ derivative. This follows by the product rule, the second bound in (12) and $D_h u=o(1)$. The resulting pairing error is $o_\eta(E^2)$ by
\[
                    \left|\int r\,G\,dx\right|\le E\,\|D_hG\|_2.       \tag{16}
\]

In the principal symbol, change variables $a=ct$, so $\lambda=t\xi$. Write
\[
 U_\lambda=2\int_0^1(1-v)e^{i\lambda v}dv,\quad
 V_\lambda=2\int_0^1 v e^{i\lambda v}dv,\quad
 C_0(\lambda)=2(1-\cos\lambda)/\lambda^2,\quad
 S_0(\lambda)=\sin\lambda/\lambda.
\]
The translation factors in (15) give
\[
 (\overline U_\lambda+\overline V_\lambda)(1+e^{i\lambda})=4 S_0(\lambda),
 \qquad \overline U_\lambda+e^{i\lambda}\overline V_\lambda=2 C_0(\lambda).
\]
Including the diagonal, the symbol $M$ in the pairing $\int r\,\operatorname{Op}_h(M)f\,dx$ is therefore
\[
 \begin{aligned}
 M(c,\xi)
   &=\int\big[(2Z+a Z_a)S_0 b+aZ C_0\partial_a b-Z b\big]\,da\\
   &=\int\big[Z(C_0-1)+a Z_a(S_0-C_0)\big]b\,da .
 \end{aligned}                                                         \tag{17}
\]
In the second line integrate by parts and use $\lambda C_0'=2 S_0-2 C_0$. On the support of (13), $S_0=O(\eta)$ and $C_0=O(\eta^2)$. Thus $M=\eta\chi_1+O(\eta^2)$ uniformly. The principal norm bound applied to $i\xi(M-\eta\chi_1)$ gives
\[
                 \|D_h\operatorname{Op}_h(M-\eta\chi_1)\|
                        \le C\eta^2+o_\eta(1).
\]
By (16) and $\chi_1(hD) f=f$, the coupling is $\eta\int r f\,dx+O(\eta^2 E^2)+o_\eta(E^2)$. The sharp projection gives $\int r f\,dx=\|f\|_2^2$. This proves (14).


## 6. All scales

The form $-\mathcal B_k$ is nonnegative on the real span of the two tests for all sufficiently small $h$. Cauchy–Schwarz, (8) and (14) give
\[
                  \eta\|f\|_2^2
             \le C_m(\eta^{3/2}+\eta^2)E^2+o_\eta(E^2).
\]
Divide by $\eta E^2$, take the upper limit as $h$ tends to zero, then send $\eta$ to zero. This proves (6).

For $j\ge0$ put $d_j=\|P_{2^{-j}}k\|_2^2$. Directly from (5) and the supports of the multipliers,
\[
 E^2\le C_m\left[
      2^{-2mj}+\sum_{0\le l<j}2^{-2m(j-l)}d_l
              +\sum_{l\ge j}2^{-2(l-j)}d_l\right].                    \tag{18}
\]
In particular the transition frequencies of the lower cutoff have $j-l$ bounded in the first sum for the $q$ term.

Fix $0<s<m$ and set $W_j=2^{2s\min(j,K)}$ for an arbitrary integer $K>0$. The finite number $M_K=\sup_{j\ge0}W_jd_j$ controls the right side of (18) multiplied by $W_j$ by $C_{m,s}(1+M_K)$, uniformly in $K$. Indeed $W_j/W_l\le 2^{2s(j-l)}$ for $l<j$ and $W_j/W_l\le1$ for $l\ge j$. By (6), for every sufficiently large $j$, uniformly in $K$,
\[
                             W_j d_j\le (1+M_K)/2.
\]
The remaining finite set has a bound independent of $K$, so $M_K$ is bounded. Letting $K$ increase gives $d_j=O(2^{-2sj})$. We may choose $m$ arbitrarily large. Consequently $k$ lies in every Sobolev space, and the arclength boundary is $C^\infty$. This proves the theorem.

