# PC-90040: existence of the prescribed limit (general-switch supplement)

For every real compactly supported smooth switch, including sign-changing
ones, and every integer $M\ge0$, one has
$$
 |e_1^{(n)}(U)|\le C_{M,\chi}(1+|n|)^{-M}
 U^{-3}(1+|\log U|)^2,\qquad U>U_0.
$$
In particular the integrated symmetric cutoffs converge absolutely in mode
number. The absolute values here are **after** both switch integrations.

## Radial waves

Write $K(A),S(A)$ temporarily for the functions evaluated at $\cosh A$,
and take $n\ge1$. Define
$$
 E(A)=\frac1\pi\int_A^\infty\frac{e^{in\theta}\,d\theta}
 {\sqrt{\cosh\theta-\cosh A}}=e^{inA}b(A).
$$
Then $E=S+i\tanh(\pi n)K$. Here are details of the normalization.
With $p=1/2-in$, the substitution $v=e^{A-\theta}$ gives
$$
 E=\frac{\sqrt2}{\pi}e^{-pA}B(p,1/2)
 {}_2F_1(1/2,p;p+1/2;e^{-2A}).
$$
By substitution of the hypergeometric equation this satisfies
$y''+\coth A\,y'+(n^2+1/4)y=0$. The regular solution is
$$K=2^{-1/2}{}_2F_1(p,1-p;1;-\sinh^2(A/2)).$$
Indeed in the defining integral set $u=\sinh(\theta/2)/\sinh(A/2)$;
the factor $\cos(2n\operatorname{arsinh}z)/\sqrt{1+z^2}$ with
$z=u\sinh(A/2)$ equals ${}_2F_1(p,1-p;1/2;-z^2)$ by its differential
equation and initial data. Integrating its series with weight
$\sqrt2/(\pi\sqrt{1-u^2})$ yields the formula first near zero and then
by real analyticity. The imaginary part of $E$ has limit
$$\frac1{\pi\sqrt2}\int_0^\infty\frac{\sin(n\theta)}{\sinh(\theta/2)}d\theta
=\frac{\tanh(\pi n)}{\sqrt2}.$$
For the limit, the integral up to any small $\epsilon$ is $O(n\epsilon)$
by comparison with $\theta/\sqrt{\theta^2-A^2}$. The evaluation follows
by expanding the reciprocal sinh geometrically and logarithmically
differentiating the Euler product for $\cosh(\pi n)$. Uniqueness of the
bounded solution up to normalization follows by reduction of order (the
other solution has a logarithm). This proves the identity. For $n=0$
the same two hypergeometric expressions give $S$ and $K$ directly.
Derivatives in the original argument are $(\sinh A)^{-1}\partial_A$;
the hypergeometric derivative is $ab/c$ times the series with all three
parameters incremented by one.

The essential uniform estimates do not require a fixed-$A$ expansion.
In $b$ the denominator at $\theta=A+u$ is
$[2\sinh(u/2)\sinh(A+u/2)]^{1/2}$. Thus
$$|\partial_A^j b|\le C_j e^{-A/2}(1+A^{-1})^{j+1}.$$
Indeed the logarithmic derivatives cost at most powers of $1+A^{-1}$,
and the undifferentiated integral is bounded using $u^{-1/2}$ near zero
after extracting $(\sinh A)^{-1/2}$, and exponential decay for $u>1$.
For comparison, on compact subsets of $A>0$ the leading term of $b$ is
$e^{i\pi/4}/\sqrt{\pi n\sinh A}$ with error $O(n^{-3/2})$ also after any
fixed number of amplitude derivatives. This follows by subtracting
$u^{-1/2}e^{-u}/\sqrt{\sinh A}$ from the inverse square root, integrating
the remainder on $[0,1/n]$ directly and twice by parts beyond $1/n$.
This expansion is not used down to $A=0$.

Let $A(t)=\operatorname{arccosh}(Ue^{-t})$, $h=\chi e^{-t}$ and
$D(t)=h(t) E_A(A(t))/\sinh A(t)=e^{inA(t)}a(t)$.
For all $j$,
$$\|\partial_t^j a\|_\infty\le C_j(1+n) U^{-3/2}.$$
Indeed $A'=-\coth A$, $e^A\asymp U$ on the fixed time support, and
all inverse powers of $A$ near zero are absorbed by flatness:
$A^2\gtrsim t_1-t$ there and every switch derivative is
$O_L((t_1-t)^L)$ for every $L$. The same estimate holds with any fixed
extra powers of $1+A^{-1}$. Extend amplitudes by zero. At $n=0$, $S$
obeys the same integral bounds; the regular $K$ and its first $A$
derivative are $O((1+A)e^{-A/2})$ for $A\ge1$ by reduction of order
from the positive $S\asymp e^{-A/2}$ there. This gives the asserted
zero-mode bound since the time kernels have at most logarithmic singularities.

## Signed time difference

For $0<\Im z<\pi$ let
$$W(z)=\frac1\pi\int_0^\infty\frac{\cos(n\theta)}{\sqrt{\cosh\theta-\cosh z}}d\theta$$
with principal square root. It is holomorphic there, with upper boundary
value $H_n(d)+i\operatorname{sgn}(d)K(|d|)$. On bounded real intervals
and $0<y\le1$ it is bounded independently of $n$ by
$C(1+|\log |d||)$ for $d\ne0$: use the two sinh factors at
$(\theta\pm z)/2$, whose moduli dominate their real-axis moduli, then
integrate $|\theta^2-d^2|^{-1/2}$ on a bounded interval and use exponential
decay beyond. These bounds also justify the boundary values in local $L^1$.

In the ordered integral $t>s$, replace $f$ by $\Im D$ and use $g=\Re D$.
The error is $O((1+n)^2e^{-2\pi n}U^{-3})$ by the exact normalization
and the time kernel bounds. The resulting diagonal energy is
$$\Re\int_{t>s}(\overline{D(t)}D(s)-D(t)D(s))W(t-s+i0)\,dt\,ds.$$
Indeed the original ordered expression is twice $f(t)[H_n(t-s)f(s)+
K(t-s)g(s)]$. The point-split limit itself is immediate by dominated
convergence locally at each $U>U_0$.

In the second term integrate repeatedly in the midpoint at fixed
$d=t-s$. The phase derivative $A'(t)+A'(s)$ has modulus at least two.
All differentiated reciprocal factors cost only powers of
$1+A(t)^{-1}+A(s)^{-1}$, absorbed as above. Thus $L$ integrations give
$O_L((1+n)^2 n^{-L}U^{-3})$ without differentiating the time kernel.

For the first term the real part allows extension to all $t,s$ with a
factor $1/2$, by conjugation. At fixed midpoint $m$, write
$t=m+d/2,s=m-d/2$, $B=\overline{a(t)}a(s)$,
$\Phi=A(s)-A(t)$. Then $\Phi_d\ge1$. The following direct contour
argument avoids any smoothness assumption at $d=0$ on the time kernel.
On the support take the Taylor polynomials in $iy$ through degree $L$
of $B,\Phi$ in $d$, denoting them by $\widetilde B,\widetilde\Phi$.
Use a smooth cutoff $\rho(y/r)$ equal to one near zero and zero past one,
where, on $t,s<t_1$,
$$r=c_L\left(1+(t_1-t)^{-1}+(t_1-s)^{-1}\right)^{-k_L}.$$
Choose $k_L$ sufficiently large and $0<c_L<1$ sufficiently small that
$\Im\widetilde\Phi\ge y/2$ for $0\le y\le r$ on the amplitude support:
all phase derivatives of positive order through $L+1$ are bounded by
polynomials in the parenthesis uniformly in $U$. The constant term is real.
Extend the cutoff product by zero outside the time domain. For fixed
$y>0$ it vanishes near the time endpoints. With
$\bar\partial=(\partial_d+i\partial_y)/2$ one has
$$|\bar\partial(\rho\widetilde B e^{in\widetilde\Phi})|
\le C_L U^{-3}(1+n)^3 y^L e^{-ny/2}.$$
Indeed Taylor cancellation leaves only degree $L$ in each differentiated
polynomial; on the cutoff derivative support $y\asymp r$, so inserting
$y^L$ costs at most additional inverse powers of the endpoint distances,
again paid by flatness. Integrate the product with $W(d+iy)$ by the
Cauchy–Green formula first above $y=\epsilon$, then let $\epsilon$ tend
to zero using the local integrable majorant. The bottom integral is
bounded by $C_L U^{-3}(1+n)^3 n^{-L-1}$ after integration also in the
bounded midpoint range. This proves the claim by choosing $L$ arbitrarily
large. In particular the lower affine endpoint costs $O(\delta)$ and the
upper tail $O(R^{-2}(1+\log R)^2)$ after summing absolute mode energies.
