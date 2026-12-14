# A negative post-switch BTZ affine integral

The answer to PC-90040 is **no**. With the normalizations in the question,
the example below gives
\[
                 -3.24\,10^{-5}< A_2 < -3.02\,10^{-5}.
\]
This is a computer-assisted counterexample. The only numerical enclosure
needed from `certify.py` is (15) below. All truncation and discretization
errors are treated separately. The companion `convergence.md` also proves
finite existence for arbitrary smooth switches; that stronger statement is
not needed for the counterexample.

## 1. Switch and conventions

Use \(x=-t,\ y=-s=x+d,\ v=\log U\). Set \(\chi(-x)=e^{x/2}F(x)\) for
\(0<x<8\), zero elsewhere, where
\[
 B(x)=10^{-6}\sum_{j=0}^{41}w_j e^{-200(x-(11+j)/20)^2},\qquad
 F(x)=B(x)\exp[-.001/x-.001/(8-x)].                         \tag{1}
\]
The integer list in increasing order is

```
12057,0,11049,4669,9857,7303,9850,8809,10246,9900,10764,10859,
11350,11836,12009,12958,12753,14353,13611,16173,14584,18658,
15619,22165,16589,27245,17228,34749,17041,46032,15104,63285,
9828,89698,0,124958,0,128525,103597,0,20442,4246
```

Thus the switch is smooth, positive throughout its open support, and
\(t_1=0,U_0=1\). Write \(K(A),S(A)\) for the question's functions at
\(a=\cosh A\), retaining primes for differentiation in **a**. The mode
index is suppressed. Define
\[
 L_K(x,v)=e^{3x/2}K'_n(e^{x+v}),\qquad L_S(x,v)=e^{3x/2}S'_n(e^{x+v}).
\]
By symmetry, the ordered integrand for the integrated mode \(I_n\) in
\(dx\,dd\) is
\[
 J(x,d)=2F(x)F(y)\int_0^\infty e^v L_K(x,v)
   [S(d)L_K(y,v)+K(d)L_S(y,v)]\,dv.                       \tag{2}
\]
Initially \(0<x<y<8\). The point-split limit follows at each fixed
\(U>1\) by domination (only a locally integrable logarithm in time).

## 2. Radial estimates and analytic continuations

The derivation of the following identities is in the first section of
`convergence.md`. Put \(p=1/2-in,\ T=\tanh(\pi n)\). Then
\[
 E_+(A)=S(A)+iT K(A)=\frac{e^{inA}}{\pi}\int_0^\infty
 \frac{e^{inu}\,du}{\sqrt{2\sinh(u/2)\sinh(A+u/2)}}
 =C e^{-pA}{}_2F_1(1/2,p;p+1/2;e^{-2A}),                 \tag{3}
\]
where \(C=\sqrt2\,\mathrm B(p,1/2)/\pi\). Use \(-n\) for \(E_-\).
At zero mode \(K=\partial_n E_+|_0/(i\pi)\). These continuations from
positive real arguments suffice throughout. Both functions solve
\(((a^2-1)Y')'+(n^2+1/4)Y=0\).

Here are detailed bounds used below. Write \(q(x)=1-e^{-2x}\),
\(z=x+i\eta,\ 0<x<8,\ |\eta|\le1/4\),
\(A=\operatorname{arccosh}(e^{v+z})=R+i\phi\) on the right half-plane
branch continued from real \(z\). Then \(\cosh R\ge e^{v+x}\),
\(\phi\) has the sign of \(\eta\), and
\[
 |\eta|\le |\phi|\le |\eta|/\sqrt{q(x)}.
\]
Indeed use the modulus and real part of cosh, and integrate
\(A_z=(1-e^{-2(v+z)})^{-1/2}\) vertically. In (3) the inverse square
root is bounded by \((\sinh R)^{-1/2}(e^u-1)^{-1/2}\); the latter
u-weight integrates to \(\pi\) and has mean \(2\log2\) by the beta integral.
An A derivative costs at most \(n+\tfrac12\coth R\). Consequently
\[
 |L_K(z,v)|,|L_S(z,v)|\le 2(n+5)(1+v)e^{-3v/2}
 q(x)^{-5/4}\exp(n|\phi|).                               \tag{4}
\]
For the analogous \(L_{E_\pm}\) replace the exponential by
\(e^{\mp n\phi}\). For zero mode the additional n derivative costs
\(|A|+u\) on the exponential and one on the differentiated prefactor;
\(|A|\le v+x+\log 2+\pi/2\) by the inverse cosh formula. These estimates
use \(1/T<1.01\) for positive integer n. The integrated squared v-weight
including \(e^v\) is \(5/4\).

For \(0<d\le8\), \(|K(d)|+|S(d)|\le4/\sqrt d\): the defining K integral
is at most \(1/\sqrt2\), and (3) bounds S by \((\sinh d)^{-1/2}\).
The same \(4/\sqrt{|d|}\) bounds
\[
 W(d+i\eta)=\pi^{-1}\int_0^\infty
 \cos(n\theta)(\cosh\theta-\cosh(d+i\eta))^{-1/2}d\theta
\]
for \(0<|d|\le8,\ 0<\eta\le1/2\), by the two sinh factors as in
`convergence.md`. Its upper boundary is \(S(|d|)+i\operatorname{sgn}(d)K(|d|)\).

For later use, on \(\Re d\ge0,\ .02\le |d|\le3.4,\ |\Im d|\le.04\)
the analytic time functions satisfy
\[
 |K(d)|+|S(d)|\le 1000 e^{n|\Im d|}.                     \tag{5}
\]
In (3) use \(|\sinh(d+u/2)|\ge .99|d|\) for \(u\le1\), and
\(\ge\sinh(u/2)\) thereafter; even multiplying by \(1+|d|+u\) for
the zero mode gives this loose bound. Near zero, with
\(z_*=-\sinh^2(d/2)\), the series are
\[
 K=2^{-1/2}\sum_{k\ge0} c_k z_*^k,\qquad
 S=\frac{\sqrt2}{\pi}\sum_{k\ge0} c_k z_*^k
 [b_k-\log\sinh(d/2)],                                   \tag{6}
\]
where \(c_0=1,\ b_0=-\gamma-\Re\psi(p)\),
\(c_k/c_{k-1}=((k-1/2)^2+n^2)/k^2\), and
\(b_k-b_{k-1}=1/k-(k-1/2)/((k-1/2)^2+n^2)\).
These recurrences follow by substitution in the radial equation. For the
constant, in the beta integral for (3) subtract 1 from the factor
\(v_*^{p-1}\); at \(e^{-2d}\to1\) the difference integrates to
\(-\gamma-\psi(p)\), while the unit term integrates to
\(2e^d\operatorname{atanh}(e^{-d})\). This also proves that
\(S+(2/\pi)K\log(d/h)\) is even analytic on \(|d|\le.04\) for any positive h.

## 3. The infinite angular tail

Here and below, bounds on mode energies are taken **after** time integration.
For \(n\ge161\) replace \(L_K\) by \(T L_K\) in both radial slots only.
The error in each product has factor at most \(4e^{-2\pi n}\). By (4)
and the real bounds below, the total error including multiplicity is
less than \(10^{-100}\) (even \(10^7\sum_{n\ge161}(n+5)^2e^{-2\pi n}\) suffices).
Write \(D=F L_{E_+}\) at fixed v. The modified ordered integrand before
v integration is
\[
 \Re[(\overline{D(x)}D(y)-D(x)D(y))W(y-x+i0)].            \tag{7}
\]
The conjugate term extends to the full square with factor 1/2, by
conjugation. Move x down and y up, independently, by imaginary distances
\(r(x),r(y)\), where \(r(x)=\min(x,8-x,1/4)\); continue the conjugate
using \(E_-\). For the other term keep d real and move x and y together
up by \(r=\min(r(x),r(y))\), at fixed d. These are ordinary contour
deformations: for the first one start with \(W(y-x+i\epsilon)\), then
take the upper boundary by the stated majorant. On the endpoint wedges
\(|\eta|\le\min(x,8-x)\) the flat factors decay, so closing segments
vanish. The path Jacobians have modulus at most 2 in either integral.

Define
\[
 P(x)=q(x)^{-5/4} B(x)\exp[-.0005/x-.0005/(8-x)].
\]
For both paths each radial factor, including F, is bounded by
\(2(n+5)(1+v)e^{-3v/2}P(x)e^{200r^2-nr}\) (or with y).
Indeed \(200u^2-nu\) is decreasing up to 1/4. We have \(P\le 4\): for
\(x\ge1/4\) use \(\sum w_j<10^6\), and for smaller x use
\(q(x)\ge x\) and \(B(x)\le.014e^{-200(.55-x)^2}\) (separate the first
center, the next nonzero center being .65). For example split the latter
range at .06 and maximize \(x^{-5/4}e^{-.0005/x}\) on the first piece.

For \(0<r\le1/4\), summing the geometric series and its first two
derivatives, using \(1-e^{-2r}\ge r\), gives
\[
 \sum_{n\ge161}(n+5)^2 e^{400r^2-2nr}
 \le e^{400r^2-322r}(166^2/r+332/r^2+2/r^3).             \tag{8}
\]
Multiplied by \(P(x)P(y)\) this is less than \(5\,10^{-13}\).
Indeed at \(r=1/4\) use 16; otherwise the endpoint attaining r has
\(P\le.014 r^{-5/4}e^{-.0005/r-200(.55-r)^2}\) (the upper endpoint is
even smaller). The combined quadratic exponent is
\(-60.5-102r+200r^2\le-60.5\); use
\(\sup r^{-b}e^{-.0005/r}=(2000b/e)^b\) for
\(b=2.25,3.25,4.25\), respectively, and 4 on the other factor.
Since \(\int_{[0,8]^2}|x-y|^{-1/2}dxdy<100\), allowing factors 2 for
multiplicity, 2 for two terms, 2 for Jacobians, 4 for W, and 5 for the
integrated radial prefactors gives
\[
                     2\sum_{n>160}|I_n|<10^{-7}.          \tag{9}
\]
The same estimates hold before v integration with the common integrable
weight. In particular both affine endpoints and the prescribed order of
limits are controlled independently of the finite-mode evaluation.

## 4. Exact affine integration for the finite modes

Set \(b=e^{-x}, c=e^{-y},\ \rho=c/b=e^{-d}\). For
\(Y=K_n(U/b),\ Z=K_n(U/c)\) or \(S_n(U/c)\) form
\[
 Q=(U^2-b^2)Y_U Z-(U^2-c^2)Y Z_U.
\]
The radial equation gives \(Q_U=(c^2-b^2)Y_U Z_U\). Thus the affine
integral of the two derivatives is \((Q(1)-Q(\infty))/(b^2-c^2)\).
At the lower end, writing \(A_x=\operatorname{arccosh}(e^x)\),
\(k_x=K(A_x),\ \dot k_x=\sinh A_x\,\partial_A K(A_x)\), and likewise
for the second function z, we have \(Q(1)/b=\dot k_x z_y-\rho k_x\dot z_y\).
At infinity the two values of \(Q/b\) are respectively
\[
 u_K=\frac{e^{-d/2}}{\pi}\frac{\sin(nd)}{T},\qquad
 u_S=\frac{e^{-d/2}}{\pi}\cos(nd),                        \tag{10}
\]
with \(\sin(nd)/T=d/\pi\) at zero mode. Indeed (3) has leading wave
\(C e^{(-1/2+in)A}\), \(|C|^2=2T/(\pi n)\) by gamma reflection, and
the two A arguments differ by \(d+O(U^{-2})\). The omitted relative
series terms and their A derivatives are \(O(e^{-2A})\). At zero mode
differentiate the wave in n, giving a linear polynomial in A times
\(e^{-A/2}\) with remainders \(O((1+A)e^{-5A/2})\). This proves (10)
without truncating the affine interval. In particular the infinity
boundary term is **not** set to zero.

Define
\[
 V_Z=\frac{2e^x\chi(-x)\chi(-y)}{1-\rho^2}
 (\dot k_x z_y-\rho k_x\dot z_y-u_Z).
\]
Then \(J=S(d)V_K+K(d)V_S\). The apparent poles at zero are removable
in each V by (2), and these two V functions are continued to negative
d by the same formula, not by interchanging the two radial functions.

## 5. Discretization proof for modes 0 through 160

All following estimates apply to both grids. Use
\[
 a=.06,\quad D=3.3,\quad b_*=a+D=3.36,\quad
 h=1/2000\ \text{or}\ 1/2200,\qquad H=4h.
\]
First restrict (2) to the rectangle \([a,b_*]\times[0,D]\) in x,d.
This lies inside the time triangle; outside it either \(x<a\) or
\(y>b_*\) or \(d>D\) with \(x\ge a\) (which also gives \(y>b_*\)).
For the first case \(P(x)\le2\,10^{-23}\cdot6000\), using
\(B(.06)<2\,10^{-23}\) and the maximum of
\(x^{-5/4}e^{-.0005/x}\). For the second \(P(y)<2\,10^{-50}\).
Thus (2),(4) give error less than \(10^{-9}\) **summed with multiplicities**:
for the first use
\(321\cdot2\cdot330^2\cdot(5/4)\cdot4\cdot(2\,10^{-23}\cdot6000)
\cdot4\cdot6\cdot.06\), since \(\int_0^8 d^{-1/2}dd<6\); for the
second replace the small P bound and .06 by \(2\,10^{-50}\) and 8.

We give details of the corrected midpoint rule to make its certification
independent of empirical convergence. For width s dividing the interval
length, the integral minus its composite midpoint sum for an analytic f
in a rectangle of half-height l is the left-end contribution
\[
 i\int_0^l\frac{f(\alpha+iu)-f(\alpha-iu)}{1+e^{2\pi u/s}}du          \tag{11}
\]
minus the corresponding right-end contribution, plus a remainder bounded
by \(2\,\text{length}\,\sup_{\rm horizontal}|f|/(e^{2\pi l/s}-1)\).
For instance, integrate \(f(z)\tan(\pi(z-\alpha)/s)\) around the rectangle;
the residues are \(-s f/\pi\), and on the top and bottom subtract the
limiting values \(i,-i\) of the tangent, respectively. This gives (11)
by Cauchy's theorem. An integrable logarithm at the left endpoint is
allowed by excising a semicircle of radius tending to zero.

### Outer x rule

Apply the ordinary midpoint rule with spacing H to the exact d integral.
For fixed real d use \(l=.03\). From (4), \(q(.06)^{-5/4}<16\),
\(1/\sqrt{q(.06)}<3\), and the Gaussian continuation, we have
\[
 |J(x+i\eta,d)|\le 10^9 d^{-1/2}e^{960|\eta|} B(x)B(x+d).
\]
The flat exponential factors have modulus at most one. At either endpoint
\(B(x)<2\,10^{-23}\). Thus after d integration the horizontal error is
at most \(2D\cdot4\cdot10^9 e^{28.8}/(e^{30\pi}-1)\), and the vertical
error is at most \(4\cdot4\cdot10^9\cdot2\,10^{-23}/(1000\pi-960)\).
Together these cost less than \(10^{-10}\) over all 321 signed modes.

### Inner d rule and its logarithmic correction

Fix any real x node. In (11) take \(s=h, l=.02\) on \([0,D]\).
The horizontal and right-end errors are negligible: on those three sides
\(|J|\le10^{18} B(x)B(x+\Re d)\) by (4),(5), using
\(160\cdot .02\cdot(3+1)=12.8\) in the wave exponent. On the right
\(B(x+D)<10^{-50}\). This costs less than \(10^{-30}\) per x node
before multiplication by H, since \(2\pi l/h\ge80\pi\).

At the left use
\[
 J=A_0(d)\log(d/h)+A_1(d),\quad A_0=-(2/\pi)K(d)V_K,
 \quad A_1=[S(d)+(2/\pi)K(d)\log(d/h)]V_K+K(d)V_S.         \tag{12}
\]
Both coefficients are analytic on the disk of radius \(R=.04\), and
bounded there by \(M=10^{30}\). To verify this use the integral (2) for
the V factors: \(\Re y\ge.02,\ q(.02)^{-5/4}<60\), so each V is bounded by
\[
 2\cdot330^2\cdot(5/4)\cdot16\cdot60
 \exp(.32+160\cdot.04/\sqrt{q(.02)})<4\,10^{22}.
\]
The time coefficients on the circle are bounded in sum by \(10^7\) by
(5), even reflection of the regular functions (6), and
\(|\log(d/h)|<7\) on the right semicircle. The maximum principle applies.

Interpolate each coefficient in \(w=d/h\) at the 40 nodes
\(w_j=j+1/2,\ -20\le j<20\), with a polynomial of degree at most 39.
At negative nodes use the even continuations of the time coefficients,
so the logarithm subtracted from real data is \(\log|w_j|\). Denote the
polynomials by \(P_0,P_1\). For \(0\le u\le l\) the Cauchy interpolation
remainder at \(\pm iu\) in d is bounded for each coefficient by
\[
 2M\prod_{j=0}^{19}\frac{h^2(j+1/2)^2}{R^2-h^2(j+1/2)^2}
 \cosh(\pi u/h)\le 2.2\,10^{-11}\cosh(\pi u/h).             \tag{13}
\]
Indeed on the integration circle the paired node polynomial factors have
modulus at least the displayed denominators, \(R/(R-l)=2\), and the
extra product at imaginary argument is bounded by the Euler product for
cosh. The rational product is below \(1.1\,10^{-41}\) already at \(R/h=80\).
In (11), \(\cosh(\pi w)/(1+e^{2\pi w})=e^{-\pi w}/2\). Hence the error
is below \(10^{-12}\) per node: use
\(\int_0^\infty e^{-\pi w}(1+\pi/2+|\log w|)dw<4\), splitting at one.
We extend the polynomial correction integral to infinity. Each Lagrange
basis polynomial at \(iw\) is bounded by \(\cosh(\pi w)\): at zero its
absolute value is at most one (by the product of paired nodes, or
\(\prod_{k=0}^{19}(k+1/2)^2/(|w_j|(j+20)!(19-j)!)\)); moving to iw
costs at most the full cosh product. Thus the extension error is at most
\(40Mh\int_{40}^\infty e^{-\pi w}(3+w)dw<10^{-20}\).

For clarity, the correction **added** to the midpoint sum is h times
the linear functional on \(P_1(w)+P_0(w)\log w\) having moments
\[
 w^k\mapsto-\zeta(-k,1/2),\qquad
 w^k\log w\mapsto\zeta'(-k,1/2).                         \tag{14}
\]
Indeed (11) on \(w^s\) extended to infinity equals, after dividing by h,
\(-2\sin(\pi s/2)\int_0^\infty r^s/(1+e^{2\pi r})dr
=-(2^{-s}-1)\zeta(-s)\) by the alternating series and the zeta functional
equation, with removable values by continuity. Differentiate at k for the
logarithm. `corrections()` uses \(\zeta(z,1/2)=(2^z-1)\zeta(z)\).
For a basis function its log moment is reduced by its plain moment times
\(\log|w_j|\), since the input is the real combination in (12) rather
than \(A_1\) alone. Thus all inner-rule errors together cost less than
\(321 D\cdot 2\,10^{-12}<3\,10^{-9}\).

## 6. Reproducible finite enclosure

Run `python certify.py` with `python-flint==0.9.0` (do not disable
assertions). `python certify.py --fine` repeats at 240 instead of 210 bits
with the smaller h. Both use real and complex Arb balls. The only float
used to choose a series length is followed by a rigorous ball inequality
checking that length. The elapsed seconds in the output are not used.
For the approximations just described, including angular multiplicity,
both calculations give
\[
 -0.00003129 < \widehat I_0+2\sum_{n=1}^{160}\widehat I_n
               < -0.00003128.                             \tag{15}
\]
Some implementation details for verification:

* With \(m=D/h\), x indices are \(i=2,6,\ldots,m-2\) in units h from a.
  The y table has \(y=a+(j+1/2)h\), \(-20\le j<m\). The five products
  of real ball polynomials compute correlations: reversing the x array
  of length m, coefficient \(m-1+20+k\) pairs i with \(j=i+k\), i.e.
  \(d=(k+1/2)h\). The x weight is \(e^x\chi(-x)\), the y weight
  \(\chi(-y)\). The first four products supply the two lower-boundary
  terms for each Z, the fifth the infinity terms. For negative d the
  sine term changes sign and both infinity terms acquire the appropriate
  reversed exponential. Entries with \(y\ge b_*\) are dropped. This
  affects only the positive uncorrected midpoint sum or the 40 correction
  nodes. In the former bound the integrand by \(10^9d^{-1/2}10^{-50}\)
  and use \(h\sum d^{-1/2}\le2\sqrt D\). In the latter the same bound
  with \(|d|\) holds also for the real negative-node combination, and
  for \(A_0\), by (2),(4) with both real radial arguments \(\ge.05\)
  (when y is this large both are actually above 3). Each correction
  weight has modulus below 10 by the basis bound following (13) and
  (11), including the subtraction of \(\log|w_j|\). The total omitted
  contribution is below \(10^{-34}\).
* `wave` uses (3) and the hypergeometric derivative. Where summed by
  hand, the coefficients have modulus at most one by the consecutive
  ratio. For argument \(q=e^{-2A}\), the tails starting at L of the
  series and its \(q\partial_q\) derivative are bounded by
  \(q^L(L+2)/(1-q)^2\), checked below \(10^{-30}\) and enclosed by adding
  balls. At zero mode the regular solution is evaluated directly from
  its hypergeometric series as continued by Arb.
* For time arguments below .15 use (6) through k=79. Subsequent term
  ratios of the regular series are below .03 because
  \(\sinh^2(.075)(1+160^2/80^2)<.03\); the bracket changes by less than
  one per step. Thus the two tails are each less than the magnitude of
  the last regular term times one plus the absolute last bracket, checked
  below \(10^{-30}\). All powers, constants and interval enlargements in
  the computation use ball arithmetic; the final assertion checks (15).

Adding the absolute error allowances in Sections 3, 5 and 6 costs less
than \(10^{-6}\). Equation (10) accounts for both affine ends exactly.
Consequently (15) proves the stated strict negative enclosure for the
prescribed symmetric-cutoff limit. No extrapolation in angular number,
affine distance, or mesh spacing is used for its sign.
