# How much energy can a hidden pair cost?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Mathematical results below are submitted for review.

## 1. A question about exact homodyne data

Fix $m\ge1$ distinct directions $\Theta$ modulo $\pi$. In oscillator units let
$$
Q=x,\quad P=-i\partial_x,\quad F_\theta h_n=e^{-in\theta}h_n,\quad
E(h)=\|Qh\|^2+\|Ph\|^2.
$$
Here $h_n$ are the real normalized Hermite functions in increasing order, with $E(h_n)=2n+1$. Allow the whole quadratic form domain $xh,h'\in L^2(\mathbb R)$, with weak derivative. The density of $X_\theta=Q\cos\theta+P\sin\theta$ is $|F_\theta h|^2$; take the usual self-adjoint closure from Schwartz space.

Call orthonormal $f,g$ **partners** if these densities agree a.e. on the whole line for every $\theta\in\Theta$. Write $A=(E(f)+E(g))/2$ and $A_*(\Theta)$ for the infimum over partners, with empty infimum $+\infty$.

**Open.** Is $A_*(\Theta)<\infty$ for every such $\Theta$? This is the finite-energy question of Fang and Hou [1, §5.4], for orthogonal partners without an additional reflection constraint. Their Theorem 1.1 states existence in unrestricted $L^2$, even with reflection. Neither a common energy budget across families nor Schwartz regularity is requested.

**What we can show.** Include the wraparound gap in the ordered angles on the circle of length $\pi$. Let $\Delta$ be the largest gap and $\alpha=\pi/\Delta$.

* $A_*(\Theta)\ge 1+\alpha$. Equality holds **exactly for equal spacing**. Then the minimizers are unique up to phases and interchange. Sections 2–3.
* With imperfect data there is an explicit necessary tradeoff. Conversely any finite family admits exponentially close laws at growing energy. Section 4.
* Integer directions admit exact partners with an explicit budget, using a variant of the Zak construction of [3]. A linear canonical change of variables gives further families. Sections 5–6.
* There is a sequence of finite tests equivalent to existence **at a fixed budget**. Its quantifiers explain why ever larger exact truncations or increasingly accurate fits can mislead. Section 7.

For existence, requiring orthogonality costs no generality. Given two distinct pure states of finite energy with the same laws, subtract their projections. This nonzero traceless self-adjoint difference has rank two and opposite eigenvalues. Its orthogonal unit eigenvectors lie in the original form-domain span, and their projection difference is a scalar multiple of the original one, so all the laws still agree [1, §5.1]. The energy budget need not be preserved.

The lower bound diverges on finer uniform grids. On such grids it is the least possible **average** energy, not merely the cost of one particular construction.

\newpage

# 2. A trace identity and a wedge bound

For orthonormal $f,g$ of finite energy, let $T=|f\rangle\langle f|-|g\rangle\langle g|$ with kernel $K(x,y)=f(x)\overline{f(y)}-g(x)\overline{g(y)}$. For $z=(\xi,\eta)$ put $r=|z|$ and use $d\nu=d\xi\,d\eta/(2\pi)$. Write
$$
\begin{aligned}
 W(z)h(x)&=e^{i\xi(x+\eta/2)}h(x+\eta),\\
 \chi(z)&=\operatorname{Tr}(TW(z))
   =\int e^{i\xi s}K(s+\eta/2,s-\eta/2)\,ds .
\end{aligned}
$$
Along $z=t(\cos\theta,\sin\theta)$ this is the difference of the two characteristic functions, since $W(z)=\exp(itX_\theta)$ there [1, §5.1]. In particular $\chi$ vanishes on the full measured lines for partners. Also $\chi$ is $C^1$ on the whole plane: translation of $h$ is differentiable in norm for $h'\in L^2$, and modulation of a translate is differentiable in norm for $xh\in L^2$. The derivative vectors are continuous by strong continuity of translation and modulation applied to $h,h',xh$ and the translation rule for $xh$.

**Normalization.** Plancherel and the unit Jacobian of $x=s+\eta/2,\ y=s-\eta/2$ give
$$
\begin{aligned}
 \int|\chi|^2\,d\nu&=\|K\|_2^2=2,\\
 \int\left(|\nabla\chi|^2+\frac{r^2}4|\chi|^2\right)d\nu
 &=\tfrac12\int\left(|K_x|^2+|K_y|^2+(x^2+y^2)|K|^2\right)dx\,dy\\
 &=E(f)+E(g)=2A.
\end{aligned}
$$
Indeed $\partial_\xi$ supplies $is$, while $\eta^2/4$ completes $s^2$ to $(x^2+y^2)/2$. The other two terms use $(K_x-K_y)/2$ and $(K_x+K_y)/2$. These are weak derivative identities, or follow by truncating both Hermite expansions in form norm. Cross terms on the kernel side vanish by orthogonality in the untouched variable.

**Angular cost.** In polar coordinates write $u(r,\phi)=\chi(z)$. On each sector between consecutive measured rays the angle length $\delta$ is at most $\Delta$. For partners, the interval sine expansion with zero endpoints gives
$$
 \int_{\rm sector}|u_\phi|^2\,d\phi\ \ge\
 (\pi/\delta)^2\int_{\rm sector}|u|^2\,d\phi .
$$
Hence $D=\int|u_\phi/r|^2d\nu\ge\alpha^2 B$ for $B=\int |u/r|^2d\nu$. Here and below both copies of each gap on the full circle are included.

\newpage

# 3. When can equality hold?

**Radial cost.** For any such orthonormal pair, even without exact agreement, $B<\infty$ since $\chi$ is $C^1$ with $\chi(0)=0$ and square integrable. Completing the square gives
$$
 \int\left|u_r-\left(\frac{\alpha}{r}-\frac r2\right)u\right|^2d\nu
  = 2A-D+\alpha^2 B-2(1+\alpha). \tag{1}
$$
Indeed the cross term after including the polar Jacobian is $-(\alpha-r^2/2)\partial_r|u|^2$. The boundary at zero vanishes. At infinity take radii tending to infinity with $r^2\int |u(r,\phi)|^2d\phi\to0$, available by the $L^2$ integral with weight $r\,dr$. All the integrated terms converge. Thus partners have $A\ge1+\alpha$.

**Matching across the rays.** Equality requires a zero function on shorter sectors and a first sine mode on each sector of length $\Delta$. The zero square in (1) then gives, on each longest sector starting at $\beta$,
$$
 u(r,\phi)=c_\beta r^\alpha e^{-r^2/4}\sin(\alpha(\phi-\beta)).
$$
The a.e. descriptions extend by continuity on sector interiors. At a common ray the angular derivatives must agree at every positive radius, by the $C^1$ property. A zero sector forces the next sector to vanish, and hence all of them, contradicting the norm. Thus all gaps are $\pi/m$, $\alpha=m$, and successive coefficients have opposite signs. This leaves only one complex line of characteristics.

**Attainment.** If $\theta_j=\theta_0+j\pi/m$ for $0\le j<m$, take
$$
 f,g=\frac{h_0\ \pm\ i e^{im\theta_0} h_m}{\sqrt2}.
$$
The Hermite construction is as in [2, Proposition 3]; here the relative coefficient after rotation is $\pm i(-1)^j$, so the densities agree. The vectors are orthonormal and each energy is $m+1$. This includes one direction and the two perpendicular directions. Injectivity by Plancherel makes any minimizing $T$ a scalar multiple of this example's $T$. Self-adjointness and the norm force the scalar to be $\pm1$. Its nonzero eigenspaces give the claimed uniqueness. For even $m$ the displayed pair is not exchanged by reflection.

**Strictness at the infimum.** Bounded form balls are compact in $L^2$: beyond the first $d$ levels the squared tail is at most $E/(2d+1)$ for energy budget $E$, and energy is lower semicontinuous by finite partial sums. The constraints pass to limits by unitarity and $\||a|^2-|b|^2\|_1\le(\|a\|+\|b\|)\|a-b\|$. Every finite infimum is attained, proving strictness for each fixed nonuniform family.

\newpage

# 4. Imperfect agreement is different

Suppose each measured density difference has $L^1$ norm at most $0<\epsilon\le1$. The following necessary condition applies to any orthonormal pair of finite energy. With the same notation as above,
$$
\begin{aligned}
 J&=\epsilon^2\left(\tfrac12+\log(2\sqrt A/\epsilon^2)\right),\\
 2(1+\alpha-A)&\le 2\alpha\sqrt{2AJ}+\alpha^2 J+2\alpha^2\epsilon^2 .
\end{aligned}\tag{2}
$$
In particular a strict energy deficit below the wedge bound forces a positive measurement error, even without compactness arguments.

On each measured ray, $|\chi|\le\min(\epsilon,2\sqrt A\,r)$. The first bound is Fourier domination. The second follows from $|e^{itx}-1|\le |tx|$ and $\|X_\theta h\|\le\sqrt{E(h)}$ applied to both states. On each sector subtract the linear interpolant in angle of the two endpoint values. Its derivative is the mean angular derivative, so the remaining derivative's squared norm does not increase. The zero-endpoint inequality and the triangle inequality now give
$$
 \left(\int_{r<R}|u/r|^2d\nu\right)^{1/2}
 \le\frac{\sqrt D}{\alpha}
 +\left(\int_0^R \min(\epsilon,2\sqrt A\,r)^2\,\frac{dr}{r}\right)^{1/2}.
$$
For $R=1/\epsilon$ the last integral is $J$ since $A\ge1$. Outside, the contribution to $B$ is at most $2/R^2$. Use (1) and $D\le2A$ to obtain (2).

## Exponential accuracy with growing energy

Take opposite coherent states $v_\pm$ with centers $\pm(q,p)$ of radius $s>0$, in the direction perpendicular to the midpoint of a largest gap. Explicitly
$$
 v_+(x)=e^{ip(x-q/2)} h_0(x-q),\qquad v_-(x)=v_+(-x),\qquad
 b=\langle v_+,v_-\rangle=e^{-s^2}.
$$
Set $e=(v_++v_-)/\sqrt{2(1+b)}$, $o=(v_+-v_-)/\sqrt{2(1-b)}$ and $f,g=(e\pm i o)/\sqrt2$. They are orthonormal. Each energy is $1+s^2\coth(s^2)$: the diagonal oscillator forms on $v_\pm$ equal $1+s^2$, the cross form equals $(1-s^2)b$ by Gaussian integration and the even and odd parts decouple.

Rotation sends these packets to Gaussians in modulus centered at $\pm a$, $a=q\cos\theta+p\sin\theta$, by conjugating the displacement of $h_0$. The density difference in absolute value is bounded by $2|F_\theta v_+|\,|F_\theta v_-|/\sqrt{1-b^2}$ by expanding the imaginary part of the even-odd product. Its integral is at most
$$
 2e^{-a^2}/\sqrt{1-b^2}\le 2\exp[-s^2\sin^2(\Delta/2)]/\sqrt{1-b^2}.
$$
Thus fits converging rapidly to zero error can escape every fixed energy budget.

\newpage

# 5. An explicit budget on a lattice

Assume each measured direction has a nonzero integer representative $(a_j,b_j)$ and let $L=\max_j (|a_j|+|b_j|)$. We give a direct variant of the rational-slope Zak method [3, Corollary II.3]. The existence mechanism is known. Here the size of the packets yields the budget
$$
 A_*(\Theta)\le \pi/2+16\pi m^2 L^2. \tag{3}
$$

**Commuting modular readings.** Put $\ell=\sqrt{2\pi}$ and on the cell $[-1/2,1/2)^2$ define
$$
 (Zh)(t,u)=\sqrt\ell\sum_{n\in\mathbb Z} h(\ell(t+n))e^{-2\pi i n u}.
$$
This is unitary by partition into cells followed by Fourier series. The operators $e^{i\ell Q},e^{i\ell P}$ become multiplication by $e^{2\pi it},e^{2\pi iu}$ respectively. Thus $e^{i\ell(a_jQ+b_jP)}$ becomes multiplication by
$$
 (-1)^{a_j b_j} e^{2\pi i(a_jt+b_j u)}
$$
by the Weyl formula. Two packets whose images under this multiplier lie in disjoint arcs (essential ranges on their supports) have disjoint spectral supports for $a_jQ+b_jP$: pull back the arcs by $x\mapsto e^{i\ell x}$. This suffices for disjoint densities of the full real readings, not just separation of expectations.

**Two squares.** Choose $d\in[-1/2,1/2)^2$ with distance of $(a_j,b_j)\cdot d$ to the nearest integer at least $1/(3m)$ for every $j$. Uniform $d$ makes each nonzero integer projection uniform modulo one, so the union of bad sets has area at most $2/3$. Use square packets centered at $\pm d/2$ of half-width $w=1/(8mL)$. Their closures are internal to the cell. For each multiplier the projected half-width in turns is at most $Lw=1/(8m)$. The two arcs are disjoint for every $j$.

**Form calculation.** Use as each real unit packet $G$ the product of translated copies of $w^{-1/2}\cos(\pi x/(2w))$ on $[-w,w]$, zero elsewhere. For $h=Z^{-1}G$,
$$
 E(h)=\ell^2\|tG\|^2+\ell^{-2}(\|G_t\|^2+\|G_u\|^2)
 \le\pi/2+\pi/(4w^2).
$$
Indeed $Q$ acts as $\ell t+i\partial_u/\ell$ and $P$ as $-i\partial_t/\ell$; the real packet kills the mixed term. The formulas follow first for interior smooth functions by Fourier inversion, then in $H^1$ by approximation with support away from the seams. Each derivative norm is $\pi/(2w)$. The inverse packets are orthogonal by disjoint support. Their normalized sum and difference have equal laws and preserve the average energy, proving (3). Using smooth bumps instead gives Schwartz partners by repeated integration by parts in $u$, also after any $t$ derivatives; no seam terms occur.

\newpage

# 6. Which directions are covered?

Let $z$ denote a column of coefficients of $X_z=z_1Q+z_2P$. If $S\in SL(2,\mathbb R)$ carries the measured lines to directions admitting a construction, implement
$$
 U^* X_z U=X_{Sz}.
$$
Such unitaries preserve Schwartz space. For instance use rotations by $F_\theta$ and reciprocal dilations by rescaling the argument, then use the singular value decomposition (the two orthogonal factors can both be chosen proper). This also gives the form-domain bound
$$
 E(Uh)\le\|S\|_{\mathrm{op}}^2 E(h)
$$
by acting on the two components $Qh,Ph$. It follows first on Schwartz space, then by closure and Hermite truncation. Pull back partners by applying $U$ to the two constructed states. Scalar multiples of a direction merely rescale the outcome. Thus (3), multiplied by $\|S\|_{\mathrm{op}}^2$, also works when the transformed lines admit integer representatives.

Three distinct projective directions can be sent to any three of the same cyclic order: use the unique real fractional linear map on an ordered triple, whose positive determinant can be normalized to one. This recovers the three-direction mechanism of [2, Proposition 4]. For four or more lines, send the first three to slopes $0,1,\infty$ in cyclic order. If the remaining slopes in that frame are rational, section 5 applies. Independently, if a frame puts all angles on a rotated regular grid of size $k$, section 3 gives the upper budget $(k+1)\|S\|_{\mathrm{op}}^2$. Directions omitted from a grid impose no conditions.

**A useful test family.** For slopes $0,1,\infty,\pi$ the fourth normalized slope is transcendental. A change of order of the triple gives only rational fractional transformations of that invariant. Integer directions have rational cross ratios. The slopes of a regular grid after removal of its common rotation are algebraic or infinite, by roots of unity; hence their cross ratios are algebraic. Projective invariance rules out both reductions, as in the obstruction discussed in [2, §4]. This says nothing against other constructions.

**A separate obstruction to finite searches.** At two angles whose difference divided by $\pi$ is irrational, even very long *finite* Hermite expansions cannot be distinct partners [4, Theorem 5.5]. In the above example this applies to $0$ and $\arctan\pi$: the tangent of a rational multiple of $\pi$, when finite, is algebraic. This also happens for some integer directions such as slopes $0,2$: if $\tan\theta=2$ then $2\cos(2\theta)=-6/5$, which cannot be an algebraic integer. Thus on this last pair exact finite Hermite searches always fail even though section 5 succeeds.

\newpage

# 7. Finite tests with the right quantifiers

For fixed $\Theta$ and $C\ge1$ define $\mathcal T_d(C)$, $d=1,2,\ldots$, as follows. Seek $a,b$ in the complex span of $h_0,\ldots,h_{d-1}$ with
$$
\begin{gathered}
 E(a)+E(b)\le 2C,\qquad \tau=2C/(2d+1),\\
 1-\tau\le\|a\|^2,\|b\|^2\le1,\qquad |\langle a,b\rangle|\le\tau.
\end{gathered}
$$
For every measured angle and $0\le k<d$ impose
$$
 \left|\int \frac{x^k e^{-x^2}}{k!}
       (|F_\theta a|^2-|F_\theta b|^2)\,dx\right|\le 4\sqrt{\tau}.
$$
The test functions are bounded by one: for $|x|>1$ use $|x|^k/k!\le e^{|x|}$. With algebraic direction cosines and sines and rational $C$, these are real semialgebraic feasibility problems. Indeed the remaining Gaussian moments after expanding the Hermite polynomials are
$$
 \frac1{\sqrt\pi}\int x^{2j}e^{-2x^2}\,dx
 =\frac{(2j-1)!!}{4^j\sqrt2},
$$
with odd moments zero and $(-1)!!=1$.

**Equivalence.** $A_*(\Theta)\le C$ iff every $\mathcal T_d(C)$ is feasible. For necessity take an attaining pair and project onto the first $d$ levels. Each squared tail is at most $\tau$. Orthogonality of the projections to the tails gives the inner product tolerance by Cauchy–Schwarz. The density inequality of section 3 gives the stated test tolerance.

For sufficiency take one witness at each dimension. Compactness yields a common subsequence converging strongly to two orthonormal vectors of total energy at most $2C$. Every fixed test passes to exact equality. For each angle let $\mu$ be the finite signed difference of the limiting laws. The entire function $\int e^{zx-x^2}\,d\mu(x)$ has all derivatives zero at zero; domination on compact sets follows from Gaussian decay. Its imaginary-axis restriction and Fourier uniqueness give $e^{-x^2}\mu=0$, hence $\mu=0$.

Thus the question is whether for **each** family there is **one** positive integer $C$ making every test feasible. A disproof can instead fix one family and show that for **every** such $C$ some dimension is infeasible. A growing budget, a truncated exact-data failure or a finite run of feasible tests does not decide these quantifiers.

\newpage

# 8. What the examples verify

![](homodyne.png)

**Four equally spaced directions, $E(f)=E(g)=5$.** The left panel shows the signed Weyl difference up to scale. It is proportional to $\operatorname{Im}[(\xi+i\eta)^4]$ times a Gaussian. At $\pi/4$ the full densities coincide. At $\pi/8$ they separate. No sampling of these curves is used to check equality.

The example checker verifies normalization, orthogonality, each energy, and equality of the complete polynomial factors after removal of the common density Gaussian. It also checks disjoint arcs by rational arithmetic for a six-direction Zak example. Mutations test rejection of incorrect phase, angle, norm, orthogonality, energy, support and cell location. The separate audit transforms kernels by Gaussian moments, including a nonsymmetric test where kinetic and potential terms differ. Its direct numerical packet integrals are diagnostics.

**Scope.** The proofs in sections 2–7 do not depend on these calculations. They give neither a universal finite-energy construction nor a family with infinite minimum. The positive gap above the lower bound for a fixed nonuniform family is qualitative. No uniform gap in the number of directions or rapid decision procedure for the finite tests is asserted.

## Sources

[1] X. Fang and S. Hou, [The Pauli Problem for Finitely Many Quadratures](https://arxiv.org/abs/2612.01046v1), preprint, 1 Dec 2026, Theorem 1.1 and [§5.4](https://arxiv.org/pdf/2612.01046v1#page=12). We use the question, not the proof of the unrestricted theorem.

[2] C. Carmeli, T. Heinosaari, J. Schultz and A. Toigo, [Nonuniqueness of phase retrieval for three fractional Fourier transforms](https://doi.org/10.1016/j.acha.2014.11.001), Appl. Comput. Harmon. Anal. 39 (2015), 339–346. [Preprint](https://arxiv.org/abs/1411.6874v1), §4.

[3] S. Andreys and P. Jaming, [Zak transform and non-uniqueness in an extension of Pauli's phase retrieval problem](https://doi.org/10.1007/s10476-016-0301-z), Anal. Math. 42 (2016), 185–201. [Preprint](https://arxiv.org/abs/1501.03905v1).

[4] P. Jaming, [Uniqueness results in an extension of Pauli's phase retrieval problem](https://doi.org/10.1016/j.acha.2014.01.003), Appl. Comput. Harmon. Anal. 37 (2014), 413–441. Numbering of Theorem 5.5 refers to this [preprint](https://arxiv.org/abs/1009.3418v1).
