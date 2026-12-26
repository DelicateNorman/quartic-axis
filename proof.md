# Can anisotropy beat axial tuning?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*An acoustic polarization question and partial results for review.*

## 1. What is measured

Consider a three-component elastic wave with direction $n\in S^2$ and small positive dimensionless wave number $k$. Set the density to one. For a real positive definite symmetric stiffness $C$, use engineering strain order $11,22,33,23,13,12$, with doubled shear strains. Define
$$
 B(n)=\begin{pmatrix}
 n_1&0&0\\0&n_2&0\\0&0&n_3\\
 0&n_3&n_2\\n_3&0&n_1\\n_2&n_1&0
 \end{pmatrix},
 \quad
 \Gamma_C(n)=B(n)^T C B(n),\quad J_n v=i\,n\times v .
$$
Take the squared-frequency matrix to be
$$
 k^2 D,\qquad D=\Gamma_C(n)+kJ_n .
$$
This is an ideal long-wave model with a fixed chiral coefficient. The correction to squared frequency comes from a cubic symbol $i|q|^2 q\times$ with $q=kn$. It is Hermitian and respects $D(k,-n)=\overline{D(k,n)}$. The model is stable for small $k$ by compactness and positivity of the elastic term.

Let $u_j$ be unit eigenpolarizations. Measure
$$
 P_C(k)=\frac1{4\pi}\int_{S^2}\sum_{j=1}^3
          |u_j^*J_n u_j|^2\,d\Omega .
$$
This measures mean squared circular polarization along propagation, summed over the three branches. The signed sum would vanish by trace. This is a polarization statistic, not a thermal angular momentum or scattering intensity.

\newpage

## 2. A design problem at a quartic contact

Use the transversely isotropic reference
$$
 C_*=\begin{pmatrix}
 4&2&1&0&0&0\\
 2&4&1&0&0&0\\
 1&1&5&0&0&0\\
 0&0&0&2&0&0\\
 0&0&0&0&2&0\\
 0&0&0&0&0&1
 \end{pmatrix}.
$$
Allow a family $C(k)$ of positive definite real symmetric matrices with $\|C(k)-C_*\|=O(\sqrt{k})$, in any fixed matrix norm. The constant is not prescribed. This means comparing designs for a chosen wavelength, not introducing a nonlocal stiffness into one material. No regularity in $k$ is required. At all sufficiently small $k$ the spectrum is simple at the equator near $(1,0,0)$, so its analytic discriminant is nonzero almost everywhere. Ignore the null set of ties.

**Question.** For every such family, is
$$
 \limsup_{k\downarrow0}\frac{P_{C(k)}(k)}{\sqrt k}
 \ \le\ \max_{b\in\mathbb R} A(b),
 \qquad A(b)=\int_0^\infty\frac{dt}{1+t^2(t-b)^2/4}\ ? \tag{1}
$$
The right side is about $2.74203762634$. We show that it is the optimal value retaining axial symmetry, and that a strictly local maximum persists against all effective lower-symmetry perturbations. What is unknown here is global optimality.

In the reference, two shear branches separate only in fourth order in the tilt angle. A perturbation of order $\sqrt k$ in the quadratic angular splitting competes with that separation and with chirality at angles of order $k^{1/4}$. Adjusting the splitting opens a larger region of nearly circular motion. Can breaking the symmetry enlarge its integrated signal further?

\newpage

## 3. An equivalent finite-dimensional question

For $z=X+iY$ define
$$
 F(z)=z^2|z|^2+a z^2+b_0|z|^2+c\bar z^2+d z+e\bar z+f,
 \qquad a\in\mathbb R,\qquad b_0,c,d,e,f\in\mathbb C,
$$
and
$$
 \mathcal P(F)=\frac1\pi\int_{\mathbb R^2}
                      \frac{dX\,dY}{1+|F(z)|^2/4}.
$$
**Reduction.** The supremum in the design problem (the supremum of the left side of (1)) is exactly the maximum of $\mathcal P$ over these eleven real parameters. Each polynomial is attainable as a limit. The maximum exists, with the functional tending to zero as the parameter norm goes to infinity. In particular a disproof needs just one polynomial and a strict integral inequality. The axial subfamily is $F=z^2(|z|^2-b)$.

**Other results.** For a fixed stiffness with finitely many degeneracy directions of $\Gamma_C$ and no triple eigenvalue, $P_C(k)=O_C(\sqrt k)$. At $C_*$ the coefficient is $\pi/2$. This fixed-stiffness bound does not establish (1), where the stiffness and directions of small gaps can both change with $k$.

Sections 4–6 give the fixed-stiffness argument. Sections 7–12 prove the reduction, including perturbations that are large after rescaling. Sections 13–15 prove uniqueness in the axial family and strict local optimality in the full integral. The numerical search in Section 16 is exploratory.

The setting is motivated by the distinction between individual and grouped polarizations in lattice calculations [1] and by the theory of acoustic axes [2,3]. No measured force constants or fitted material parameters are assumed.

\newpage

## 4. Local coordinates for an acoustic axis

An acoustic axis here means a direction where two elastic eigenvalues agree. Away from the axes the integrand is $O(k^2)$. More precisely for minimum gap $g$ it is bounded by $K\min(1,k^2/g^2)$. For $g>4k$ expand a perturbed eigenvector in the real unperturbed eigenbasis. Weyl's bound and projection onto the other eigenvectors give a component of norm $O(k/g)$ there. Real vectors have zero expectation of $J_n$. For smaller gaps use $\|J_n\|=1$.

Near a double direction use $n=(x,y,1)/\sqrt{1+x^2+y^2}$ in a rotated frame. Use fixed real polarization coordinates with the simple eigenvector last, independently of the direction coordinates. Multiply $\Gamma$ by $1+x^2+y^2$ and subtract a scalar making the leading two-by-two block traceless. Write the result as
$$
 \begin{pmatrix}T(A)&v\\v^T&D\end{pmatrix},\qquad
 T(A)=\tfrac12\begin{pmatrix}\Re A&\Im A\\\Im A&-\Re A\end{pmatrix},
 \quad w=v_1+i v_2 .
$$
All entries have degree at most two, $A(0)=w(0)=0$, $D(0)=D_0\ne0$. Solve $G=D+|w|^2/(2G)$ on the real analytic branch near $D_0$. Put
$$
 \lambda_*=D-G,\qquad L=A-w^2/G .
$$
At $\lambda_*$ the Schur complement is exactly $T(L)$. Elimination by a congruence with bounded factors and inverses gives a block diagonal matrix with blocks $T(L),G$ after subtracting $\lambda_*$. Thus the two small singular values are comparable to $|L|$, by the singular-value min-max principle. The two nearby eigenvalues straddle $\lambda_*$ by inertia if $L\ne0$. The physical elastic gap is therefore comparable to $|L|$ locally, also for small changes of stiffness.

\newpage

## 5. How flat can an isolated axis be?

Use subscripts for homogeneous terms at a fixed double direction. We estimate the sublevel area $|\{|L|\le u\}|$ in a small disk. If either the linear term or, in its absence, the quadratic term is nonzero, some real component has a directional derivative of order one or two bounded away from zero. Slicing gives $O(\sqrt u)$. We use the elementary one-dimensional estimate: a nonvanishing first derivative bounded away from zero gives length $O(u)$ by monotonicity; for a second derivative, remove the interval where the first derivative has size at most $\sqrt u$ and apply the first estimate on the remaining pieces.

Otherwise $A=w_1^2/D_0$ exactly and the cubic term of $L$ is
$$
 L_3=w_1(D_1w_1/D_0^2-2 w_2/D_0).
$$
If this term is nonzero it has no real direction of vanishing order three on the unit circle. Indeed a quadratic factor has order at most two; a common real zero with the linear factor would force $w_1=w_2=A=0$ along a line, contrary to isolation. Thus on each of finitely many angular arcs some real component of $L_3$ or its first or second angular derivative is bounded away from zero. The same holds for $L/r^3$ for small radii $r$, by smooth Taylor expansion. The sublevel area is bounded by a constant times
$$
 \int_0^{r_0} r\min(1,\sqrt{u/r^3})\,dr=O(\sqrt u).
$$

If $L_3=0$ and $w_1=0$ identically, then $L=-w_2^2/G$. Isolation forces $w_2$ to have no real zero direction, giving $|L|\asymp r^4$. The remaining case is cancellation of the cubic with a nonzero linear coupling to the third polarization.

\newpage

## 6. Fourth-order contact

When $L_3=0$ and $w_1\not\equiv0$ we have $w=w_1(1+l)$, $l=D_1/(2D_0)$. Again $w_1$ cannot vanish on a real direction. Put $G_*=D_0(1+l)^2$. Direct substitution into the equation for $G$ gives
$$
 G_*-D-\frac{|w|^2}{2G_*}
 =D_0 l^2-D_2-\frac{|w_1|^2}{2D_0} .
$$
The right side is a real quadratic form. By local uniqueness of the branch and
$$
 L=\frac{w_1^2}{D_0}\left(1-\frac{G_*}{G}\right),
$$
a real zero direction of that quadratic form would again give a full line of degeneracies. It is therefore definite. The derivative in the scalar equation for $G$ is bounded above and below by positive constants. We obtain $|L|\asymp r^4$ in this case too.

These arguments prove the $O(\sqrt u)$ sublevel estimate near every isolated double axis. For the entire sphere take finitely many neighborhoods and their complement. By Section 4 the contribution with gap below $k$ is $O(\sqrt k)$; in shells $2^j k\le g<2^{j+1}k$, $j\ge0$, sum
$$
 C\sum_{j\ge0}2^{-2j}\sqrt{2^{j+1}k}=O(\sqrt k).
$$
This establishes the fixed-stiffness result. It uses quadratic dependence of the real Christoffel matrix on the unnormalized propagation vector. Merely knowing that a gap has an isolated analytic zero would not give this bound.

We next calculate the coefficient at a fourth-order axis, keeping the chirality term at the same order as the small gap. A first-order expansion in chirality alone would not be uniform in direction.

\newpage

## 7. Reference tensor and the polar scale

The normal block of $C_*$ has positive leading minors $4,12,56$, and the shear entries are positive. Put $r^2=x^2+y^2$, $z=x+iy$ and $v=(x,y)^T$. In the north chart the unnormalized Christoffel matrix is
$$
 \begin{pmatrix}
  (2+r^2)1+3vv^T&3v\\3v^T&5+2r^2
 \end{pmatrix}.
$$
One eigenvalue is $2+r^2$. At this value the determinant on the radial and axial pair is $3r^4$. Those two eigenvalues are distinct for $r>0$ by the nonzero coupling. At the equator the three eigenvalues are $1,2,4$. Hence only the poles are degenerate.

In Section 4 notation $A=3z^2,w=3z,D=3-r^2/2$, so $G=3+r^2+O(r^4)$ and
$$
 L=z^2 r^2+O(r^6).
$$
With a detuning $\Delta C=O(\sqrt k)$ the same definitions in the **unchanged** basis are analytic in positions and stiffness. Write $\rho=k^{1/4}$. For the perturbed $L$ we have
$$
 L(z)=z^2|z|^2+Q(z)+P(z)+U+
                 O(r^5+\rho^2 r^3), \tag{2}
$$
with complex-valued quadratic, linear and constant homogeneous terms $Q,P,U$ (real spatial variables). All their coefficients are $O(\rho^2)$. Taylor estimates hold also with derivatives on rescaled bounded disks: after $z=R Z$ the remainder is $O(R^5+\rho^2 R^3)$ there in $C^2$ for small $R$. We allow $R\ge\rho$. Outside fixed polar caps the contribution stays $O(k^2)$ by the reference gaps.

\newpage

## 8. The polarization limit on a bounded disk

First suppose the coefficients of $Q/\rho^2$, $P/\rho^3$, $U/\rho^4$ converge, with the respective polynomials written in a new variable $Z=X+iY$. Then $L(\rho Z)/k$ tends to $F(Z)$ given by $Z^2|Z|^2$ plus the three limiting terms. Section 9 checks the exact allowed coefficients.

In the real block calculation at $z=\rho Z$, let $v$ now denote the last-column coupling of Section 4. On bounded rescaled disks $v=O(\rho)$ and $G\to3$. The two close eigenvalues of the unnormalized full matrix after the same scalar subtraction are within $O(k)$ of $\lambda_*$ by Section 4 and Weyl's bound. Write them as $\lambda_*+k\mu$. The third component of either unit polarization is $O(\rho)$ by its last equation.

Eliminate that component, divide by $k$ and take the limit. The Schur correction from replacing the denominator $G$ by $G+O(k)$ costs $O(k|v|^2)$ before division; off-block chiral terms cost $O(k|v|+k^2)$. The planar chiral block tends after division to
$$
 J=\begin{pmatrix}0&-i\\i&0\end{pmatrix}.
$$
Thus the limiting pair diagonalizes $T(F)+J$, which has squared eigenvalues $1+|F|^2/4$. The two eigenvectors have opposite expectations of $J$, of magnitude $(1+|F|^2/4)^{-1/2}$, by the two spectral projectors. The third mode gives zero in the limit.

There are two equal caps by reciprocity. The north area element is $dx\,dy/(1+r^2)^{3/2}$. On a bounded $Z$ disk the contribution to $P_C(k)/\sqrt k$ thus converges to the integral in Section 3 on that disk: two caps times two modes, divided by $4\pi$. The tail bounds are given in Section 10.

\newpage

## 9. Which perturbations are elastic?

The quadratic term of $A$ has the form
$$
 (C_{11}-C_{66})x^2+2(C_{16}-C_{26})xy+(C_{66}-C_{22})y^2
 +2i[C_{16}x^2+(C_{12}+C_{66})xy+C_{26}y^2].
$$
Its coefficient on $z^2$ is real. The linear part of $w$ is a real symmetric matrix applied to $(x,y)$ and encoded as a complex number: its diagonal entries are $C_{13}+C_{55},C_{23}+C_{44}$ and its off-diagonal entry is $C_{36}+C_{45}$. Its $z$ coefficient is real too. In the first stiffness variation of the quadratic term of $w^2/G$ at $C_*$, only variation of this linear part and of the constant denominator contributes, because the reference $w=3z$ and $G$ has no linear part. Thus the imaginary part of the $z^2$ coefficient of $Q$ is $O(\rho^4)$, disappearing after division by $\rho^2$.

Conversely prescribe $Q_\infty=a Z^2+b_0|Z|^2+c\bar Z^2$ as in Section 3. Change entries $11,22,12,16,26$ of the stiffness by $\rho^2$ times
$$
 a+\Re(b_0+c),\quad a+\Re(c-b_0),\quad a-\Re c,\quad
 \Im(b_0+c)/2,\quad \Im(b_0-c)/2 .
$$
For the linear part $l X+m Y$ change entries $15,24,14,25$ by $\rho^3(\Re l,-\Re m,\Im l,\Im m)/2$. For $f$ change entries $55,44,45$ by $\rho^4(\Re f,-\Re f,\Im f)/2$. Reflect all off-diagonal entries. Direct substitution into (2) gives the desired limits. In particular the constant part of $w$ stays zero. Positivity holds for small $k$ by openness. For $a=-b$ alone this change preserves transverse isotropy.

\newpage

## 10. Detunings large in rescaled units

Take coefficient norms in fixed monomial bases. Put
$$
 R=\max(\rho,\|Q\|^{1/2},\|P\|^{1/3},|U|^{1/4}).
$$
Then $R\to0$. For $M$ sufficiently large and $MR\le r\le r_0$ with small fixed $r_0$, (2) implies $|L|\ge r^4/2$: the lower powers are bounded relative to $r^4$ by $O(M^{-2})$, the remainder by $O(r_0+\rho^2/r)$. By Section 4 the tail contribution after division by $\sqrt k$ is bounded by
$$
 K k^{3/2}\int_{MR}^\infty r^{-7}\,dr\le K' M^{-6}(\rho/R)^6 .
$$
When $R/\rho$ stays bounded, this completes Section 8 by exhaustion after taking a convergent subsequence of the scaled coefficients.

If $R/\rho\to\infty$, set $z=R Z$, $\delta=k/R^4$. On any fixed disk, along a further subsequence, $L(RZ)/R^4$ converges in $C^2$ to
$$
 G_0(Z)=Z^2|Z|^2+Q_0(Z)+P_0(Z)+U_0
$$
with at least one nonzero lower-order coefficient by the definition of $R$. In this particular large-detuning case $Q_0=0$, but we will also use the general form. Denote the rescaled functions by $G_j$ and the small parameters by $\delta_j$. The normalized integral over the disk is bounded by a constant times
$$
 \delta_j^{-1/2}\int_{|Z|\le M}\min(1,\delta_j^2/|G_j(Z)|^2)\,dX\,dY.
$$
We show this expression tends to zero. It is not enough just to use pointwise disappearance of polarization because of the prefactor.

\newpage

## 11. No missing maximum at infinity

The limiting polynomial of Section 10 has only finitely many zeros where its full real derivative vanishes. In fact even the one equation
$$
 \partial_{\bar Z}G_0=Z^3+b_0 Z+2c\bar Z+e=0
$$
has finitely many solutions. If $c=0$ it is cubic. Otherwise solve for $\bar Z$ and substitute into the conjugate equation to get degree nine with nonzero leading term.

First consider a critical zero where some real component has a nonzero second directional derivative. On a disk of radius $\eta$ about the point, slicing as in Section 5 gives sublevel area at most $K\eta\sqrt u$ for threshold $u$, uniformly for large $j$. On the compact remainder avoiding all critical zeros, finitely many boxes either have a nonzero first derivative in a fixed direction or a positive modulus lower bound, giving total area at most $K_\eta u$ for small $u$.

For the rescaled elastic functions of Section 10 this exhausts the cases: $Q_0=0$, so $\partial_Z\partial_{\bar Z}G_0=3Z^2$. The only possible point of vanishing second derivatives is zero, which cannot be a critical zero because some linear or constant coefficient is nonzero. By dyadic summation as in Section 6 the normalized integral has limsup at most $K'\eta$. Taking $\eta\to0$ proves the desired vanishing.

This already shows that the design supremum equals the supremum of the polynomial integral. In particular any family with transverse isotropy about the third coordinate axis yields only the axial subfamily, or zero in the escaping case: under rotation by $\phi$ the complex splitting $L$ picks up phase $e^{2i\phi}$, and the quadratic coefficient on $Z^2$ is real in the limit. Section 9 realizes every axial value.

To prove attainment of the polynomial supremum we must also handle a large **quadratic** coefficient. That case can have critical zeros where even the second derivatives vanish.

\newpage

## 12. Attainment in the polynomial problem

For parameters tending to infinity put
$$
 R=\max(\|Q\|^{1/2},\|P\|^{1/3},|U|^{1/4})
$$
where $Q,P,U$ now denote the quadratic, linear and constant terms of $F$ itself. Set $G_j(Z)=R^{-4}F(R Z)$, $\delta_j=R^{-4}$. Again pass to a coefficient limit with a nonzero lower-order term. The integral over a fixed rescaled disk has the bound in Section 10 up to a constant. The exterior at sufficiently large fixed radius costs $O(R^{-6})$ by quartic dominance.

Consider any critical zero $Z_0$ of the limit with all second derivatives zero. Necessarily $Z_0\ne0$ since otherwise all lower coefficients vanish. The mixed derivative
$$
 \partial_Z\partial_{\bar Z}G_j=3Z^2+b_{0,j}
$$
has a simple zero $Z_j\to Z_0$. Its modulus is at least $c|Z-Z_j|$ on a small fixed disk. Cover the $\eta$-neighborhood by annuli centered at $Z_j$ of radii $r=2\eta,\eta,\eta/2,\ldots$, ignoring the center alone. Each annulus can be covered by a bounded number of squares of side $\epsilon r$ where a real second directional derivative has fixed sign and magnitude at least $c' r$. Indeed the mixed derivative is one quarter of the Laplacian, and third derivatives are uniformly bounded. Take $\epsilon$ sufficiently small, independent of $j,r$.

Slicing each square gives sublevel area at most $K r\sqrt{u/r}$. Summation yields $K'\sqrt\eta\sqrt u$. The argument of Section 11 now gives zero limit by sending $\eta$ to zero after taking the limsup. This proves decay at infinity. Continuity on bounded coefficient sets follows from quartic dominance in the tail. The positive maximum is attained.

\newpage

## 13. Exact axial optimization

Putting $t=|Z|^2$ on the axial family gives exactly $A(b)$ of (1). For $b=0$ the integral is $\pi/2$ by the elementary quartic integral. Introduce
$$
 p=t(t-b),\quad w=(1+p^2/4)^{-1},\quad
 Y(b)=A(b)+i B(b)=\int_0^\infty\frac{2i\,dt}{p+2i}.
$$
Here $B(b)=\int p w/2$. Completing the square gives
$$
 Y=\frac{2i}{h}\left(\frac\pi2+\arctan\frac b{2h}\right),
 \qquad h=\sqrt{2i-b^2/4},\quad \Re h>0.
$$
Use the principal arctangent: the line of arguments $(t-b/2)/h$ misses its imaginary cuts. Direct differentiation gives
$$
 (8i-b^2)Y'=4i+bY,\qquad
 (64+b^4)A'=32+8b B-b^3 A.
$$
For $b\le0$ one has $A'>0$ by differentiation under the integral. At any positive stationary point,
$$
 B=b^2A/8-4/b,\qquad B'=-b A/8,\qquad
 A''=-\frac{3b^2A+32/b}{64+b^4}<0 .
$$
Thus every stationary point is a strict downward crossing of the derivative. There is exactly one by attainment on this line and decay at infinity. Write $b_*$ for it.

The accompanying ball calculation brackets the root by derivative signs at 2 and 3, then bisects. It gives
$$
 b_*=2.45458721906424\ldots,\qquad
 A(b_*)=2.74203762633777\ldots .
$$
The remaining issue is whether the nonaxial parameters can increase the latter value away from this critical point.

\newpage

## 14. Second variation in all eleven parameters

Work at $b=b_*$. Rotate the complex polynomial value by $e^{-2i\theta}$, where $Z=\sqrt t\,e^{i\theta}$. Perturbations of the real axial coefficient now have frequency zero. The other perturbations are the complex sum
$$
 U=(b_0 t+f)e^{-2i\theta}+ct e^{-4i\theta}
       +d\sqrt t\, e^{-i\theta}+e\sqrt t\, e^{-3i\theta}.
$$
Their angular means and the angular mean of $U^2$ vanish. Thus the first variation vanishes, the mixed second variation with the axial coordinate vanishes, and for each $t$ the averaged squares of real and imaginary parts each equal half the mean of $|U|^2$. Differentiation under the integral is valid by uniform quartic growth at infinity on bounded parameter sets and polynomial growth of the perturbations of degree at most two.

For $W(z)=1/(1+|z|^2/4)$, the half Laplacian at $p$ is $w^2/2-w^3$. Consequently the negative Hessian on the remaining ten real coordinates has quadratic form
$$
 R_2(|b_0|^2+|c|^2)+2R_1\Re(b_0\bar f)+R_0|f|^2
      +R_1(|d|^2+|e|^2)
$$
where $R_j=\int_0^\infty t^j(w^3-w^2/2)\,dt$. Only the constant and the $|Z|^2$ coefficient have the same angular character and hence mix. Checking the diagonal entries alone would not suffice.

To evaluate these numbers write $J_j=\int t^j w^2$, $K_j=\int t^j w^3$ with integrals over $[0,\infty)$. Stationarity gives $\int t p w^2=0$. Since $w'=-(t-b/2)p w^2$ in the variable $t$, integrating $-tw'$ gives $\int p^2w^2=A$, hence $J_0=3A/4$.

\newpage

## 15. Sign certificate

The integral of $(2t-b)w^2$ equals $\pi/2$ by using a primitive in $p$ and the endpoint values $0,\infty$. Also integrating $-w'$ gives $\int p w^2=-2/b$. Hence
$$
 J_1=(\pi/2+b J_0)/2,\qquad J_2=b J_1-2/b .
$$
Integrating $-t^j(w^2)'$ and using $p^2 w^3=4(w^2-w^3)$ gives the seven equations
$$
 \begin{aligned}
 2K_{j+3}-3b K_{j+2}+b^2 K_{j+1}
 &= (1,J_0,2J_1,3J_2)_j &&(0\le j\le3),\\
 K_{j+4}-2b K_{j+3}+b^2 K_{j+2}
 &=4(J_j-K_j) &&(0\le j\le2).
 \end{aligned}
$$
With zero-based indexing and $D=64+b^4$, elimination yields
$$
 \begin{aligned}
 R_0&=(3 A b^4+288 A-16b)/(16D),\\
 R_1&=b R_0/2+\pi/16,\\
 R_2&=b R_1-(48 A b^3+512)/(32 b D).
 \end{aligned}
$$
The symbolic script checks the elimination. At the stationary point 270-bit ball arithmetic in **axial.py** gives
$$
 R_0>0.65,\quad R_1>0.99,\quad R_2>2.13,\quad
 R_0 R_2-R_1^2>0.40 .
$$
Together with $A''<-0.62$, this proves strict local maximality in the polynomial variables. It does not give strictness in the full elastic tensor, since many tensor perturbations have the same limiting coefficients.

\newpage

## 16. Checks beyond the axial family

**Direct wave matrices.** The script **waves.py** starts from the physical stiffness and diagonalizes the full three-by-three complex matrix on a hemisphere. It checks positive strain energy, positive squared frequencies and cancellation of signed expectations. For comparison it independently integrates the limiting polynomial. Some normalized results, rounded:
$$
\begin{array}{r|rrr}
 k & C_* & \text{axial tuning} & \text{mixed tuning}\\ \hline
 10^{-3}&1.612734&2.779715&1.682744\\
 10^{-5}&1.574941&2.746139&1.621019\\
 10^{-7}&1.571210&2.742451&1.614810\\
 10^{-9}&1.570838&2.742079&1.614189\\
 \text{limit integral}&1.570796&2.742038&1.614118
\end{array}
$$
The axial example uses $b=2.454587219$. The mixed example in Section 3 order uses $a=-1$, $b_0=0.22-0.31i$, $c=0.28+0.34i$, $d=0.8+0.25i$, $e=-0.56+0.30i$ and $f=0.73-0.32i$.

**Search.** The script **search.py** uses Gauss–Legendre integration after mapping $t$ from a finite interval, a uniform angular grid and local optimization with analytic parameter gradients. It then recomputes the endpoint integrals at higher resolution. In a run with 96 starts at four scales, 81 endpoints were within 0.01 in Euclidean parameter distance of the axial solution. None showed a gain above $10^{-6}$ after recomputation. The smallest eigenvalue of a finite-difference negative Hessian was about $0.151874$, consistent with the exact test.

These are diagnostics only. Narrow features can be missed by quadrature and an optimizer can miss a better basin. A single strictly better example with rigorous integral bounds would decide the question negatively.

\newpage

## 17. Status and context

[1] J. M. Florez et al., [Polarization and stacking control chiral phonons in the van der Waals ferroelectric NbOCl2](https://arxiv.org/abs/2612.39506v1), especially the discussion of individual and grouped polarizations around Figure 3.

[2] A. N. Norris, [Acoustic axes in elasticity](https://arxiv.org/abs/cond-mat/0406253), [published version](https://doi.org/10.1016/j.wavemoti.2004.02.005), on repeated Christoffel eigenvalues.

[3] N. F. Naumenko, K. B. Yushkov and V. Ya. Molchanov, [Extreme acoustic anisotropy in crystals visualized by diffraction tensor](https://arxiv.org/abs/1912.10270v1), especially the discussion of conical and tangent degeneracy.

[4] M. Matsuo et al., [Generalized continuum theory of phonon angular momentum in crystals](https://arxiv.org/abs/2605.01678), for a broader continuum setting with rotation degrees of freedom and chiral splitting.

Equation (1) is our design question in the specified three-component model. It concerns a squared polarization projection. It does not identify this with the full angular momentum of a medium with additional internal coordinates, or derive the model from a particular crystal. Averaging signed projections, maximizing one branch at one direction, or changing the chiral term with the elastic tensor would give different problems.

We did not find a resolution of (1) in the material checked. Search coverage is limited. The note gives a finite-dimensional equivalent, an attained maximum, an exact benchmark and a local sign test. No global inequality or symmetry-breaking example is asserted. The accompanying guide describes the interval and symbolic checks and the exploratory calculations.
