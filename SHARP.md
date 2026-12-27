# PC-2968 — Sharp ranks from the two covariance kernels

Fix \(k\ge0\) and \(0<\epsilon<1\). Use natural logarithms. Write \(n_{\rm pw}(R)\) and \(n_{\rm BF}(R)\) for the minimum ranks in the question. The plane wave has spectral measure uniform on the unit circle. The Bargmann–Fock field has the standard two-dimensional Gaussian spectral measure. These identities follow from the angular integral for \(J_0\) and the Gaussian characteristic function.

## 1. Results

First take the norm \(\max_{|\alpha|\le k}\sup_{B(R)}|\partial^\alpha f|\). Put
\[
 w_k(\theta)=\frac{\cos^{2k}\theta+\sin^{2k}\theta}{2},
 \qquad \langle f\rangle=\frac1{2\pi}\int_0^{2\pi}f(\theta)\,d\theta ,
 \qquad L=\log\log R.
\]
Use the convention \(a^0=1\), including at zero. Then
\[
 \boxed{\ n_{\rm pw}(R)
       =2R-\left(\frac{\epsilon^2}{2}+o(1)\right)
                   \frac{R}{\log R}\ }                                      \tag{1}
\]
and
\[
 \boxed{\ n_{\rm BF}(R)
       =\frac{R^2}{2}\left[
          L+k\log L+\log\frac{2^{k+2}}{\epsilon^2}
          +\langle\log w_k\rangle+o(1)\right].\ }                            \tag{2}
\]
In particular the leading constants are unchanged by \(k\) and \(\epsilon\). There is a saving of order \(R/\log R\) in (1). In (2) the contribution at order \(R^2\) depends on the convention for the norm.

Here are precise constants for other common conventions. Let \(A\) be any fixed norm of the finite vector of component suprema, monotone on nonnegative vectors. Use the norm
\(A((\sup|\partial^\alpha f|)_{|\alpha|\le k})\).
Put \(\omega=(\cos\theta,\sin\theta)\), \(a_\alpha(\theta)=\omega^{2\alpha}\) and define
\[
 \begin{aligned}
 D_{\rm pw}
  &=\inf_\pi A\left(\left(\sqrt{\int a_\alpha\,d\pi}\right)_\alpha\right),\\
 D_{\rm BF}
  &=\inf_b A\left(\left(
       {\bf1}_{|\alpha|=k}\sqrt{\langle b a_\alpha\rangle}
                            \right)_\alpha\right).
 \end{aligned}                                                             \tag{3}
\]
Here \(\pi\) ranges over probability measures on the circle. For \(b\) use smooth strictly positive \(2\pi\)-periodic functions with \(\langle\log b\rangle=0\). One may impose antipodal symmetry on both, by averaging and, for \(b\), rescaling down if necessary. The constants are finite and positive. For the second, use the two pure derivatives and the positive minimum of \(w_k\), together with \(\langle b\rangle\ge1\).

For this choice of \(A\), replace \(\epsilon^2/2\) in (1) by \(\epsilon^2/(2D_{\rm pw}^2)\) and replace \(\langle\log w_k\rangle\) in (2) by \(\log D_{\rm BF}^2\). In particular the sum-of-suprema convention has
\[
 D_{\rm pw}=\min_\theta\sum_{|\alpha|\le k}|\omega^\alpha|
\]
by concavity in \(\pi\). For the maximum convention \(D_{\rm pw}=1\) because of \(\alpha=0\). Also \(D_{\rm BF}^2=\exp\langle\log w_k\rangle\). Indeed the average of the two pure top moments is \(\langle b w_k\rangle\ge\exp\langle\log w_k\rangle\). Take \(b=\exp\langle\log w_k\rangle/w_k\), which makes the pure top moments equal. Each mixed top moment is bounded by them by Hölder. This also works for \(k=0\), treating the two pure moments as the same one.

The local PC-2968 record credits #7050 with the orders \(\Theta(R)\) and \(\Theta(R^2\log\log R)\) for the coupled approximation problem. The results above refine both orders. The constructions and lower bounds below use the spectral measures, elementary Fourier analysis and Gaussian comparisons. They require no formulas for a model-specific orthonormal basis of either reproducing kernel Hilbert space.

## 2. A sharp variance bound from a uniform approximation

For either spectral probability measure \(\sigma\), realize the real Gaussian Hilbert space in \(L^2(\sigma)\) with reality condition \(h(-\xi)=\overline{h(\xi)}\). Evaluations and derivative evaluations have vectors
\[
 h_{x,\alpha}(\xi)=(i\xi)^\alpha e^{ix\cdot\xi}.
\]
Indeed the evaluation Gram matrix is the given kernel. The evaluations span a dense subspace by uniqueness of Fourier transforms of finite measures. We complexify when taking traces. An invariant complex subspace under \(h(\xi)\mapsto\overline{h(-\xi)}\) has real fixed space of the same dimension. A rank \(n\) choice amounts to an orthogonal projection \(P\) of rank \(n\), with residual projection \(Q=1-P\). Let \(X_\alpha(x)\) denote the residual process with vectors \(Qh_{x,\alpha}\). Write
\[
 v_\alpha(x)=\|Q h_{x,\alpha}\|^2,\qquad
 m_\alpha=\mathbb E\sup_{B(R)}|X_\alpha|.
\]
Admissibility implies \(A(m)\le\epsilon\) by Jensen. In particular all the \(m_\alpha\) are bounded independently of \(R\).

For every fixed \(\alpha\) there is a uniform estimate
\[
 \|x\mapsto \langle f,h_{x,\alpha}\rangle\|_{L^{12}(\mathbb R^2)}
       \le C_\alpha\|f\|_{L^2(\sigma)} .                                    \tag{4}
\]
For Gaussian \(\sigma\), Plancherel gives the \(L^2(dx)\) estimate since the density times \(\xi^{2\alpha}\) is bounded. Interpolate with the elementary uniform bound. For the circle it suffices to take \(\alpha=0\). The convolution of \(f\,d\sigma\) with itself has \(L^{6/5}(dx)\) norm at most \(C\|f\|_2^2\). In fact the sum of two unit vectors has at most two ordered preimages away from the critical values, and the absolute Jacobian is \(|\sin(\theta-\phi)|\). Thus for \(p=6/5\) the \(p\)-th power of that convolution norm is bounded by
\[
 C\int |f(\theta)f(\phi)|^p|\sin(\theta-\phi)|^{1-p}\,d\theta\,d\phi
       \le C\|f\|_2^{2p}.
\]
Hölder leaves the integrable singularity \(|\sin(\theta-\phi)|^{-1/2}\). The critical pairs themselves have product measure zero. Hausdorff–Young applied to the convolution proves (4).

Let \(\mu\) be either normalized area on the disk or the law of the first two coordinates of a point uniform on the sphere of radius \(R\). For the latter the density on the disk is
\[
 \frac{1}{2\pi R^2\sqrt{1-|x|^2/R^2}} .
\]
We claim that along every sequence of admissible projections,
\[
             4\log R\int v_\alpha\,d\mu\ \le\ m_\alpha^2+o(1).
                                                                            \tag{5}
\]
To prove this, fix \(\eta>0\). If the set where \(v_\alpha>(m_\alpha+\eta)^2/(4\log R)\) has area at least \(R^2/(\log R)^6\), greedily choose points in it with absolute pairwise covariances at most \((\log R)^{-2}\). By (4) each point rules out area at most \(C(\log R)^{24}\), since
\(\mathbb E X_\alpha(x)X_\alpha(y)=\langle Q h_{x,\alpha},h_{y,\alpha}\rangle\).
Thus one can take \(M\ge c R^2/(\log R)^{30}\) points. Their increment variances dominate those of independent centered normals with common variance
\[
 \frac{(m_\alpha+\eta)^2}{4\log R}-(\log R)^{-2}.
\]
The Sudakov–Fernique comparison and the elementary normal maximum asymptotic \((1+o(1))\sqrt{2\log M}\) for unit variance now give \(m_\alpha\ge m_\alpha+\eta-o(1)\), impossible. The comparison follows, for example, by Gaussian interpolation of the expected smooth maximum \(\beta^{-1}\log\sum_j e^{\beta x_j}\). Its derivative from the independent vector toward the chosen vector equals \(\beta/4\) times the mean of the increment-variance differences weighted by products of the two softmax weights. Let \(\beta\to\infty\). The maximum asymptotic follows from the normal tail bounds and independence.

The exceptional area therefore has normalized disk measure \(O((\log R)^{-6})\). The projected-sphere mass is \(O((\log R)^{-3})\), by moving that area to the outermost annulus. All variances are uniformly bounded. Integrating and then sending \(\eta\downarrow0\) proves (5).

We will also use the sharp upper estimate. Whenever \(\sup_x\sqrt{v_\alpha(x)}\le s_\alpha=O((\log R)^{-1/2})\) on the disk for all components,
\[
 \mathbb E\, A\big((\sup_{B(R)} |X_\alpha|)_\alpha\big)
       \le 2\sqrt{\log R}\,A(s)+o(1).                                       \tag{6}
\]
Take a disk net of mesh \((\log R)^{-1}\) and size \(O(R^2(\log R)^2)\). The union bound on normal tails shows that the expected positive excess of the net maximum of the absolute values over \(2\sqrt{\log R}\,s_\alpha\) tends to zero. For instance split the tail integral at \(s_\alpha\sqrt{4\log R+10\log\log R}\). At successive halved meshes the increment standard deviations are \(O(2^{-j}/\log R)\) since projection is contractive and the original derivative vectors are Lipschitz. Connecting each finer net to the preceding one costs in expectation at most
\(C\sum_{j\ge0} 2^{-j}\sqrt{\log R+j}/\log R=o(1)\).
Pass to the continuous version and use monotonicity and the triangle inequality for \(A\). This proves (6).

## 3. The plane wave lower bound

Take the projected-sphere law in (5). On angular \(L^2(d\theta/(2\pi))\) over \([-\pi,\pi]\) let \(B\) be the average of \(h_{x,0}\otimes h_{x,0}^*\) for that law. The characteristic function of the uniform sphere gives its kernel
\[
 B(\theta,\phi)=\operatorname{sinc}(2R\sin((\theta-\phi)/2)),\qquad
 \operatorname{sinc}(u)=\sin u/u .
\]
Compare this with \(C(\theta,\phi)=\operatorname{sinc}(R(\theta-\phi))\) on the same interval. Both are positive trace-class operators of trace one by their integral representations. The latter is the average of \(e^{iu\theta}\otimes(e^{iu\theta})^*\) for \(-R\le u\le R\). By Plancherel on the line, \(0\le C\le(2R)^{-1}I\). We need the bounds
\[
 \|B-C\|_{\mathrm{HS}}=O(R^{-2/3}),\qquad
 \operatorname{Tr}(C-2R C^2)=O((\log R)/R).
                                                                            \tag{7}
\]
Indeed write \(s=\theta-\phi\) and use the weight \(2\pi-|s|\) in the double integral. For \(|s|\le R^{-2/3}\) the difference is \(O(R|s|^3)\), using the bounded derivative of sinc. For \(R^{-2/3}<|s|\le\pi\) both kernels are \(O(1/(R|s|))\). For \(\pi\le|s|\le2\pi\) the weight \(2\pi-|s|\) controls the other near-diagonal contribution, of squared size \(O((\log R)/R^2)\) after integration. These estimates prove the first bound. For the second use
\[
 \operatorname{Tr} C^2=(2\pi)^{-2}\int_{-2\pi}^{2\pi}
             (2\pi-|s|)\operatorname{sinc}^2(Rs)\,ds .
\]
Replacing the weight by \(2\pi\) and integrating on the line gives \(1/(2R)\), with total error \(O((\log R)/R^2)\).

For the lower bound we may assume \(n\le2R\). Let \(M_\alpha\) denote multiplication by \((i\omega)^\alpha\). We obtain one common positive measure \(\rho_Q\) on the circle such that
\[
 \int v_\alpha\,d\mu=\int a_\alpha\,d\rho_Q+o(1/\log R),\qquad
 \rho_Q(\mathbb S^1)\ge 1-\frac{n}{2R}-o(1/\log R).                         \tag{8}
\]
To see this, start from \(\operatorname{Tr}(Q M_\alpha B M_\alpha^*)\). The trace without \(Q\) is unchanged on replacing \(B\) by \(C\), since both have diagonal one. The trace against \(P\) changes by at most \(\sqrt n\,\|B-C\|_{\rm HS}\) by Cauchy–Schwarz. Next replace \(C\) by \(2R C^2\), at cost \(O((\log R)/R)\) by positivity and (7). We now have \(2R\|Q M_\alpha C\|_{\rm HS}^2\). Move \(M_\alpha\) to the right of \(C\). The commutator has Hilbert–Schmidt norm \(O(1/R)\) since its kernel is bounded by \(C_k|\theta-\phi||\operatorname{sinc}(R(\theta-\phi))|\). Both products have Hilbert–Schmidt norms \(O(R^{-1/2})\). The resulting error is \(O(R^{-1/2})\). Thus use the measure
\[
 d\rho_Q(\phi)=2R\,\|Q C(\cdot,\phi)\|^2\,\frac{d\phi}{2\pi}.
\]
Its mass is \(2R\operatorname{Tr}(Q C^2)\), at least \(1-O((\log R)/R)-n/(2R)\) by (7) and the operator norm bound. This proves (8).

Combining (5) and (8) for the finitely many \(\alpha\), then using (3) with the normalized measure, gives
\[
 \epsilon+o(1)\ \ge\ 2\sqrt{\log R}\,\sqrt{\rho_Q(\mathbb S^1)}\,D_{\rm pw}.
\]
The inequality also holds for zero mass. This proves the claimed lower bound in (1) with the general norm.

## 4. Plane wave construction by omitting arcs

Fix \(0<d<\epsilon^2/(4D_{\rm pw}^2)\). Choose an antipodally symmetric probability measure \(\pi\) of finite support such that
\[
 2\sqrt d\,A\left(\left(\sqrt{\int a_\alpha\,d\pi}\right)_\alpha\right)<\epsilon .
\]
This follows by finite approximation in the moments in (3). About each atom omit an arc of normalized angular length \(d\pi(\{\theta\})/\log R\), taking them disjoint for large \(R\). On the discarded arcs the squared norms of the derivative vectors are
\[
 \frac{d}{\log R}\left(\int a_\alpha\,d\pi+o(1)\right).
\]
We approximate all those vectors on the retained arcs, with error \(O(R^{-2})\) in norm, in dimension at most
\[
             2R(1-d/\log R)+o(R/\log R).                                    \tag{9}
\]

For each retained interval \(I\) extend it by \(R^{-1/4}\) at each end. Call its extended length \(T\). Use a smooth cutoff equal to one on \(I\), supported inside the extension, with \(j\)-th derivative bounded by \(C_j R^{j/4}\). Expand the cutoff times \((i\omega)^\alpha e^{ix\cdot\omega}\) in ordinary Fourier series on the extended interval. Retain the modes of frequencies \(|\eta|=|2\pi m/T|\le R+R^{3/4}\), restricted to the original interval and extended by zero elsewhere. This is a common space for all \(x,\alpha\). Use matching spaces on antipodal intervals to ensure the reality condition. The finite number of intervals have lengths bounded below for large \(R\). Counting the modes gives (9).

Here is the uniform error estimate. For omitted modes the phase \(x\cdot\omega-\eta\theta\) has absolute derivative at least \(D=|\eta|-R\ge R^{3/4}\), and every higher derivative has magnitude at most \(R\). After \(N\) integrations by parts the coefficient is bounded by
\[
 C_N\left(\frac{R^{1/4}}{D}+\frac{R}{D^2}\right)^N .
\]
Indeed each derivative on the original amplitude costs at most \(R^{1/4}\) per derivative. A differentiated reciprocal phase derivative of order \(j\) is bounded by \(C_j D^{-1}(1+R/D)^j\), and each integration introduces one reciprocal. Summing the bound over frequencies with \(D\ge R^{3/4}\) gives \(O_N(R^{3/4-N/2})\). Taking \(N\ge6\) suffices. Orthogonal projection onto the constructed space has no larger error. Apply (6), then let \(d\) increase to \(\epsilon^2/(4D_{\rm pw}^2)\). This proves (1) and its generalization.

## 5. Bargmann–Fock lower bound

Use normalized disk area in (5). Fix a real \(c\) and suppose along an unbounded sequence that there are admissible projections of rank
\[
                  n\le\frac{R^2}{2}\big[L+k\log L+c\big].                    \tag{10}
\]
Let \(I_k=\{\alpha:|\alpha|=k\}\). Take strictly positive numbers \(\lambda_\alpha\) for these indices and write \(w(\theta)=\sum_{\alpha\in I_k}\lambda_\alpha a_\alpha(\theta)\), which is strictly positive. We show
\[
 \liminf_{R\to\infty}\log R\,\sum_{\alpha\in I_k}\lambda_\alpha
                   \int v_\alpha\,d\mu
          \ \ge\ 2^k\exp(\langle\log w\rangle-c).                             \tag{11}
\]

Consider the operator \(J\) from spectral space into vector-valued \(L^2(B(R),dx)\) taking inner products with the vectors \(\sqrt{\lambda_\alpha}\,h_{x,\alpha}\). It is Hilbert–Schmidt, with \(\|JQ\|_{\rm HS}^2\) equal to disk area times the weighted residual variance on the left before the \(\log R\) factor. The operator \(JJ^*\) is the compression to the disk of a positive matrix Fourier multiplier. With Fourier inversion factor \((2\pi)^{-2}\) its symbol is the outer product of the derivative multiplier vector with its adjoint times \(2\pi e^{-|\xi|^2/2}\). In particular the sole possible nonzero eigenvalue is
\[
                 \Lambda(\xi)=2\pi (2u)^k e^{-u}\,w(\theta),
 \qquad \xi=\sqrt{2u}\,\omega(\theta).
\]

For every \(\tau>0\), with disk area \(S=\pi R^2\), we have
\[
 \frac{\|JQ\|_{\rm HS}^2}{S}\ge
 \frac{1}{(2\pi)^2}\int_{\mathbb R^2}\min(\Lambda(\xi),\tau)\,d\xi
                     -\frac{n\tau}{S}.                                      \tag{12}
\]
Indeed the captured trace \(\|JP\|_{\rm HS}^2\) is at most the sum of the first \(n\) eigenvalues of \(JJ^*\). Bound the symbol by \(\tau I\) plus the positive part of the symbol minus \(\tau I\). The latter has compressed trace \(S(2\pi)^{-2}\int(\Lambda-\tau)_+\), as follows by factoring its square root in Fourier space and computing the Hilbert–Schmidt norm. The full trace uses \(\Lambda\) in place of \((\Lambda-\tau)_+\). Subtraction gives (12).

Set
\[
 d=c-\langle\log w\rangle,\qquad
 q(\theta)=L+k\log L+d+\log w(\theta),\qquad
 \tau=\frac{2\pi\,2^k e^{-d}}{\log R}.
\]
In polar coordinates \(d\xi=du\,d\theta\). Uniformly in \(\theta\),
\[
          \int_0^\infty \min(\Lambda,\tau)\,du
                \ \ge\ \tau\,[q(\theta)+1-o(1)].                            \tag{13}
\]
Indeed \(\Lambda/\tau=(u/L)^k e^{q-u}\). On \(1/L\le u\le q\) the ratio is at least one for large \(R\), by log-concavity and the endpoint values. At the right endpoint \(q\ge L\) eventually for \(k>0\), and the ratio equals one for \(k=0\). Beyond \(q+L^{-1/2}\) it is at most one for large \(R\), since \(q=L+O(\log L)\). The integral of the ratio there tends to one uniformly by direct integration. This proves (13). Since \(\langle q\rangle=L+k\log L+c\), the rank term in (12) cancels at most \(\tau\langle q\rangle/(2\pi)\) by (10). The remaining term proves (11).

To use (11) simultaneously for the top derivatives, pass to a subsequence with \(m_\alpha\to m_\alpha^*\) for all indices and put
\[
 z_\alpha=\frac{e^c (m_\alpha^*)^2}{2^{k+2}},\quad \alpha\in I_k .
\]
By (5) and (11),
\[
 \sum_{\alpha\in I_k}\lambda_\alpha z_\alpha
     \ge \exp\left\langle\log\sum_{\alpha\in I_k}
                         \lambda_\alpha a_\alpha\right\rangle
                  \qquad(\lambda_\alpha>0).                                 \tag{14}
\]
These inequalities put \(z\) in the closure of the upward closed convex set
\[
 {\cal U}=\left\{y:\ y_\alpha\ge\langle b a_\alpha\rangle,\ \alpha\in I_k,
       \quad b>0\text{ smooth periodic},\quad \langle\log b\rangle\ge0\right\}.
\]
Convexity follows from concavity of log. For positive \(\lambda\), the infimum of \(\lambda\cdot y\) on this set is exactly the right side of (14), by Jensen and \(b=\exp\langle\log w\rangle/w\). A strict separating functional must be nonnegative by upward closure. Adding arbitrarily small positive coefficients preserves strict separation since \({\cal U}\) lies in the positive orthant. This contradicts (14) and proves the closure assertion.

Rescale \(b\) down to log mean zero when needed. From (3), monotonicity and continuity of \(A\), and \(A(m^*)\le\epsilon\), we obtain
\[
 D_{\rm BF}\le\frac{e^{c/2}\epsilon}{2^{1+k/2}}.
\]
Thus (10) requires \(c\ge\log(2^{k+2}D_{\rm BF}^2/\epsilon^2)\), which proves the lower bound through order \(R^2\).

## 6. Bargmann–Fock construction by spatial windows

Choose any \(c>\log(2^{k+2}D_{\rm BF}^2/\epsilon^2)\). Fix a smooth positive antipodally symmetric \(b\) in (3) with log mean zero and
\[
       2^{1+k/2}e^{-c/2} A\left(\left(
       {\bf1}_{|\alpha|=k}\sqrt{\langle b a_\alpha\rangle}\right)_\alpha\right)
                <\epsilon .
\]
Keep the spectral region \(\Omega=\{0\le u\le L+k\log L+c-\log b(\theta)\}\).
Its area is \(2\pi[L+k\log L+c]\). The squared derivative norms on the omitted region are
\[
 \int_{\Omega^c} \xi^{2\alpha}\,d\sigma(\xi)
   =\frac1{\log R}
       \left[{\bf1}_{|\alpha|=k}\,2^k e^{-c}\langle b a_\alpha\rangle+o(1)\right].
                                                                            \tag{15}
\]
This is the elementary exponential tail integral of \(a_\alpha(2u)^{|\alpha|}e^{-u}\) beyond the indicated radial boundary.

We construct a subspace supported in \(\Omega\) that approximates
\({\bf1}_\Omega h_{x,\alpha}\) with \(O(R^{-2})\) error simultaneously for all \(|x|\le R\) and \(|\alpha|\le k\). Tile the disk with all intersecting grid squares of side \(H=R^{1/2}\), using at most \(S/H^2+O(R/H+1)\) squares. For each square enlarge it concentrically by \(D=R^{1/4}\) on each side and denote the new side length by \(T=H+2D\). Let \(\chi\) be a smooth cutoff equal to one on the original square, supported inside its enlargement, with derivatives of order \(j\) bounded by \(C_jD^{-j}\).

For \(\xi\in\Omega\), expand \(\chi(x)e^{ix\cdot\xi}\) in a spatial Fourier series on the enlargement. Use the functions of \(\xi\)
\[
  c_\eta(\xi)={\bf1}_\Omega(\xi)\,T^{-2}
        \int \chi(x)e^{ix\cdot(\xi-\eta)}\,dx,
      \qquad \eta\in (2\pi/T)\mathbb Z^2,
 \qquad \operatorname{dist}(\eta,\Omega)\le R^{-1/8}.
\]
Take the span over all squares. Real cutoffs and symmetry make the space invariant under the reality involution. The derivatives on the original square use the same functions with scalar coefficients \((i\eta)^\alpha e^{ix\cdot\eta}\). The discarded terms give a uniformly negligible error. In fact integration by parts gives
\[
       |c_\eta(\xi)|\le C_N(1+D|\eta-\xi|)^{-N}.
\]
Each discarded frequency has \(|\eta-\xi|>R^{-1/8}\). In a dyadic shell of radii \(s\) to \(2s\) starting there, the omitted differentiated sum is at most
\(C_N T^2s^2(1+\sqrt L+s)^k(Ds)^{-N}\).
Summing proves the stated \(O(R^{-2})\) estimate by taking \(N\) sufficiently large depending on \(k\). The bound holds in \(L^2(\sigma)\) as well.

The number of retained frequencies per square is at most
\[
 \frac{T^2}{(2\pi)^2}\big[|\Omega|+o(1)\big].
\]
Indeed surround each frequency by its lattice square, giving a subset of the \(R^{-1/8}+O(T^{-1})\) neighborhood of \(\Omega\). Its added area is \(o(1)\), since the smooth radial boundary has length \(O(\sqrt L)\). One may cover the boundary by disks of the neighborhood radius at spacing of that order in arclength. Multiplication by the number of spatial squares gives dimension at most
\[
        \frac{R^2}{2}[L+k\log L+c+o(1)],
\]
since the relative errors \(O(D/H+H/R)\) times \(L\) vanish. Orthogonal projection has at most the constructed error on \(\Omega\). The omitted region is orthogonal to the whole space. Equations (15) and (6) now give admissibility for large \(R\). Letting \(c\) decrease to the threshold proves (2) and completes the general norm case.
