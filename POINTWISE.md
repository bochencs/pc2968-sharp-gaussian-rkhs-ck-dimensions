# When the norm combines derivatives at each point

This supplement extends (1) and (2) of [sharp.md](sharp.md). It distinguishes the order of the spatial supremum and the finite-dimensional norm. Keep \(k,\epsilon\) fixed. Partition the multiindices \(|\alpha|\le k\) into finitely many nonempty groups \(G_j\). Write \(J_j f(x)\) for the derivatives in group \(j\) at \(x\). Let \(N_j\) be any real norm on that group. Let \(A\) be a norm monotone on nonnegative coordinates. Consider
\[
 \|f\|=A\big((\sup_{x\in B(R)}N_j(J_jf(x)))_j\big).
\]
One group gives the supremum of any pointwise norm of the full jet. Taking a separate group for each derivative order allows a sum of suprema of tensor norms.

For \(v\) in the unit ball \(V_j\) of the dual of \(N_j\), put
\[
 p_v(\xi)=\sum_{\alpha\in G_j}v_\alpha(i\xi)^\alpha,\qquad
 p_{v,k}(\xi)=\sum_{\alpha\in G_j,\ |\alpha|=k}v_\alpha(i\xi)^\alpha .
\]
Use the same probability measures \(\pi\), smooth functions \(b>0\) with \(\langle\log b\rangle=0\), and unit vectors \(\omega\) as in sharp.md. Define
\[
 D_p=\inf_\pi A\left(\left(
      \sup_{v\in V_j}\|\ p_v(\omega)\ \|_{L^2(\pi)}
                         \right)_j\right),
\qquad
 D_g=\inf_b A\left(\left(
      \sup_{v\in V_j}\sqrt{\langle b|p_{v,k}(\omega)|^2\rangle}
                         \right)_j\right).
\]
These constants are positive since the dual balls contain scaled coordinate vectors. They are finite by testing a uniform angular density. Antipodal symmetrization is permissible since real coefficients give \(p_v(-\xi)=\overline{p_v(\xi)}\).

**Claim.** The two asymptotics are
\[
 n_{\rm pw}=2R-\left(\frac{\epsilon^2}{2D_p^2}+o(1)\right)\frac{R}{\log R},
\quad
 n_{\rm BF}=\frac{R^2}{2}\left[L+k\log L+
                 \log\left(\frac{2^{k+2}D_g^2}{\epsilon^2}\right)+o(1)\right].
\]
This claim does not extend the finer remainder in contour.md to all norms.

## Finite directions

First replace each \(V_j\) by a finite subset \(E_j\) containing a nonzero multiple of every coordinate vector in that group. Replace \(N_j(z)\) by \(\max_{v\in E_j}|v\cdot z|\). The resulting field norm combines the component suprema of the finitely many operators \(v\cdot J_j\) with the monotone norm
\[
 \widetilde A((z_{jv}))=A\big((\max_{v\in E_j}|z_{jv}|)_j\big).
\]
Write \(D_{p,E},D_{g,E}\) for the definitions above with these finite sets in place of the dual balls.

For the plane wave all arguments in §§2–4 of sharp.md apply with multipliers \(p_v\). The restriction estimates hold by linearity. Each circle multiplier is bounded and Lipschitz, so the same Hilbert–Schmidt commutator estimate holds with a fixed constant. The common positive measure in (8) now integrates \(|p_v|^2\). The discarded arcs have the corresponding squared norms, and the finite span on the retained intervals approximates the linear combinations. These facts give the displayed plane-wave asymptotic with \(D_{p,E}\).

For Bargmann–Fock, the spatial window construction works for the linear combinations, since its approximation space handles all individual derivatives simultaneously. The omitted tail in (15) has leading factor \(\langle b|p_{v,k}|^2\rangle\) in place of the top moment there. Indeed the lower-order parts have tail norms \(o((\log R)^{-1/2})\), while each top part has norm \(O((\log R)^{-1/2})\). This gives the upper bound.

To verify the lower bound, take positive weights \(\lambda_v\) for all the finitely many directions, using separate indices for different groups. Define
\[
 W(u,\theta)=\sum_v\lambda_v |p_v(\sqrt{2u}\,\omega)|^2,\qquad
 w(\theta)=\sum_v\lambda_v |p_{v,k}(\omega)|^2 .
\]
The presence of the two pure top derivatives implies \(w\ge c_0>0\) and \(W\ge c_0(2u)^k\) for some fixed \(c_0\). For \(k=0\), the single zeroth derivative suffices. Uniformly as \(u\to\infty\),
\[
 W=(2u)^k w(\theta)(1+O(1/u)).
\]
The potential half-power error cancels since all directions are real and consecutive derivative orders differ in complex phase by \(i\). Formula (12) holds with eigenvalue \(2\pi e^{-u}W\).

Use \(q,\tau\) from §5 of sharp.md with this \(w\), and \(L=\log\log R\). On \([1/L,L/2]\) the eigenvalue exceeds \(\tau\) for all sufficiently large \(L\). This follows from the lower bound by \(c_0(2u)^k\), log-concavity of \(u^ke^{-u}\), and the two endpoints. On \([L/2,\infty)\) its ratio to \(\tau\) equals
\[
 (u/L)^k e^{q-u}(1+O(1/L)).
\]
The leading factor decreases on this interval for large \(L\). It exceeds \(1+\tfrac12 L^{-1/2}\) at \(q-L^{-1/2}\) and is smaller than \(1-\tfrac12 L^{-1/2}\) at \(q+L^{-1/2}\), since \(q=L+O(\log L)\). Beyond the latter endpoint the integral of the ratio tends to one uniformly. The missing transition interval has length \(2L^{-1/2}\). This proves the same bound (13) with \(o(1)\) absolute error inside the brackets.

Now (11)–(14) of sharp.md apply to all the directions, including those with vanishing top symbol. In the separation argument the moments are \(\langle b|p_{v,k}|^2\rangle\). Vanishing moments cause no difficulty because the weighted sum \(w\) for strictly positive weights is bounded below. In particular the test function \(\exp\langle\log w\rangle/w\) is strictly positive and smooth. This proves the lower bound with \(D_{g,E}\).

## Passage to the original norms

Choose the sets \(E_j\) to be finite \(\delta\)-nets of \(V_j\) in the dual norm, with the coordinate directions included. For any linear map \(T\) from the dual vector space to a normed space, the triangle inequality gives
\[
 (1-\delta)\sup_{v\in V_j}\|Tv\|\le\max_{v\in E_j}\|Tv\|
                      \le\sup_{v\in V_j}\|Tv\|.
\]
Apply this first to scalar evaluations and then to the two weighted \(L^2\) multipliers. Thus the finite norm is between \(1-\delta\) and \(1\) times the original norm. Both finite constants lie between the same multiples of the original constants. If \(n_E\) denotes the minimum for the finite norm, then
\[
 n_E(R,\epsilon)\le n(R,\epsilon)\le n_E(R,(1-\delta)\epsilon).
\]
For each fixed mesh take the large-\(R\) lower and upper limits of the normalized rank corrections. Sending \(\delta\) to zero afterwards proves the claim. No uniformity in the net cardinality is used.

For example let \(k=1\). For the pointwise Euclidean norm of \((f,f_x,f_y)\), \(|p_v(\omega)|^2=v_0^2+(v_x\omega_x+v_y\omega_y)^2\le1\) on the dual ball, with equality for the value coordinate. Thus \(D_p=1\). For the Euclidean norm applied to the three separate suprema, \(D_p^2=1+\int(\omega_x^2+\omega_y^2)\,d\pi=2\). These two conventions have different plane-wave corrections despite norm equivalence.
