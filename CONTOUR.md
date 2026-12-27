# PC-2968 — A quantitative remainder for the maximum norm

Use the maximum of all component suprema as in (1)–(2) of [sharp.md](sharp.md). Let \(X=\log R\) and \(L=\log X\). The following estimates use constants depending only on \(k,\epsilon\).
\[
 n_{\rm pw}=2R-\frac{\epsilon^2R}{2X}
                   +O\left(\frac{RL}{X^2}\right),\qquad
 n_{\rm BF}=\frac{R^2}{2}\left[\langle q\rangle+
                   O\left(\frac{L}{X}\right)\right].                         \tag{16}
\]
Here \(q(\theta)>k\) is the **outer** solution of
\[
 w_k(\theta)(2q)^k e^{-q}=h,
 \qquad
 \left\langle w_k(\theta)\int_{q(\theta)}^\infty (2u)^k e^{-u}\,du\right\rangle
                      =\frac{\epsilon^2}{4X}.                               \tag{17}
\]
The scalar \(h\) is determined by the second condition. The positive smooth function \(w_k\) is defined in §1 of sharp.md. For all sufficiently large \(X\), (17) has a unique small \(h>0\). On the outer branch each solution is smooth and decreasing in \(h\). Thus the left side in the second equation increases continuously from zero. For \(k=0\) take \(q=\log(4X/\epsilon^2)\).

The error inside square brackets in (16) is smaller than every fixed inverse power of \(L\). For example with \(c=\log(2^{k+2}/\epsilon^2)+\langle\log w_k\rangle\), we have
\[
 \langle q\rangle=L+k\log L+c+
           \frac{k^2\log L+k(c+1)}{L}
                 +O\left(\frac{(\log L)^2}{L^2}\right).                    \tag{18}
\]
To see this, divide the tail integral by its integrand at \(q\) and integrate by parts. The ratio is \(p_k(q)=\sum_{j=0}^k k!/(k-j)!\,q^{-j}\). Hence \(h=\epsilon^2/(4X\langle p_k(q)\rangle)\). Since \(q\to\infty\) uniformly, \(h\sim\epsilon^2/(4X)\). Taking logs in (17) gives \(q=L+O(\log L)\) uniformly and then
\[
 q=L+k\log q+\log(2^{k+2}w_k/\epsilon^2)+\log\langle p_k(q)\rangle.
\]
Substitute once using \(\log\langle p_k(q)\rangle=k/L+O((\log L)/L^2)\) and expand \(\log q\) to obtain (18). This identity can also be iterated to arbitrary fixed order.

## 1. The error in the variance comparison

In (5) of sharp.md one can take an additive \(O(L/X)\) on the right. In the packing argument set the variance threshold to \((m_\alpha^2+C L/X)/(4X)\). The chosen points still have absolute pairwise covariances at most \(X^{-2}\). For \(M\ge c_0 R^2/X^{30}\) independent standard normals the squared expected maximum is at least \(4X-O(L)\). Indeed take exactly \(\lfloor c_0 R^2/X^{30}\rfloor\) variables and use the level \(\sqrt{2\log M-5\log\log M}\). The probability that all are below this level is at most \(\exp[-c_1(\log M)^2]\) by the normal lower tail estimate. The contribution of a negative maximum is exponentially small by Cauchy–Schwarz and independence. Thus the comparison would imply
\[
 m_\alpha^2\ge(4X-O(L))
       \left[\frac{m_\alpha^2+C L/X}{4X}-X^{-2}\right],
\]
a contradiction for sufficiently large \(C\), since \(m_\alpha\le\epsilon\). The exceptional area contributes \(O(X^{-2})\) after multiplication by \(4X\), even for the projected sphere.

Conversely, if the largest pointwise component variance is \(s^2=O(1/X)\), the square of the expected maximum norm is at most \(4Xs^2+O(L/X)\). Use (6) with mesh \(X^{-2}\), a union bound over all components and points, and the normal absolute maximum expectation bound \(s\sqrt{2\log(2M)}\) for \(M\) variables. There are \(O(R^2X^4)\) net points. Chaining costs \(O(X^{-3/2})\) in expectation.

For the plane wave the trace errors in §3 of sharp.md are \(O(R^{-1/6})\), negligible here. Use (8) with \(\alpha=0\) to obtain the lower bound in (16). For the upper bound omit two opposite arcs of combined normalized length \((\epsilon^2-C L/X)/(4X)\) and use §4. Every derivative multiplier has modulus at most one, and the rank loss from extensions and excess Fourier modes is \(O(R^{3/4})\). This proves the first estimate.

## 2. The outer contour for Bargmann–Fock

For the lower bound take the two pure \(k\)-th derivative components with equal weights, adding weight \(3h\) to the zeroth component. Repeated components have their weights summed. Formula (12) applies to this finite list of orders, with the nonzero symbol eigenvalue
\[
 2\pi e^{-u}\big[w_k(\theta)(2u)^k+3h\big].
\]
The proof of (12) only uses the outer product of the weighted multipliers. Set \(\tau=2\pi h\). On \(0\le u\le1\) the added term covers this threshold, since \(3/e>1\). On \(1\le u\le q\) the top-order term covers it by log-concavity and the two endpoint values. On \(u\ge q\) the minimum in (12) is at least the top-order term including its exponential factor. Thus the left side of (12) is at least
\[
 h\left(\langle q\rangle-\frac{2n}{R^2}\right)+\frac{\epsilon^2}{4X}.
\]
By §1 it is at most \((1+3h)[\epsilon^2/(4X)+O(L/X^2)]\). Since \(h\sim\epsilon^2/(4X)\), this gives the lower half of (16). The small added weight controls frequencies close to zero where pure top derivatives can vanish.

For the upper bound replace the radial boundary in §6 of sharp.md by \(q(\theta)+C L/X\). The two pure top variances on the omitted region agree by symmetry. At boundary \(q\) their common value is \(\epsilon^2/(4X)\). Shifting the boundary outward by \(a=C L/X\) reduces this by a factor at most \(e^{-a/2}\), since for \(u\ge q\ge2k\) the log derivative of \(u^k e^{-u}\) is at most \(-1/2\). Hölder bounds every mixed top variance by this same value. All lower-order variances are smaller for large \(R\), using \(w_k\ge c_k>0\) and \(u\ge q\to\infty\) on the tail.

The window construction still applies. Differentiating the first equation of (17) gives \(q'=O(1)\), so the perimeter bound remains \(O(\sqrt L)\). The added error in the rank inside the brackets in (16) is \(O(R^{-1/8}\sqrt L+R^{-1/4}L)\) aside from the boundary shift. The spectral approximation error \(O(R^{-2})\) in norm is also negligible. The upper comparison in §1 proves admissibility for large \(C\), as required.

## 3. A finite formula for the sum convention

For the sum of component suprema, (3) of sharp.md gives an additional finite-dimensional formula
\[
 D_{\rm BF}^2=\inf_{\substack{\lambda_\alpha>0,\ |\alpha|=k\\
                                  \sum\lambda_\alpha=1}}
       \exp\left\langle\log\sum_{|\alpha|=k}
                        \frac{a_\alpha}{\lambda_\alpha}\right\rangle .
\]
Indeed \((\sum\sqrt{z_\alpha})^2=\inf_\lambda\sum z_\alpha/\lambda_\alpha\) by Cauchy–Schwarz. Apply this to \(z_\alpha=\langle b a_\alpha\rangle\), interchange the two infima, and minimize over \(b\) by the same Jensen argument as in (14). This formula concerns the constant in (2) for the sum convention. Estimate (16) concerns the maximum convention.
