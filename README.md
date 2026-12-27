# PC-2968: Sharp $C^k$ Approximation Dimensions and Basis-Free Covariance-Kernel Comparison for Random Plane Wave and Bargmann–Fock Fields

- **Problem**: PC-2968 (*Covariance-kernel characterization of finite-dimensional $C^k$ approximation dimensions for Gaussian reproducing kernel Hilbert spaces*)
- **Author**: Bo Chen (University of Hong Kong, `bochencs`)
- **AI Assistance**: GPT-6 series (`trace/session_trace.jsonl`, `AI_TRAJECTORY.md`)

## Main Results

For fixed $k \ge 0$ and $0 < \epsilon < 1$, with $w_k(\theta) = (\cos^{2k}\theta + \sin^{2k}\theta)/2$, $\langle f\rangle = \frac{1}{2\pi}\int_0^{2\pi} f(\theta)\,d\theta$, and $L = \log\log R$, we determine the exact sharp asymptotic growth (with leading constants and lower-order corrections) of the minimum deterministic truncation ranks $n_{\mathrm{pw}}(R)$ and $n_{\mathrm{BF}}(R)$ directly from the two covariance kernels without model-specific orthonormal bases (`SHARP.md`, `CONTOUR.md`, `POINTWISE.md`, `paper.pdf`):
$$n_{\mathrm{pw}}(R) = 2R - \left(\frac{\epsilon^2}{2} + o(1)\right)\frac{R}{\log R}, \qquad n_{\mathrm{BF}}(R) = \frac{R^2}{2}\left[L + k\log L + \log\frac{2^{k+2}}{\epsilon^2} + \langle \log w_k\rangle + o(1)\right].$$
This refines the matching order-of-magnitude estimates of prior Grade B Issue #7050 to exact constants, plane-wave rank savings, derivative-sensitive Bargmann–Fock lower-order terms, and quantitative remainders.

## Verification

```bash
uv run --with numpy,scipy python3 -B scripts/check.py
shasum -a 256 -c SHA256SUMS
```
