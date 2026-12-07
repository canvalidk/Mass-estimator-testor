# E26 · Informational Recoverability of Push Energy from Carried Curves

A central carried-state question (`problems/O20.md`, `T83`, `T86`) is whether the push information $(\tau, n)$ used by Layer-2 cuts (`ours37e`, E25's `sup_max`, and E26's `T_mc`) can be discarded after forming the evidence curve and recovered later, or whether it is informationally irreducible.

## Standard mathematics first

- **Sufficiency and minimal carried state:** Lehmann & Romano (2005), §2.6; `T83` (E17) and `T86` (E22) on `main`.
- **Harmonic identity for degree-2 rational curves:** On any common-geometry arc $\theta \in [0, \theta_{\mathrm{arc}}]$ ($\theta_{\mathrm{arc}} = \arccos(-\rho) \in (0, \pi)$), $K(\theta) = \bar K + P\cos(2\theta) + Q\sin(2\theta)$ satisfies the harmonic ODE $K''(\theta) = -4(K(\theta) - \bar K)$ identically.

---

## Proposition E26-4 (Exact Four-Case Recoverability of Push Information)

Given independent nonsingular Gaussian readings $[(F_i, a_i, \Sigma_i)]$, the push energies $\tau_i(m) = \|U_i(m)\|^2$ and component counts $n_i$ are **never external user inputs** — they are always computable from the raw readings. As **carried state** after discarding the raw readings, recoverability splits into four exact cases:

| Carried state | Recover $\tau(m)$? | Recover $n$? | Exact mathematical reason |
|---|---|---|---|
| **1. One common-instrument *unshifted* curve $K(m)$** (known chart $\theta(m)$, any $\rho \in (-1, 1)$) | **Yes — exact** | **No** | Local identity $\tau(\theta) = K(\theta) + \frac{1}{2} K''(\theta)$ recovers $\tau$ everywhere without leaving $[0, \theta_{\mathrm{arc}}]$; $n$ cannot be recovered because identical $2\times 2$ PSD Gram matrices arise at $n = 3$ and $n = 300$ (`T86`). |
| **2. One-body *re-zeroed* curve $D(m) = K(m) - k_{\min}$** | **No** | **No** | $D(\theta) + \frac{1}{2} D''(\theta) = \tau(\theta) - k_{\min}$; adding $c I_2$ ($c > 0$) to the Gram matrix leaves $D$ identical while shifting $\tau(\theta) \mapsto \tau(\theta) + c$. |
| **3. Mixed-instrument *unshifted* sum $K = K_1 + K_2$** ($\Sigma_1 \ne \Sigma_2$) | **No** | **No** | Shifting PSD Gram matrices $(S_1, S_2) \mapsto (S_1 + \delta I_2,\; S_2 - \delta I_2)$ preserves $K_1(m) + K_2(m)$ identically for all $m \in [0, \infty]$ while transferring push energy $\tau_1 \mapsto \tau_1 + \delta,\; \tau_2 \mapsto \tau_2 - \delta$. |
| **4. Two-body *unshifted* lumped curve $K_{1+2} = K_1 \mathbin{\square} K_2$** | **No** | **No** | Infimal convolution is many-to-one: both floor shifts $(K_1 + \delta) \mathbin{\square} (K_2 - \delta) = K_1 \mathbin{\square} K_2$ and Body 1 $\leftrightarrow$ Body 2 swaps preserve $K_{1+2}$ identically while changing $(\tau_1, \tau_2)$ (and for `T_mc`, changing which body has $w_i = 0$ vs $w_i = 1$). |

### Proof of Case 1 (valid for arbitrary correlation $\rho \in (-1, 1)$)

In the whitened common-instrument arc coordinate $\theta \in [0, \theta_{\mathrm{arc}}]$, total whitened reading energy $e_{\mathrm{tot}} = \|F_W\|^2 + \|a_W\|^2$ decomposes orthogonally at every candidate $\theta$ as $e_{\mathrm{tot}} = K(\theta) + \tau(\theta)$, while $K(\theta) = \frac{1}{2} e_{\mathrm{tot}} + P\cos(2\theta) + Q\sin(2\theta)$ for $P = \frac{1}{2}(A - C), Q = -B$. Differentiating twice in $\theta$:
$$K''(\theta) = -4\big(P\cos(2\theta) + Q\sin(2\theta)\big) = -4\big(K(\theta) - \tfrac{1}{2} e_{\mathrm{tot}}\big) = 2\big(\tau(\theta) - K(\theta)\big).$$
Rearranging gives the exact local identity
$$\tau(\theta) = K(\theta) + \tfrac{1}{2} K''(\theta) \qquad \forall\, \theta \in [0, \theta_{\mathrm{arc}}],$$
requiring no analytic continuation outside $[0, \theta_{\mathrm{arc}}]$ even when $\theta_{\mathrm{arc}} = \arccos(-\rho) \ne \pi/2$.

For non-recoverability of $n$ in Case 1: any strictly positive-definite $2\times 2$ Gram matrix $S$ (e.g. $A = 10, B = 20, C = 300$, giving $\tau(0) = 300$) can be realized identically by $n = 3$ components (`push_weight(300, 3) = 1.0`, strong signal) and by $n = 300$ components (`push_weight(300, 300) = 0.0`, pure rest noise).

Cases 2, 3, and 4 follow directly from the explicit realizable PSD Gram perturbations listed in the table, each checked directly in the test suite. $\square$

---

## Consequence for the Carried State

- **One common instrument:** $(K, n)$ — the unshifted curve $K(m)$ plus the single integer $n$ — is the exact minimal sufficient state for both Layer 1 and Layer 2 (`ours37e` and E26's `push_weight(tau, n)`). Stripping $k_{\min}$ (moving from $K$ to $D$) loses $\tau$.
- **Mixed instruments or two independently pushed bodies:** Once readings of different noise shapes are summed into $K_1 + K_2$ or two bodies are lumped into $K_1 \mathbin{\square} K_2$, the individual push energies are **informationally destroyed** and cannot be recovered from the combined curve. Layer 2 must therefore hold onto the separate per-body (and per-instrument) states until the cut is made.

[Reproducible checks](../tests/test_e26_push_recoverability.py)
