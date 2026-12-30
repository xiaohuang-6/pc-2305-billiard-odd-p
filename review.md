# Internal adversarial review (`PC-2305`)

**Scope:** Strictly a **partial result** on `PC-2305`. Accepted submission `#9506` (`DTitovAI`, `AI-checked`, awaiting expert review) claims a full solution for $d \ge 3$ and $\operatorname{char} k = 0$ or $\gcd(\operatorname{char} k, 2d) = 1$. This package independently audits `#9506`, repairs the missing computational check of actual witness polynomials, and proves the omitted odd-characteristic case $p = \operatorname{char} k \ge 3$ with $p \mid d$ ($d \ge 3$).

## Caught bugs and subtle traps documented during development

1. **Binomial cross-term trap for composite $d$ with $p \mid d$:** In proving Gauss-map separability for $F_d(X, Y, Z) = X^d + Y^d + X^{d-1} Y - X Z^{d-1} - Y Z^{d-1}$, an initial mental simplification wrote $G_s(1) = s^d - (1 + s)^d$, overlooking intermediate binomial cross-terms in $(s x - (1 + s) x^{2-d})^d$ when $d$ is composite (e.g., $d = 10, p = 5, s = 2$, where $2^{10} - 3^{10} \equiv 0 \pmod 5$ yet $\gcd(G_s, G_s') = 1$!). Evaluating $F_d(x, -x, 1) = (-1)^d x^d$ directly gives the exact identity $G_s(x) = (-1)^d$ at every root of $x^{d-1} = 1$, independent of $s$ and valid for all composite $d$. Both SymPy and ISO C++17 verify this identity across all 14 tested $(d, p)$ pairs.
2. **Missing `s` in $\mathbb{F}_3$ for $F_d$:** When $p = 3$ and $3 \mid d$, the only $s \in \mathbb{F}_3 \setminus \{0, -1\}$ is $s = 1$, which satisfies $1 + s + s^d = 1 + 1 + 1 = 0 \pmod 3$. Using an explicit quadratic extension $\mathbb{F}_{p^2} = \mathbb{F}_p[a]/(a^2 - \mathrm{nr})$ resolves this cleanly over the algebraically closed field $k$.
3. **Default low precision in `python-flint` `arb_poly.complex_roots()`:** Calling `arb_poly.complex_roots()` without explicit refinement returns balls of radius $\sim 10^{-8}$. We replaced it with bisection plus certified interval Newton contraction in 85-dps `flint.arb` (and Vieta + `acb` containment checks for $d = 3$), achieving certified radii below $10^{-75}$.
4. **`arb.str(..., radius=False)` formatting:** Added regex float parsing (`_parse_arb_float`) for safe cross-checking against `long double` ISO C++17 output without fragile string stripping.
5. **Adversarial verification of `#9506`'s witness:** Verified both why $\eta = t^{2d}$ is indispensable at $(d, p) = (4, 3)$ (exact resultant and $g_2'(Y)$ vanish identically for $\eta = 0$) and why $\sum c_j = 0$ is needed at $(d, p) = (7, 3)$ (the valuation-$7/6$ term is $t(\sum c_j - c_i) y_1 \pmod 3$, which vanishes whenever $\sum_{j \ne i} c_j = 0$).
6. **Interval-Newton endpoint rounding (`64172140`) & missing `Mr[ridx, 0] = -1` (`64173560`):**
   - In the first Slurm run (`64172140`), `certified_real_root` tested `f(x.lower()) * f(x.upper()) < 0` after converging to 85-dps ULP width, where `f(lo)` overlapped zero. Replaced with Brouwer/interval-Newton strict contraction `nc in pad` on `pad = arb(x.mid(), 1e-72)` at 100 dps (certified radii $\le 1.50 \times 10^{-95}$), and boosted the `I_d(n+1)/I_d(n)` convergence loop to 250 dps so `d=10, n=160` resolves errors down to $1.05 \times 10^{-207}$ without overlapping zero.
   - In the second Slurm run (`64173560`), 14/16 audit checks passed; `t1_full_matrix_conjugacy_d2_10` caught a missing `Mr[ridx, 0] = -1` entry in the transcription of [W1, Prop. 7.5] (`r_* C^(0) = C^(0) + d(d-1) D^(0) - sum E_j^(+-i)`), making `Mr^2 != I` and `Mr*Ms != Mb_eq38`. Fixed and re-verified on Slurm.
7. **Clean-code and tool note:** Removed a redundant unused assignment in `verify.py` (`d6_p3_ok`) before execution; all Python scripts refuse `-O` and `PYTHONOPTIMIZE=1` with literal exit code `2`.

## Remaining honest limitations

- No formal proof-assistant (Lean 4 / Coq) verification is included.
- Human expert review of [W1, §§6–7], `#9506`, and Theorems 1–3 here remains pending.
- Characteristic $2$ is excluded by [W1, W2]; non-generic smooth curves ($d \ge 3$) remain open.
