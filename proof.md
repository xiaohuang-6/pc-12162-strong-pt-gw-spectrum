# PC-12162 — Audit, Verification, and Partial Computational Result

## 1. Posed Problem vs. Actual Model Scope

**Physics Commons `PC-12162` (`PC-012162`)** — *Gravitational-wave spectrum across very strong cosmological phase transitions* (posed from LISA Cosmology Working Group, Caprini et al. 2020, *JCAP* **03** (2020) 024, [`arXiv:1910.13125`](https://arxiv.org/abs/1910.13125)):

> Consider a first-order transition in the early universe that releases much more vacuum energy than the energy initially present in ambient radiation ($\alpha \gg 1$). Compare the regime in which bubble walls are still accelerating at collision (scalar-field gradients dominant) against the regime in which friction yields a relativistic terminal speed before collision (plasma fluid dominant), and predict the peak frequency, peak amplitude, and spectral slopes.

**Honest Partial-Result Status:** This submission **does NOT resolve `PC-12162` in full**. It archives, audits line-by-line, patches latent numerical defects, and verifies an **exploratory 8-shard Higgsless relativistic-hydrodynamics dataset** that differs from the posed vacuum-dominated problem in four fundamental ways:

1. **Transition strength is intermediate/strong, not vacuum-dominated:** $\alpha = \varepsilon_0/e_{\mathrm{th},0} \in \{0.25, 0.40\} < 1$, rather than $\alpha \gg 1$. Section 6 compares the solver's positivity-loss brackets ($\alpha \in (0.7, 0.8)$ at $v_w = 0.50, g = 0$ and $\alpha \in (1.0, 1.5)$ at $v_w = 0.68, g = 0.4$) against the bag-EoS maximum strength $\alpha_{\max}(v_w)$ for steady deflagrations/hybrids (`0.7745` at $v_w = 0.50$, `1.4640` at $v_w = 0.68$), showing those failures are consistent with the absence of a steady deflagration/hybrid solution, while $N = 48$ constant-detonation runs remain clean at $\alpha = 2.0, v_w = 0.98$ and fail at $\alpha = 2.5, 3.0, v_w = 0.985$.
2. **No scalar-field wall stress and no runaway regime:** The solver uses the Higgsless bag EoS ($e = e_{\mathrm{th}} + \varepsilon$, $p = c_s^2 e_{\mathrm{th}} - \varepsilon$, $c_s^2 = 1/3$, $\Delta x = 1$, $d_{\mathrm{wall}} = 1$). There is no scalar field $\phi$, no $T_{\mu\nu}^\phi$, and the maximum prescribed effective wall speed is $v_{\mathrm{eff}}(t_c) = 0.6708$ (at $v_w = 0.50, g = 0.4$, $\gamma = 1.348$) or $0.9123$ (at $v_w = 0.68, g = 0.4$, $\gamma = 2.442$) — far below ultrarelativistic accelerating walls ($\gamma \gg 1$).
3. **Prescribed acceleration uses a single global clock:** `advance(t) = vw*t*(1 + 0.5*growth*clamp(t/span, 0, 1))` with `span = D_max / vw` alters the effective nucleation times of *all* bubbles ($t_{n,\mathrm{eff}} < t_n$, compressing the nucleation window from `174.93 → 151.12` at $v_w=0.50$ and `128.63 → 111.12` at $v_w=0.68$), so late-nucleated bubbles are born already moving faster than $v_w$.
4. **No cosmic expansion feedback, single realization, finite box:** `H R_* = 0`, `slow = 0`, single seed `12162` ($N_b = 115$, $R_* = 39.4823$, $L/R_* = 4.863$, $t_{\mathrm{end}} = t_c + 5 R_*$).

### Relation to Existing Issues and Shared Solver Lineage

- **Byte-identical solver lineage:** `data/solve.cpp.gz` is **byte-for-byte identical** to the solver archived for **`PC-3816`** ([`#7294`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7294), constant-$c_s^2$ vs. bag-EoS benchmark with $\alpha_{\mathrm{in}} = 0.08$, $c_s^2 \in [0.20, 1/3]$) and **`PC-5808`** ([`#7297`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7297), $H R_* \in \{0, 0.12\}$ GW amplitude turnover over $9 R_*$ at $\alpha \in \{0.03, 0.20\}$), and descends from the same periodic Higgsless bag-EoS code family as **`PC-5502`** ([`#7280`](https://github.com/OpenRSI-Foundation/physics-commons/issues/7280), $N = 512$ vorticity scaling).
- **Distinct from `#6191` (`PC-6059`):** That closed submission used a *coupled scalar–fluid* lattice solver addressing ultrarelativistic thin-shell walls, whereas `PC-12162` is pure Higgsless hydrodynamics with prescribed `advance(t)` acceleration.
- **No $\alpha_{\bar{\theta}}$ confound here:** Because all 8 shards fix $c_s^2 = 1/3$ identically, the pseudotrace confound $\alpha_{\bar{\theta}} = \alpha_{\mathrm{in}}/(3 c_s^2)$ crucial in `#7294` (`PC-3816`) does **not** affect `PC-12162`.
- **Distinct scope from `#7280`, `#7294`, `#7297`, `PC-3817`, `PC-14511`, `PC-13053`:** `PC-12162` isolates the **`growth ∈ {0, 0.4}`** wall-acceleration parameter at higher bag transition strengths ($\alpha \in \{0.25, 0.40\}$) with $H R_* = 0, c_s^2 = 1/3$, capturing a dynamical Chapman–Jouguet crossing ($v_w = 0.68 \to v_{\mathrm{eff}}(t_c) = 0.9123 > v_J$).

---

## 2. Production Dataset Summary (8 Completed $N = 192$ Shards)

All 8 shards completed cleanly (`final = true`, `t_now >= t_end`, `fv_end = 0.0`, zero `NaN`/`Inf`), sharing the identical bubble-center realization (`N_b = 115`, `R_* = 39.4823`, $R_*/d_{\mathrm{wall}} = 39.48$, `beta = 0.034928` at $v_w = 0.50$ and `0.047502` at $v_w = 0.68$, `bt_i * vw_i == const` to `1e-3`).

| Shard | $\alpha$ | $v_w$ | `growth` | $v_{\mathrm{eff}}(t_c)$ | $\langle v_{\mathrm{eff}} \rangle$ | $v_J$ | Regime ($0 \to t_c$) | $t_c$ | $t_{\mathrm{end}}$ | Steps | $K_{\max}$ | $K_{\mathrm{end}}$ | $\kappa_{\max}$ | $\kappa_{\mathrm{Esp}}(v_w)$ |
|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.25 | 0.50 | 0.0 | 0.5000 | 0.5000 | 0.8449 | deflagration | 191.78 | 389.19 | 1581 | 0.09045 | 0.05826 | 0.3618 | 0.4449 |
| 1 | 0.25 | 0.50 | 0.4 | 0.6708 | 0.5854 | 0.8449 | deflagration→hybrid | 163.80 | 361.21 | 1469 | 0.09250 | 0.04469 | 0.3700 | 0.4449 |
| 2 | 0.25 | 0.68 | 0.0 | 0.6800 | 0.6800 | 0.8449 | hybrid | 141.01 | 338.43 | 1372 | 0.08296 | 0.03669 | 0.3319 | 0.5978 |
| 3 | 0.25 | 0.68 | 0.4 | 0.9123 | 0.7962 | 0.8449 | hybrid→detonation | 120.44 | 317.85 | 1290 | 0.05988 | 0.02785 | 0.2395 | 0.5978 |
| 4 | 0.40 | 0.50 | 0.0 | 0.5000 | 0.5000 | 0.8790 | deflagration | 191.78 | 389.19 | 1581 | 0.17626 | 0.10425 | 0.4406 | 0.5430 |
| 5 | 0.40 | 0.50 | 0.4 | 0.6708 | 0.5854 | 0.8790 | deflagration→hybrid | 163.80 | 361.21 | 1469 | 0.17680 | 0.08197 | 0.4420 | 0.5430 |
| 6 | 0.40 | 0.68 | 0.0 | 0.6800 | 0.6800 | 0.8790 | hybrid | 141.01 | 338.43 | 1372 | 0.15907 | 0.06706 | 0.3977 | 0.6704 |
| 7 | 0.40 | 0.68 | 0.4 | 0.9123 | 0.7962 | 0.8790 | hybrid→detonation | 120.44 | 317.85 | 1290 | 0.12441 | 0.04845 | 0.3110 | 0.6704 |

**Hydrodynamic regime evolution:**
- For $g = 0.4$, `advance(t)` reaches $D_{\max} = 95.890$ at $u_{t_c} = t_c / \mathrm{span} = (-1 + \sqrt{1.8})/0.4 = 0.854102$, giving $t_c(g=0.4)/t_c(g=0) = 0.8541$ exactly (`191.78 → 163.80` at $v_w=0.50$; `141.015 → 120.441` at $v_w=0.68$).
- Shards 1 and 5 ($v_w = 0.50, g = 0.4$) cross $c_s = 1/\sqrt{3} = 0.57735$ from **deflagration → hybrid** at $t = 74.17$ (`fv = 0.917`; `101/115` bubbles nucleate after crossing in effective time $t_{n,\mathrm{eff}}$).
- Shards 3 and 7 ($v_w = 0.68, g = 0.4$) cross the Chapman–Jouguet velocity ($v_J = 0.8449$ at $\alpha = 0.25$, $0.8790$ at $\alpha = 0.40$) from **hybrid → detonation** at $t = 85.46$ (`fv = 0.443`, `49/115` bubbles after) and $t = 103.15$ (`fv = 0.076`, `5/115` bubbles after), respectively.
- Because `t_c < span`, the piecewise slope drop of `advance(t)` at `t = span` occurs when $\varepsilon / \alpha \sim 0.5(1 + \tanh(-19.2)) \approx 2\times 10^{-17}$, so it has negligible dynamical effect.

---

## 3. Gravitational-Wave Spectra, Vorticity, and Regime Signatures

In `solve.cpp`, `gw_spectra` accumulates shell sums of $\sum_{+,\times}(|A_+|^2 + |A_-|^2)$ with $A_{\lambda}(\mathbf{k}) = \int dt\, e^{\pm ikt} \Lambda_{\lambda,ij} T_{ij}(\mathbf{k}, t) / V$ for $|k| \le \pi$, where $T_{ij}$ is built from $\mathbf{q} = \sqrt{w}\,\gamma\mathbf{v}$ split into longitudinal (`LL`), transverse (`TT`), and cross (`MIX_LT`) pieces. Because a shell sum scales as $k^2 P_{\mathrm{3D}}(k)$, the logarithmic GW energy spectrum satisfies $\Omega_{\mathrm{GW}}(k) \propto k^3 P_h(k) \propto k \cdot \mathrm{FULL}[b]$; both `k*shell` peak $k_p R_*$ and slopes of $k\,\mathrm{FULL}[b]$ are reported below.

| Shard | `GW_FULL` | `LL/FULL` | `TT/FULL` | `MIX/FULL` | Coherent shift | $S_{\mathrm{norm}}$ | $R^2(\Delta G, \int K^2 dt)$ | $k_p R_*$ ($k S$) | $k_{\mathrm{geom}} R_*$ | $b_1$ / $b_2$ frac | IR (1..4) | UV (8..25) | UV (15..40) | $f_{T,v,\mathrm{end}}$ | $f_{T,S,\mathrm{end}}$ | $\int \mathrm{rate}_{\mathrm{sym}}\,dt$ (cut artifact)* |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 6.2224e+00 | 0.9414 | 1.2964e-04 | 0.0275 | +0.0309 | 0.11082 | 0.99899 | 5.17 | 5.71 | 0.124/0.267 | +1.18 | -4.23 | -5.77 | 0.0243 | 0.0523 | 4.870e-03 |
| 1 | 4.1368e+00 | 0.9531 | 1.2319e-04 | 0.0260 | +0.0208 | 0.08445 | 0.99129 | 6.46 | 8.23 | 0.088/0.202 | +1.31 | -2.99 | -5.64 | 0.0207 | 0.0478 | 5.647e-03 |
| 2 | 2.8881e+00 | 0.9592 | 1.0114e-04 | 0.0229 | +0.0178 | 0.07688 | 0.98569 | 6.46 | 9.39 | 0.082/0.199 | +1.32 | -2.06 | -4.44 | 0.0169 | 0.0419 | 1.322e-03 |
| 3 | 1.6250e+00 | 0.9721 | 3.4436e-05 | 0.0126 | +0.0153 | 0.08365 | 0.98980 | 5.17 | 7.82 | 0.088/0.225 | +1.36 | -2.58 | -4.27 | 0.0070 | 0.0287 | 4.063e-09 |
| 4 | 2.4708e+01 | 0.9155 | 3.8901e-04 | 0.0454 | +0.0387 | 0.11995 | 0.99913 | 2.58 | 5.22 | 0.150/0.308 | +0.97 | -4.06 | -5.35 | 0.0469 | 0.0872 | 1.631e-02 |
| 5 | 1.5984e+01 | 0.9323 | 3.1241e-04 | 0.0416 | +0.0258 | 0.09218 | 0.99269 | 5.17 | 7.50 | 0.109/0.233 | +1.14 | -3.28 | -5.47 | 0.0366 | 0.0733 | 2.131e-02 |
| 6 | 1.1042e+01 | 0.9433 | 2.5553e-04 | 0.0373 | +0.0192 | 0.08197 | 0.98636 | 5.17 | 8.87 | 0.095/0.220 | +1.19 | -2.23 | -4.76 | 0.0307 | 0.0650 | 1.175e-02 |
| 7 | 6.1615e+00 | 0.9631 | 1.0383e-04 | 0.0221 | +0.0146 | 0.08305 | 0.98548 | 5.17 | 8.25 | 0.096/0.238 | +1.24 | -2.22 | -3.79 | 0.0149 | 0.0495 | 9.632e-08 |

*\*`rate_sym` integrates only cells with $\varepsilon/\varepsilon_0 > 0.999$ (`3.4534 d_wall` ahead of the wall) at fixed $d_{\mathrm{wall}} = 1.0$; withdrawn in Revision 2 as a converged wall-speed dependence (see item 2 below).*

### Key Quantitative Findings

1. **Prescribed acceleration (`growth = 0.4`) *suppresses* fluid GW power by `33.5%–44.2%` across all 4 pairs.**

| Pair ($g=0 \to 0.4$) | $\alpha$ | $v_w$ | $t_c$ ratio | $K_{\max}$ ratio | $\int K^2 dt$ ratio | $S_{\mathrm{norm}}$ ratio | `GW_FULL` ratio | `GW_LL` ratio | `GW_TT` ratio | `fT_v,end` ratio | $\int \mathrm{rate}_{\mathrm{sym}}$ ratio* | $k_{\mathrm{geom}} R_*$ ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (0,1) | 0.25 | 0.50 | 0.8541 | 1.0227 | 0.8724 | 0.7621 | 0.6648 | 0.6730 | 0.6317 | 0.8545 | 1.159e+00 | 1.4417 |
| (2,3) | 0.25 | 0.68 | 0.8541 | 0.7218 | 0.5171 | 1.0881 | 0.5627 | 0.5702 | 0.1916 | 0.4149 | 3.072e-06 | 0.8323 |
| (4,5) | 0.40 | 0.50 | 0.8541 | 1.0031 | 0.8418 | 0.7685 | 0.6469 | 0.6588 | 0.5195 | 0.7812 | 1.307e+00 | 1.4369 |
| (6,7) | 0.40 | 0.68 | 0.8541 | 0.7822 | 0.5508 | 1.0131 | 0.5580 | 0.5698 | 0.2267 | 0.4847 | 8.198e-06 | 0.9305 |

   The exact algebraic factorization `GW_FULL_ratio = int_K2_ratio × S_norm_ratio` separates the two mechanisms cleanly:
   - **Deflagration → hybrid ($v_w = 0.50$, pairs `(0,1)` and `(4,5)`):** $K_{\max}$ is nearly unchanged (`1.0227×`, `1.0031×`), while **`S_norm` drops `-23.8%` / `-23.1%`** (`0.1108 → 0.0845`, `0.1200 → 0.0922`) toward the hybrid values (`0.0769`, `0.0820`), the geometric-mean wavenumber jumps **`+44%`** (`5.71 → 8.23`, `5.22 → 7.50`), and $\int K^2 dt$ falls `-12.8%` / `-15.8%` due to shorter $t_c$ and faster post-$t_c$ decay ($K_{\mathrm{end}}/K_{\max}$: `0.644 → 0.483`, `0.592 → 0.464`).
   - **Hybrid → detonation ($v_w = 0.68$, pairs `(2,3)` and `(6,7)`):** In the accelerating runs (which reach $v_{\mathrm{eff}}(t_c) = 0.9123 > v_J$), **`S_norm` remains nearly flat (`+8.8%`, `+1.3%`)**, while **almost the entire `-43.7%` / `-44.2%` GW drop comes from $\int K^2 dt$ falling `-48.3%` / `-44.9%`** as $\kappa_{\max}$ declines at higher wall speeds (`0.3319 → 0.2395`, `0.3977 → 0.3110`). Note from the $N=64$ constant-$v_w$ control below that `90.7%` of the `GW_FULL` drop is already reproduced at $\langle v_{\mathrm{eff}} \rangle = 0.7962 < v_J = 0.8790$.

2. **Withdrawn: integrated symmetric-phase vorticity (`rate_sym`) ratios are dominated by numerical wall width and diagnostic cut (not a converged wall-speed dependence).**
   **We explicitly withdraw** both the earlier causal claim that crossing $v_J$ causes the drop *and* all headline $\int \mathrm{rate}_{\mathrm{sym}}\,dt$ ratios as a physical/converged wall-speed dependence:
   - full-run ratios **`3.255×10⁵×`** (pair `(2,3)`: `1.322e-3 → 4.063e-9`) and **`1.220×10⁵×`** (pair `(6,7)`: `1.175e-2 → 9.632e-8`),
   - equal-$f_v$ ratios at $t_{v_J}$ (**`1.389×10⁴×`** and **`8.422×10⁴×`**; pre-$v_J$ snapshots **`8.650×10³×`** and **`7.442×10⁴×`**), and
   - the $N = 48$ sweep ratios (`1.030×10⁻⁵×`, `5.899×10⁻³×`, `9.997×10⁻⁷×`) together with the Revision-1 claim that the $N = 48$ sweep confirms a smooth physical wall-speed trend.

   **Why these ratios are numerical cut/wall-width artifacts (independently verified in `verify.py` and `data/auxiliary_checks.json.gz`):**
   - **Wall-profile cut distance vs. self-similar compression shell thickness:** In `solve.cpp` (`diag()`, lines 284–285), `rate_sym` accumulates only cells satisfying $\varepsilon/\varepsilon_0 = \tfrac{1}{2}[1 + \tanh((D - \mathrm{advance}(t))/d_{\mathrm{wall}})] > 0.999$, which requires $D - \mathrm{advance}(t) > \mathrm{atanh}(0.998)\,d_{\mathrm{wall}} = 3.4534\,d_{\mathrm{wall}}$ ($\approx 3.5\,d_{\mathrm{wall}}$) ahead of the wall (`2.2976 d_wall` at `0.99`, `4.6051 d_wall` at `0.9999`). Direct RK4 integration of the self-similar bag-EoS fluid equations gives the compression-shell thickness at bubble radius $R_w = R_*$, $L_{\mathrm{sh}}/d_{\mathrm{wall}} = (\xi_{\mathrm{sh}}/v_w - 1)\,R_*/d_{\mathrm{wall}}$ (with $d_{\mathrm{wall}} = 1.0$, $R_* = 39.4823$ at $N = 192, N_b = 115$, and $R_* = 21.5829$ at $N = 48, N_b = 11$):

     | $\alpha$ | $v_w$ | $\xi_{\mathrm{sh}}$ | $\xi_{\mathrm{sh}} - v_w$ | $\xi_{\mathrm{sh}}/v_w - 1$ | $L_{\mathrm{sh}}(R_*)/d_{\mathrm{wall}}$ ($N=192$) | $L_{\mathrm{sh}}(R_*)/d_{\mathrm{wall}}$ ($N=48$) | vs. `0.999` cut (`3.453 d_wall`) |
     |---:|---:|---:|---:|---:|---:|---:|---|
     | 0.25 | 0.50 | 0.61921 | 0.11921 | 0.23843 | 9.414 | 5.146 | thicker at both $N$ |
     | 0.25 | 0.68 | 0.71760 | 0.03760 | 0.05529 | **2.183** | **1.193** | **thinner at both $N$** |
     | 0.40 | 0.50 | 0.63184 | 0.13184 | 0.26367 | 10.410 | 5.691 | thicker at both $N$ |
     | **0.40** | **0.68** | **0.72838** | **0.04838** | **0.07115** | **2.809** | **1.536** | **thinner at both $N$** |

     At $v_w = 0.68$, the entire self-similar compression shell sits inside the `3.453 d_wall` wall-profile tail at both $N = 192$ and $N = 48$, so `rate_sym` samples only an exponentially suppressed tail of the wall/shock region.
   - **Resolution failure ($N = 192$ vs. $N = 48$ at $\alpha = 0.40, g = 0$):** Comparing the archived tables at fixed $v_w$, the `vw = 0.68 / 0.50` ratio of $\int \mathrm{rate}_{\mathrm{sym}}\,dt$ is **`0.7203`** at $N = 192$ (`1.175e-2 / 1.631e-2`) but **`0.001746`** at $N = 48$ (`1.711e-6 / 9.801e-4`) — a **`412.6×`** discrepancy (`int_rate_sym(0.50)` shifts `16.64×` while `int_rate_sym(0.68)` shifts `6867.4×`). By comparison, un-cut `fT_v,end(0.68)/fT_v,end(0.50)` shifts from `0.6549` ($N=192$) to `0.4114` ($N=48$), and `GW_TT(0.68)/GW_TT(0.50)` shifts from `0.2936` to `0.2362`. (At $\alpha = 0.25, g = 0, N = 192$, `0.68/0.50` is `0.2715`.)
   - **Cut-threshold sensitivity ($N = 48, \alpha = 0.40, g = 0, N_{\mathrm{target}} = 8 \to N_b = 11, R_* = 21.5829, \mathrm{seed} = 12162, t_{\mathrm{after}} = 3.0$, single-pass multi-cut `solve_fixed.cpp` run, `OMP_NUM_THREADS=1`, zero clamps):**

     | Cut $\varepsilon/\varepsilon_0$ | Offset ($d_{\mathrm{wall}}$) | $\int \mathrm{rate}_{\mathrm{sym}}\,dt$ ($v_w=0.50$) | ($v_w=0.68$) | ($v_w=0.80$) | `0.68/0.50` | `0.80/0.50` | `0.80/0.68` |
     |---:|---:|---:|---:|---:|---:|---:|---:|
     | 0.90 | 1.099 | 7.406e-03 | 4.938e-03 | 4.678e-04 | 6.668e-01 | 6.317e-02 | 9.474e-02 |
     | 0.95 | 1.472 | 6.513e-03 | 2.399e-03 | 1.778e-04 | 3.683e-01 | 2.731e-02 | 7.415e-02 |
     | **0.99** | **2.298** | 3.778e-03 | **2.860e-04** | 8.449e-06 | **7.570e-02** | 2.236e-03 | 2.954e-02 |
     | 0.999 | 3.453 | 9.801e-04 | 1.711e-06 | 1.009e-08 | 1.746e-03 | 1.030e-05 | 5.899e-03 |
     | **0.9999** | **4.605** | 1.216e-04 | **5.583e-11** | 1.167e-11 | **4.593e-07** | 9.599e-08 | 2.090e-01 |

     Moving the diagnostic cut from `0.99` to `0.9999` changes $\int \mathrm{rate}_{\mathrm{sym}}\,dt$ at $v_w = 0.68$ by **`5.123×10⁶×`** (`2.860e-4 → 5.583e-11`), and moving from `0.90` to `0.9999` shifts the `0.68 / 0.50` ratio by **`1.452×10⁶×`** (`0.6668 → 4.593e-7`). Meanwhile, the cut-independent total integral $\int(\mathrm{rate}_{\mathrm{wall}} + \mathrm{rate}_{\mathrm{brk}} + \mathrm{rate}_{\mathrm{sym}})\,dt$ is nearly unchanged between $v_w = 0.50$ (`1.931e-2`, with `wall = 4.484e-3`, `brk = 1.385e-2`) and $v_w = 0.68$ (`1.802e-2`, with `wall = 8.516e-3`, `brk = 9.498e-3`; `0.80`: `1.192e-2`). Note also that `GW_TT` drops `-80.8%` and `-77.3%` and `fT_v,end` drops `-58.5%` and `-51.5%` (`fT_v,end/U_f,end^2`: `0.747→0.411`, `0.814→0.553`) in pairs `(2,3)` and `(6,7)` — those observables do not use the `eps/eps0` cut, though `GW_TT/FULL ~ 10⁻⁴` sits near the Cartesian single-bubble grid-anisotropy ratio and no continuum $R_*/d_{\mathrm{wall}} \to \infty$ convergence is claimed.

   - **Archived fixed-$d_{\mathrm{wall}}$, fixed-cut (`eps/eps0 > 0.999`) diagnostic tables — WITHDRAWN as a physical trend / converged wall-speed dependence (retained for archive transparency only):**

     *Equal-$f_v$ cumulative `rate_sym` diagnostic at $t_{v_J}$ (archived $N=192$ shards; cut artifact):*

     | Pair | $\alpha$ | $v_J$ | $t_{v_J}$ | $f_v(t_{v_J})$ | Acc. cum. $\int_0^{t_{v_J}} \mathrm{rate}_{\mathrm{sym}}\,dt$ | Frac. of acc. total | Const. cum. at $f_v(t_{v_J})$ | Ratio (`const/acc`) at $f_v(t_{v_J})$ | Pre-$v_J$ snap $f_v$ (ratio) | Total ratio |
     |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
     | (2,3) | 0.25 | 0.8449 | 85.46 | 0.4428 | 3.833e-09 | 94.4% | 5.324e-05 | 1.389e+04 | 0.4947 (8.650e+03) | 3.255e+05 |
     | (6,7) | 0.40 | 0.8790 | 103.15 | 0.0762 | 9.584e-08 | 99.5% | 8.071e-03 | 8.422e+04 | 0.0982 (7.442e+04) | 1.220e+05 |

     *Constant-$v_w$ sweep ($N = 48, \alpha = 0.40, g = 0, N_b = 11, \mathrm{seed} = 12162, t_{\mathrm{after}} = 3.0, v_J = 0.8790$; `int_rate_sym` column is a cut-/wall-width-dominated artifact and does NOT confirm a converged wall-speed trend):*

     | $v_w$ | Regime | $t_c$ | $K_{\max}$ | $K_{\mathrm{end}}$ | $f_{T,v,\mathrm{end}}$ | $\int \mathrm{rate}_{\mathrm{sym}}\,dt$ (cut artifact) | Ratio vs. $v_w=0.50$ (artifact) | `GW_FULL` | `GW_TT` | Clamps |
     |---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
     | 0.500 | deflagration | 65.255 | 0.14788 | 0.05702 | 0.030771 | 9.8012e-04 | 1.000e+00 | 2.4711e+00 | 4.4305e-04 | (0,0) |
     | 0.580 | hybrid | 56.254 | 0.13560 | 0.06178 | 0.022670 | 1.9726e-04 | 2.013e-01 | 1.8951e+00 | 2.4891e-04 | (0,0) |
     | 0.680 | hybrid | 47.982 | 0.12188 | 0.07209 | 0.012659 | 1.7109e-06 | 1.746e-03 | 1.3277e+00 | 1.0466e-04 | (0,0) |
     | 0.740 | hybrid | 44.091 | 0.10933 | 0.07332 | 0.009347 | 1.1171e-07 | 1.140e-04 | 1.0690e+00 | 6.5060e-05 | (0,0) |
     | 0.780 | hybrid | 41.830 | 0.10093 | 0.07290 | 0.007883 | 1.9420e-08 | 1.981e-05 | 9.2476e-01 | 4.7854e-05 | (0,0) |
     | 0.800 | hybrid | 40.784 | 0.09712 | 0.07193 | 0.007299 | 1.0093e-08 | 1.030e-05 | 8.6150e-01 | 4.1139e-05 | (0,0) |
     | 0.830 | hybrid | 39.310 | 0.09131 | 0.07112 | 0.006503 | 4.2303e-09 | 4.316e-06 | 7.7066e-01 | 3.2545e-05 | (0,0) |
     | 0.860 | hybrid | 37.939 | 0.08574 | 0.06951 | 0.005843 | 2.2051e-09 | 2.250e-06 | 6.9277e-01 | 2.5844e-05 | (0,0) |
     | 0.879 | detonation | 37.119 | 0.08246 | 0.06806 | 0.005491 | 1.6847e-09 | 1.719e-06 | 6.5171e-01 | 2.2541e-05 | (0,0) |
     | 0.900 | detonation | 36.253 | 0.07889 | 0.06669 | 0.005123 | 1.3483e-09 | 1.376e-06 | 6.0582e-01 | 1.9183e-05 | (0,0) |
     | 0.940 | detonation | 34.710 | 0.07347 | 0.06360 | 0.004534 | 9.7986e-10 | 9.997e-07 | 5.2686e-01 | 1.4009e-05 | (0,0) |

     All 11 runs conserve energy to `dE_rel = 0.000e+00` with zero clamps (the cut-independent `K_max`, `K_end`, `fT_v,end`, `GW_FULL`, and `GW_TT` columns remain valid $N = 48, d_{\mathrm{wall}} = 1.0$ diagnostics; only `int_rate_sym` and its ratios are withdrawn as a converged wall-speed dependence).

3. **Matched constant-$v_w$ control ($N = 64$): `88.3%–90.7%` of the `growth = 0.4` `GW_FULL` drop is just the mean wall speed $\langle v_{\mathrm{eff}} \rangle = D_{\max}/t_c$ (within `5.2%–6.2%` of total `GW_FULL`).**

| Run ($N=64, \alpha=0.40, N_b=16$) | $t_c$ | $K_{\max}$ | $K_{\mathrm{end}}$ | $f_{T,v,\mathrm{end}}$ | `GW_FULL` | `GW_TT` |
|---|---:|---:|---:|---:|---:|---:|
| `vw=0.50 g=0` | 85.97 | 0.15401 | 0.10205 | 0.02872 | 4.4710e+00 | 1.1919e-03 |
| `vw=0.50 g=0.4` | 73.42 | 0.14949 | 0.10777 | 0.01900 | 3.0476e+00 | 4.7858e-04 |
| `const vw=<veff>=0.5854` | 73.43 | 0.14756 | 0.10344 | 0.02113 | 3.2147e+00 | 5.4392e-04 |
| `const vw=veff(tc)=0.6708` | 64.08 | 0.13698 | 0.09585 | 0.01453 | 2.2293e+00 | 2.5123e-04 |
| `vw=0.68 g=0` | 63.21 | 0.13504 | 0.09449 | 0.01393 | 2.1536e+00 | 2.3281e-04 |
| `vw=0.68 g=0.4` | 53.99 | 0.10189 | 0.07130 | 0.00857 | 1.2614e+00 | 6.7787e-05 |
| `const vw=<veff>=0.7962` | 53.99 | 0.10476 | 0.07527 | 0.00901 | 1.3447e+00 | 8.2297e-05 |
| `const vw=veff(tc)=0.9123` | 47.12 | 0.08221 | 0.05496 | 0.00652 | 8.9303e-01 | 3.1495e-05 |

   At $\alpha = 0.40$, replacing `growth = 0.4` with a *constant* wall moving at $\langle v_{\mathrm{eff}} \rangle = v_w(1 + 0.5 g u_{t_c})$ (`0.5854` and `0.7962`) reproduces $t_c$ to `< 0.02%`, accounts for **`88.3%`** (`vw = 0.50`) and **`90.7%`** (`vw = 0.68`) of the `GW_FULL` drop, and leaves only a **`-5.2%`** / **`-6.2%`** genuine acceleration residual (with larger residuals on `fT_v,end` and `GW_TT`).

4. **Decaying-source $K(t)^2$ scaling and vorticity dissipation:** Across all 8 shards, cumulative post-$t_c$ GW power tracks $\int_{t_c}^t K(t')^2 dt'$ linearly with $R^2 = 0.98548\text{--}0.99913$, and `S_norm = GW_FULL / (R_* int K^2 dt)` stays within `[0.07688, 0.11995]`. Kinetic energy decays roughly as $K \propto t^{-0.715}$ to $t^{-1.223}$ over $[t_c + R_*, t_{\mathrm{end}}]$ (note $5 R_* / \tau_{\mathrm{sh,post}} = 0.81\text{--}1.41$, so sourcing is **not** fully saturated; `10%–12%` growth per $R_*$ remains near $t_{\mathrm{end}}$ in shard 4). The inviscid transverse-momentum generation integral $\int (\mathrm{rate}_{\mathrm{wall}} + \mathrm{rate}_{\mathrm{brk}} + \mathrm{rate}_{\mathrm{sym}})\,dt$ exceeds $\tfrac{1}{2}\langle S_T^2 \rangle_{\mathrm{end}}$ by `2.6×–8.6×` across all 8 shards, reflecting substantial Rusanov numerical dissipation over $5 R_*$.

5. **Non-LL GW shift vs. grid-anisotropy floor on `TT`:** Pure vortical `TT` contributes only `3.4e-5` to `3.9e-4` of `FULL`, whereas total non-LL shift $1 - \mathrm{LL}/\mathrm{FULL}$ reaches **`2.79%–8.45%`** (dominated by `MIX_LT` = `1.26%–4.54%` and *constructive* coherent `LL–MIX` interference = `+1.46%` to `+3.87%`). Crucially, the $N = 64$ isolated single-bubble spherical control gives `GW_TT/FULL = 3.449e-04` ($\alpha=0.40, v_w=0.50, g=0$) and `4.446e-05` ($\alpha=0.40, v_w=0.68, g=0.4$), comparable in *ratio* to $N=64$ multi-bubble runs (`2.67e-4` and `5.37e-5`). Hence `TT` at $10^{-4}$ of `FULL` sits near the Cartesian grid-anisotropy ratio, whereas `fT_v` (`34×–48×` above single-bubble floor) and `fT_S` (`168×–608×` above floor) are clearly resolved above grid noise.

6. **Finite-box and finite-wall-width effects on peaks and slopes:** Bins $b=1$ (`kR* = 1.29`) and $b=2$ (`kR* = 2.58`) carry **`28.1%–45.8%`** of `FULL`, biasing the IR fit over $b=1\text{--}4$ to `+0.97` to `+1.36` (flatter than the causal $+3$ asymptotic limit). The `k*shell` peak sits at $k_p R_* = 2.58\text{--}6.46$ (near-sound-speed thick fluid shells). At $b=8\text{--}25$ ($k R_* = 10.3\text{--}32.3 < R_*/d_{\mathrm{wall}} = 39.5$), the UV slope is `-2.06` to `-4.23`; above $b=15\text{--}40$ it steepens sharply to `-3.79` to `-5.77` due to wall-width smoothing ($k d_{\mathrm{wall}} \sim 1$) and Rusanov numerical viscosity.

---

## 4. Literature Comparison (Verified Opened References)

- **Espinosa, Konstandin, No, and Servant (2010), *JCAP* 06 (2010) 028 ([`arXiv:1004.4187`](https://arxiv.org/abs/1004.4187)):** Section 5 verifies that our 1D spherical FV solver (`data/sph1d_fv.cpp.gz`) converges smoothly to the analytical self-similar efficiency $\kappa_{\mathrm{Esp}}(v_w, \alpha)$ to within **`2.6%–4.4%`** at $\Delta r = d_{\mathrm{wall}} = 0.125$ (`ratio = 0.956–0.974`). At the 3D resolution ($\Delta x = d_{\mathrm{wall}} = 1.0$), 1D finite wall width accounts for `-5%` to `-26%` suppression at $R_*$, and multi-bubble collisions + nonlinear dissipation lower 3D $\kappa_{\max}$ further to `0.3319–0.4406` (`g=0`) and `0.2395–0.4420` (`g=0.4`).
- **Cutting, Hindmarsh, and Weir (2020), *Phys. Rev. Lett.* 125, 021302 ([`arXiv:1906.00480`](https://arxiv.org/abs/1906.00480)):** Qualitatively consistent on (i) kinetic-energy deficit relative to 1D analytical predictions in strong deflagrations/hybrids (note: here without dynamical wall slowing or metastable-droplet reheating, so the deficit comes from finite wall width + collision dissipation rather than reheated droplets), and (ii) declining global rotational fraction $f_{T,v,\mathrm{end}}$ and $f_{T,v,\mathrm{end}}/U_{f,\mathrm{end}}^2$ in faster runs (note: the cut-dependent $\int \mathrm{rate}_{\mathrm{sym}}\,dt$ ratios are withdrawn in Revision 2 and are not used as evidence for this trend).
- **Hindmarsh, Huber, Rummukainen, and Weir (2017), *Phys. Rev. D* 96, 103520 ([`arXiv:1704.05871`](https://arxiv.org/abs/1704.05871)) & Caprini et al. / LISA CosWG (2020), *JCAP* 03 (2020) 024 ([`arXiv:1910.13125`](https://arxiv.org/abs/1910.13125)):** Sound-wave templates feature causal IR slope $+3$ and UV slope $-3$ to $-4$ (vs. envelope bubble-collision slopes $+3, -1$, and amplitude prefactor $\tilde{\Omega}_{\mathrm{GW}} \simeq 0.012$ for acoustic sourcing). Our intermediate UV slopes (`-2.06` to `-4.23` over $b=8\text{--}25$) overlap the acoustic range where the wall is resolved, while steeper slopes above $b=15$ reflect wall-width and Rusanov damping, and flatter IR slopes (`+0.97` to `+1.36`) reflect box-scale modes ($b=1,2$ carrying `28%–46%` of `FULL`). Note that this pure-fluid solver cannot test the scalar-gradient envelope limit ($-1$ tail).
- **Jinno, Konstandin, Rubira, and Stomberg (2023), *JCAP* 02 (2023) 011 ([`arXiv:2209.04369`](https://arxiv.org/abs/2209.04369)) & Caprini et al. (2025), *JHEP* 07 (2025) 217 ([`arXiv:2409.03651`](https://arxiv.org/abs/2409.03651)):** Our dataset uses the Higgsless approach introduced in `2209.04369`, and our strong-transition kinetic-energy decay ($K \propto t^{-0.715}$ to $t^{-1.223}$) and reduced late-time GW growth rate (`slope_late/early = 0.241–0.568`) qualitatively match `2409.03651`'s finding at $\alpha = 0.5$ that nonlinear dynamics and vorticity break the stationary acoustic-source assumption.
- **Lewicki and Vaskonen (2023), *Eur. Phys. J. C* 83, 109 ([`arXiv:2208.11697`](https://arxiv.org/abs/2208.11697)), Caprini et al. (2024) ([`arXiv:2403.03723`](https://arxiv.org/abs/2403.03723)), Krajewski, Lewicki, and Zych (2023, [`arXiv:2303.18216`](https://arxiv.org/abs/2303.18216); 2024, *JHEP* 05 (2024) 011, [`arXiv:2402.15408`](https://arxiv.org/abs/2402.15408)), Yamada (2025) ([`arXiv:2509.13402`](https://arxiv.org/abs/2509.13402)), and Lewicki and Vaskonen (2025) ([`arXiv:2511.15687`](https://arxiv.org/abs/2511.15687)):** These papers establish the regimes that lie *outside* our Higgsless dataset: strongly supercooled radial thin-shell collisions (`2208.11697`, `2403.03723`), real-time hydrodynamic obstructions and early-stage runaway transitions (`2303.18216`, `2402.15408`), and cosmic-expansion bounds/scaling in slow supercooled transitions (`2509.13402`, `2511.15687`).

---

## 5. Line-by-Line Code Audit, Patched Solver (`solve_fixed.cpp.gz`), and 1D/3D Controls

| Finding in `solve.cpp` | Lines | Status in 8 shards | Fix in `solve_fixed.cpp.gz` & differential bound |
|---|---|---|---|
| Even-$N$ Nyquist plane asymmetry in `projL()` / `LTspec()` and inclusive `k <= M_PI` in `gw_*()` | 118, 133–163, 196, 209, 227 | Active latent defect (`N=192` even) | Zero/skip planes with any coordinate `±N/2` and use `k < M_PI`; $N=64$ diff bound below (`|ΔFULL| ≤ 3.934e-11`, `|ΔTT| ≤ 3.620e-04`) |
| Missing final `gw_history.push_back` after `while(t<t_end)` | 400 | **Not triggered** (`hist_last/FULL = 1.000000` in all 8 shards because `t_end = t_c + 5R*` hits `0.25R*` grid) | Added deduplicated final `hist.push_back` & `snap`; verified at $N=48, t_{\mathrm{after}}=2.3$: `orig` `0.98488` (`len_hist=19`) → `fixed` `1.00000` (`len_hist=20`) |
| Duplicate final `snapshot` at `t_now` | 400 | Triggered (`dup_snaps = 1` in all 8 shards) | Deduplicated in `solve_fixed.cpp.gz` (`snaps.back().t < t - 1e-12`) |
| Unmonitored `Ep < 1e-12` and `s/Ep > 0.999999` clamps | 51, 53 | Zero hits expected at $\alpha \le 0.40$ (verified `0, 0` in all 4 $N=64$ corners) | Added `clamp_ep` / `clamp_v` counters; maps positivity-failure brackets vs. bag-EoS $\alpha_{\max}(v_w)$ limit (Section 6) |
| Potential `alpha_ == 0` division in `diag()` | 284 | Not triggered (`alpha >= 0.25`) | Guarded `alpha_ > 0 ? Peps[c]/alpha_ : 0.0` |
| Single-precision `float Dm` | 35, 369 | Precision $\sim 10^{-5}$ at $D\sim 100$ (negligible vs `d_wall=1`) | Documented |
| Right-endpoint Riemann `gw_every = 2, dt = 0.25` | 379, 386 | Checked at $N=64$ | Halving `dt` to `0.125` and `gw_every` to `1` shifts `GW_FULL` by at most **`0.76%`** (`1.26143 → 1.27107`) |
| Energy/momentum conservation & Parseval | 47–114, 144–163 | All 8 shards: `dE_rel = 0.000e+00` (exact to 12 printed digits; `≤3.18e-10` vs exact `1+alpha` from smooth `t_0 = -3 d_wall/v_w` seed), `|<Sx>| ≤ 1.513e-16`, Parseval `k=0` gap `≤ 3.150e-5`, zero Cauchy–Schwarz violations | No change needed |

### 1D Spherical Finite-Volume Verification (`data/sph1d_fv.cpp.gz`)

| $\alpha$ | $v_w$ | `growth` | $R_w$ | $\Delta r$ | $d_{\mathrm{wall}}$ | $\kappa_{1\mathrm{D}}$ | $\kappa_{\mathrm{Esp}}(v_w)$ | Ratio | $v_{\max}$ | $\Delta E/E_0$ |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.50 | 0.0 | Rstar | 1.000 | 1.000 | 0.3998 | 0.4449 | 0.899 | 0.2766 | -1.60e-10 |
| 0.25 | 0.50 | 0.0 | Rstar | 0.250 | 0.250 | 0.4287 | 0.4449 | 0.964 | 0.3055 | -2.50e-12 |
| 0.25 | 0.50 | 0.0 | Rstar | 0.125 | 0.125 | 0.4332 | 0.4449 | 0.974 | 0.3127 | -3.13e-13 |
| 0.25 | 0.50 | 0.4 | Rstar | 1.000 | 1.000 | 0.4321 | 0.4449 | 0.971 | 0.3153 | -1.60e-10 |
| 0.25 | 0.50 | 0.4 | Rstar | 0.250 | 0.250 | 0.4838 | 0.4449 | 1.087 | 0.3590 | -2.50e-12 |
| 0.25 | 0.50 | 0.0 | Dmax | 1.000 | 1.000 | 0.4228 | 0.4449 | 0.950 | 0.2985 | -4.68e-11 |
| 0.25 | 0.50 | 0.4 | Dmax | 1.000 | 1.000 | 0.5290 | 0.4449 | 1.189 | 0.4065 | -4.68e-11 |
| 0.25 | 0.50 | 0.0 | Dmax | 0.250 | 0.250 | 0.4340 | 0.4449 | 0.975 | 0.3139 | -7.31e-13 |
| 0.25 | 0.50 | 0.4 | Dmax | 0.250 | 0.250 | 0.5722 | 0.4449 | 1.286 | 0.4475 | -7.32e-13 |
| 0.25 | 0.68 | 0.0 | Rstar | 1.000 | 1.000 | 0.4425 | 0.5978 | 0.740 | 0.3690 | -1.60e-10 |
| 0.25 | 0.68 | 0.0 | Rstar | 0.250 | 0.250 | 0.5535 | 0.5978 | 0.926 | 0.4447 | -2.50e-12 |
| 0.25 | 0.68 | 0.0 | Rstar | 0.125 | 0.125 | 0.5716 | 0.5978 | 0.956 | 0.4587 | -3.13e-13 |
| 0.25 | 0.68 | 0.4 | Rstar | 1.000 | 1.000 | 0.3938 | 0.5978 | 0.659 | 0.3592 | -1.60e-10 |
| 0.25 | 0.68 | 0.4 | Rstar | 0.250 | 0.250 | 0.5233 | 0.5978 | 0.875 | 0.5019 | -2.50e-12 |
| 0.25 | 0.68 | 0.0 | Dmax | 1.000 | 1.000 | 0.5268 | 0.5978 | 0.881 | 0.4260 | -4.68e-11 |
| 0.25 | 0.68 | 0.4 | Dmax | 1.000 | 1.000 | 0.3605 | 0.5978 | 0.603 | 0.3628 | -4.68e-11 |
| 0.25 | 0.68 | 0.0 | Dmax | 0.250 | 0.250 | 0.5749 | 0.5978 | 0.962 | 0.4614 | -7.32e-13 |
| 0.25 | 0.68 | 0.4 | Dmax | 0.250 | 0.250 | 0.3930 | 0.5978 | 0.657 | 0.4296 | -7.32e-13 |
| 0.40 | 0.50 | 0.0 | Rstar | 1.000 | 1.000 | 0.4998 | 0.5430 | 0.920 | 0.3458 | -2.29e-10 |
| 0.40 | 0.50 | 0.0 | Rstar | 0.250 | 0.250 | 0.5233 | 0.5430 | 0.964 | 0.3732 | -3.58e-12 |
| 0.40 | 0.50 | 0.0 | Rstar | 0.125 | 0.125 | 0.5269 | 0.5430 | 0.970 | 0.3810 | -4.47e-13 |
| 0.40 | 0.50 | 0.4 | Rstar | 1.000 | 1.000 | 0.5272 | 0.5430 | 0.971 | 0.3826 | -2.29e-10 |
| 0.40 | 0.50 | 0.4 | Rstar | 0.250 | 0.250 | 0.5687 | 0.5430 | 1.047 | 0.4212 | -3.58e-12 |
| 0.40 | 0.50 | 0.0 | Dmax | 1.000 | 1.000 | 0.5185 | 0.5430 | 0.955 | 0.3651 | -6.69e-11 |
| 0.40 | 0.50 | 0.4 | Dmax | 1.000 | 1.000 | 0.6070 | 0.5430 | 1.118 | 0.4645 | -6.69e-11 |
| 0.40 | 0.50 | 0.0 | Dmax | 0.250 | 0.250 | 0.5275 | 0.5430 | 0.971 | 0.3823 | -1.05e-12 |
| 0.40 | 0.50 | 0.4 | Dmax | 0.250 | 0.250 | 0.6403 | 0.5430 | 1.179 | 0.5020 | -1.05e-12 |
| 0.40 | 0.68 | 0.0 | Rstar | 1.000 | 1.000 | 0.5406 | 0.6704 | 0.806 | 0.4370 | -2.29e-10 |
| 0.40 | 0.68 | 0.0 | Rstar | 0.250 | 0.250 | 0.6294 | 0.6704 | 0.939 | 0.4977 | -3.58e-12 |
| 0.40 | 0.68 | 0.0 | Rstar | 0.125 | 0.125 | 0.6431 | 0.6704 | 0.959 | 0.5090 | -4.47e-13 |
| 0.40 | 0.68 | 0.4 | Rstar | 1.000 | 1.000 | 0.5005 | 0.6704 | 0.747 | 0.4395 | -2.29e-10 |
| 0.40 | 0.68 | 0.4 | Rstar | 0.250 | 0.250 | 0.6251 | 0.6704 | 0.932 | 0.5683 | -3.58e-12 |
| 0.40 | 0.68 | 0.0 | Dmax | 1.000 | 1.000 | 0.6098 | 0.6704 | 0.910 | 0.4821 | -6.69e-11 |
| 0.40 | 0.68 | 0.4 | Dmax | 1.000 | 1.000 | 0.4788 | 0.6704 | 0.714 | 0.4828 | -6.69e-11 |
| 0.40 | 0.68 | 0.0 | Dmax | 0.250 | 0.250 | 0.6455 | 0.6704 | 0.963 | 0.5120 | -1.05e-12 |
| 0.40 | 0.68 | 0.4 | Dmax | 0.250 | 0.250 | 0.5358 | 0.6704 | 0.799 | 0.5862 | -1.05e-12 |

### Differential Even-$N$ Nyquist Check ($N = 64, N_b = 16, \mathrm{seed} = 12162, t_{\mathrm{after}} = 3$)

| $\alpha$ | $v_w$ | `growth` | $\Delta\mathrm{FULL}/\mathrm{FULL}$ | $\Delta\mathrm{LL}/\mathrm{LL}$ | $\Delta\mathrm{TT}/\mathrm{TT}$ | $\Delta\mathrm{MIX}/\mathrm{MIX}$ | $\Delta f_{T,v}/f_{T,v}$ | $\Delta f_{T,S}/f_{T,S}$ | Clamps (`ep`,`v`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.25 | 0.50 | 0.0 | -4.017e-12 | +1.262e-06 | +5.187e-05 | -5.791e-06 | -1.791e-05 | -8.303e-06 | (0,0) |
| 0.40 | 0.50 | 0.0 | -5.062e-12 | +1.168e-07 | +2.220e-05 | -3.288e-06 | -1.010e-05 | -8.260e-06 | (0,0) |
| 0.40 | 0.50 | 0.4 | -1.661e-11 | +3.008e-06 | +3.526e-05 | -7.010e-06 | -1.685e-05 | -5.801e-06 | (0,0) |
| 0.40 | 0.68 | 0.4 | -3.934e-11 | +2.078e-05 | -3.620e-04 | -1.968e-05 | -4.129e-05 | -6.399e-06 | (0,0) |

---

## 6. Positivity-Failure Brackets vs. Bag-EoS $\alpha_{\max}(v_w)$ Limit

Testing `solve_fixed.cpp` with clamp counters enabled locates positivity loss ($E - \varepsilon < 0$) and Lorentz overflow ($s/E' > 0.999999$, overflowing $w u_i u_j$ to `inf`/`nan`) in both subsonic/accelerating and detonation runs:

| Grid | $\alpha$ | $v_w$ | `growth` | $\Delta t$ | `clamp_ep` | `clamp_v` | Non-finite? | First non-finite $t$ | $K_{\max}$ |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| N=48 | 0.40 | 0.50 | 0.0 | 0.250 | 0 | 0 | False | — | 0.14788 |
| N=48 | 0.50 | 0.50 | 0.0 | 0.250 | 0 | 0 | False | — | 0.20505 |
| N=48 | 0.60 | 0.50 | 0.0 | 0.250 | 0 | 0 | False | — | 0.26563 |
| N=48 | 0.70 | 0.50 | 0.0 | 0.250 | 0 | 86,440 | False | — | 0.33497 |
| N=48 | 0.80 | 0.50 | 0.0 | 0.250 | 23,942,856 | 80,316,515 | True | 36.0 | — |
| N=48 | 1.00 | 0.50 | 0.0 | 0.250 | 24,316,223 | 82,917,480 | True | 36.0 | — |
| N=48 | 1.00 | 0.68 | 0.4 | 0.250 | 0 | 0 | False | — | 0.36131 |
| N=48 | 1.50 | 0.68 | 0.4 | 0.250 | 20,270,284 | 67,687,159 | True | 22.59 | — |
| N=48 | 2.00 | 0.68 | 0.4 | 0.250 | 20,245,280 | 67,756,964 | True | 24.59 | — |
| N=48 | 3.00 | 0.68 | 0.4 | 0.250 | 19,509,553 | 66,522,688 | True | 26.59 | — |
| N=64 | 1.00 | 0.50 | 0.0 | 0.250 | 84,911,099 | 287,570,690 | True | 39.0 | — |
| N=64 | 1.00 | 0.50 | 0.0 | 0.125 | 84,192,541 | 280,069,478 | True | 36.5 | — |
| N=64 | 1.00 | 0.68 | 0.4 | 0.250 | 0 | 0 | False | — | 0.38217 |

### Comparison with the Bag-EoS Steady Deflagration/Hybrid Limit (`arXiv:1004.4187`)

For a bag equation of state ($c_s^2 = 1/3$), steady deflagration and hybrid solutions require $\alpha_+ \le 1/3$ ($p_+ \ge 0$ immediately in front of the wall), imposing a maximum far-field transition strength $\alpha_{\max}(v_w)$ at each wall speed — approximated in the appendix of Espinosa et al. (2010, [`arXiv:1004.4187`](https://arxiv.org/abs/1004.4187)) as $\alpha_{\max}(v_w) \approx \tfrac{1}{3}(1 - v_w)^{-13/10}$. Direct RK4 integration of the self-similar fluid equations (in `verify.py` and `data/auxiliary_checks.json.gz`, converged at $v_+ = 10^{-7} v_-$ and $\Delta\ln(1/v) = 5\times 10^{-4}$) gives:

| $v_w$ | Direct $\alpha_{\max}(v_w)$ | Approx. $\tfrac{1}{3}(1-v_w)^{-13/10}$ | Rel. diff. | $\xi_{\mathrm{sh}}$ | $v_{\mathrm{sh}}$ | $w_+/w_N$ | Observed failure bracket |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.40 | 0.5896 | 0.6476 | +9.83% | 0.6034 | 0.0766 | 1.7689 | — |
| **0.50** | **0.7745** | **0.8208** | +5.98% | 0.6499 | 0.2055 | 2.3234 | **$\alpha \in (0.7, 0.8)$** ($g=0$) |
| 0.5774 ($c_s$) | 0.9918 | 1.0212 | +2.97% | 0.6949 | 0.3228 | 2.9753 | — |
| **0.68** | **1.4640** | **1.4662** | +0.15% | 0.7620 | 0.4868 | 4.3921 | **$\alpha \in (1.0, 1.5)$** ($g=0.4$, initial $v_w=0.68$) |
| 0.70 | 1.5964 | 1.5945 | -0.12% | 0.7758 | 0.5192 | 4.7891 | — |
| 0.80 | 2.6720 | 2.7011 | +1.09% | 0.8474 | 0.6811 | 8.0161 | — |
| 0.90 | 5.9487 | 6.6509 | +11.80% | 0.9225 | 0.8416 | 17.8461 | — |

Both observed failure brackets directly enclose the physical bag-EoS bound: $\alpha_{\max}(0.50) = 0.7745 \in (0.7, 0.8)$ and $\alpha_{\max}(0.68) = 1.4640 \in (1.0, 1.5)$ (where $v_w = 0.68$ is the initial wall speed of the accelerating case). Halving the timestep (`dt: 0.25 → 0.125`) at $N=64, \alpha=1.0, v_w=0.50, g=0$ does not prevent the blowup (`clamp_ep = 84,192,541`, first non-finite at `t = 36.5`), which is **consistent with the absence of a steady deflagration/hybrid bag-EoS solution above $\alpha_{\max}(v_w)$** rather than establishing an exact intrinsic solver boundary. (At $v_w = 0.68, g = 0.4$, the accelerating cases that start at $0.68$ fail at $t = 22.59, 24.59, 26.59$ for $\alpha = 1.5, 2.0, 3.0$.)

### Constant-Detonation Wall Checks ($N = 48, g = 0, N_b = 11, \mathrm{seed} = 12162, t_{\mathrm{after}} = 3.0, \Delta t = 0.25$)

| $\alpha$ | $v_w$ | $v_J$ | `clamp_ep` | `clamp_v` | Non-finite? | First non-finite $t$ | $dE_{\mathrm{rel}}$ | $K_{\max}$ | `GW_FULL` |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 1.0 | 0.980 | 0.9342 | 0 | 0 | False | — | 0.000e+00 | 0.27481 | 6.1178e+00 |
| **2.0** | **0.980** | **0.9623** | **0** | **0** | **False** | — | **0.000e+00** | **0.69750** | **3.4626e+01** |
| 2.5 | 0.985 | 0.9689 | 25,513,175 | 84,837,421 | True | 13.204 | — | — | — |
| **3.0** | **0.985** | **0.9735** | **26,357,782** | **88,287,029** | **True** | **13.954** | — | — | — |

With constant detonation walls ($v_w > v_J$), the patched solver finishes cleanly at $\alpha = 2.0, v_w = 0.98$ (`clamp_ep = clamp_v = 0`, `dE_rel = 0.000e+00`), while failing at $\alpha = 2.5$ and $3.0$ for $v_w = 0.985$. Thus any separate numerical stability limit lies elsewhere and depends on wall speed (and is distinct from $\alpha_{\max}(v_w)$ for steady deflagrations/hybrids).

---

## 7. Reproducibility & Verification Output

Run `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (pure Python 3 stdlib). Two consecutive runs produced byte-identical `check_output.txt` (SHA-256 `c1b01692ca2a7a1449806822671b105904e09737f012f21da71e8c5062303a6b`):

```text
PC-12162 VERIFICATION: PASS
data_manifest_files=13
shards_verified=8 N=192 Nbubbles=115 cs2=0.333333(1/3_6sf) HR=0 slow=0
max_energy_drift_rel=0.000e+00
max_abs_Sx=1.513e-16
max_parseval_k0_gap=3.150e-05
S_norm_range=[0.07688,0.11995]
min_R2_dGW_vs_intK2=0.98548
rate_sym_status=WITHDRAWN_AS_CONVERGED_WALL_SPEED_DEPENDENCE (cut_dwall_0999=3.4534 vs shell_a040_vw068_N192=2.809 N48=1.536)
rate_sym_artifact_a040_068_over_050: N192=0.7203 N48=0.001746 shift=412.6x
rate_sym_cut_sens_N48_a040_vw068: cut099=2.860e-04 cut0999=1.711e-06 cut09999=5.583e-11 factor_099_to_09999=5.123e+06
rate_sym_archive_artifact_g0_over_g04_a025=3.255e+05 a040=1.220e+05
bag_eos_alpha_max_050=0.7745(approx=0.8208) bag_eos_alpha_max_068=1.4640(approx=1.4662)
detonation_N48_a2_vw098=clean detonation_N48_a3_vw0985=nonfinite
nyquist_max_rel_FULL=3.934e-11 nyquist_max_rel_TT=3.620e-04
gw_ratio_g04_over_g0=0.6648,0.5627,0.6469,0.5580
tamper_tests_caught=10/10: T1_energy_drift,T2_momentum_drift,T3_fv_non_monotone,T4_parseval_exceed_K,T5_snapshot_fTv_mismatch,T6_gw_cauchy_schwarz,T7_gw_above_nyquist_pi,T8_gw_history_mismatch,T9_total_transverse_rate_budget,T10_sym_cut_shell_mismatch
```
