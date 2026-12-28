# PC-2007 — Analytical Tagged-Flow Theory, Reduced Charge-Resolved $r$-Process Network, Legacy Archive Audit, and Dec 2026 Primary-Source Audit

**Problem:** [PC-2007 (`PC-002007`) — Impact of superheavy nuclei and fission recycling on astrophysical $r$-process nucleosynthesis](https://openrsi.foundation/openrsi-physics/commons/p/PC-002007/)  
**Scope:** **Partial result.** Full calibrated predictions of final isotope yields and elemental abundances across realistic binary neutron-star merger (BNSM) hydrodynamic trajectories require microscopic dripline nuclear masses, fission barriers, fragment yields, and $\beta$-decay/$\beta$df rates beyond current laboratory measurements (as restated in `arXiv:2510.21102v1`, Sec. 2.2 and Sec. 7.3, and highlighted by the Nov–Dec 2026 BSkG3 I/II releases `arXiv:2611.34413v1` and `arXiv:2612.36875v1`). Note that upheld challenge `#4956` corrected the statement threshold notation to $Z \geq 104$.

---

## 1. Theorem 1 — Exact Tag Invariance, Phase-Type Cycle Decomposition, Light-Fission Cancellation, and Parent-Depletion Paradox

Consider the continuous-time 8-state tagged compartmental ODE generalizing the 4-reservoir exploratory model (seed $S$, lower parents $L$ representing $Z < 104$, upper parents $H$ representing $Z \geq 104$, and frozen residual $R$, duplicated over permanent tag $\tau \in \{0,1\}$):
$$\frac{dm}{dt} = Q(t)\,m(t), \qquad m(0) = e_{0,S},$$
with neutron-capture drive $a(t) > 0$, promotion $g(t) = \gamma a(t)$, light-parent fission rate $\ell > 0$, heavy-parent ($Z \geq 104$) fission rate $f > 0$, and freeze-out rate $s > 0$. Heavy fission permanently transfers mass from both $(0,H)$ and $(1,H)$ into $(1,S)$.

**Exact symbolic results** (`SymPy 1.14.0`, `src/exact_symbolic_proofs.py`, `80/80` zero-residual checks):
1. **Conservation and tag lumping.** Every column sum of $Q(t)$ vanishes identically, so $\sum_{\tau,i} m_{\tau,i}(t) \equiv 1$ and $m_{\tau,i}(t) \geq 0$ for all $t \geq 0$. With lumping matrix $L = [I_4 \;\; I_4]$, $L Q(t) = Q_4(t) L$ identically: aggregate reservoir masses $M_i(t) = m_{0,i}(t) + m_{1,i}(t)$ cannot identify how much matter has visited $Z \geq 104$.
2. **Exact cycle-resolved lineage decomposition.** Expanding $M_i(t) = \sum_{k=0}^\infty m_i^{(k)}(t)$ by the exact number $k$ of $H \to S$ fission events (following the tracing philosophy of `arXiv:2008.06075v1`), we obtain $m_0(t) = m^{(0)}(t)$ and $m_1(t) = \sum_{k=1}^\infty m^{(k)}(t)$. Thus:
   - First-passage tagged mass fraction: $F_{\geq 1}(T) = \sum_{i} m_{1,i}(T) = \int_0^T f m_H^{(0)}(t)\,dt = \sum_{k=1}^\infty P_k(T)$.
   - Integrated $Z \geq 104$ fission flux (repeats included): $\Phi_H(T) = \int_0^T f M_H(t)\,dt = \sum_{k=1}^\infty k P_k(T) = \mathbb{E}[K]$.
   - Exact repeat excess: $\Phi_H(T) - F_{\geq 1}(T) = \int_0^T f m_{1,H}(t)\,dt \geq 0$, and mean cycle multiplicity $\bar{k}_{\geq 1}(T) = \Phi_H(T)/F_{\geq 1}(T) \geq 1$.
3. **Exact constant-drive closed forms and light-fission cancellation.** For constant $(a, g, \ell, s, f)$, solving $-Q_{3\times 3} \bar{T} = e_S$ gives:
   $$P_{\mathrm{tag}}(\infty) = \frac{g f}{(g+s)(f+s)}, \qquad \Phi_H(\infty) = \frac{g f}{s(f+g+s)}, \qquad \Phi_L(\infty) = \frac{\ell(f+s)}{s(f+g+s)},$$
   $$\bar{T}_H(\infty) = \frac{g}{s(f+g+s)}, \qquad \bar{k}_{\geq 1}(\infty) = \frac{1}{1 - P_{\mathrm{tag}}(\infty)}, \qquad \mathrm{Var}(K) = \frac{P_{\mathrm{tag}}(\infty)}{(1 - P_{\mathrm{tag}}(\infty))^2}.$$
   **Exact cancellation:** both $P_{\mathrm{tag}}(\infty)$ and $\Phi_H(\infty)$ are strictly independent of the lower-parent fission rate $\ell$ ($\partial_\ell P_{\mathrm{tag}} = \partial_\ell \Phi_H = 0$ identically), because light fission returns material to untagged/tagged $S$ without freeze-out. The cycle count $K$ has exact geometric probability generating function $G(z) = (1-p) + p(1-p)z/(1-pz)$ with $p = P_{\mathrm{tag}}(\infty)$.
4. **Parent-depletion paradox ($f \to \infty$ saturation).** As $f \to \infty$:
   $$P_{\mathrm{tag}}(\infty) \to \frac{g}{g+s}, \qquad \Phi_H(\infty) \to \frac{g}{s}, \qquad \bar{k}_{\geq 1}(\infty) \to 1 + \frac{g}{s}, \qquad \bar{T}_H(\infty) \sim \frac{g}{s f} \to 0.$$
   Hence the instantaneous $Z \geq 104$ abundance vanishes precisely when the integrated $Z \geq 104$ fission recycling flux reaches its maximum ceiling.
5. **Exact truncation error of legacy diagonal operator splitting.** Taylor expansion of one legacy step of size $\Delta t$ from $e_S$ yields exact $\mathcal{O}(\Delta t^2)$ local error: $m_{L,\mathrm{leg}} - m_{L,\mathrm{exact}} = +\frac{1}{2}a(\ell+g+s)\Delta t^2 + \mathcal{O}(\Delta t^3)$ and $m_{H,\mathrm{leg}} - m_{H,\mathrm{exact}} = -\frac{1}{2}a g \Delta t^2 + \mathcal{O}(\Delta t^3)$ (global $\mathcal{O}(\Delta t)$ error).

**Certified numerical verification** (`python-flint 0.9.0` 80-dps Arb / 80-dps `mpmath 1.4.1` vs zero-warning ISO C++17):
- Steady-drive benchmark ($a=10, \gamma=0.7, \ell=0.5, s=0.8$): exact Arb ceilings $P_{\mathrm{tag}}(\infty) \to 0.8974358974358975$, $\Phi_H(\infty) \to 8.75$, $\bar{k}_{\geq 1}(\infty) \to 9.75$; exact C++17 vs Arb residual $2.78 \times 10^{-15}$.

| $f$ | $P_{\mathrm{tag}}$ (exact) | $\Phi_H$ (exact) | $\Phi_L$ (exact) | $\bar{k}_{\geq 1}$ | $\bar{T}_H$ | $\mathrm{Var}(K)$ |
|---:|---:|---:|---:|---:|---:|---:|
| `0.2` | `0.179487` | `0.218750` | `0.078125` | `1.2188` | `1.093750` | `0.2666` |
| `1.0` | `0.498575` | `0.994318` | `0.127841` | `1.9943` | `0.994318` | `1.9830` |
| `5.0` | `0.773652` | `3.417969` | `0.283203` | `4.4180` | `0.683594` | `15.1005` |
| `25.0` | `0.869608` | `6.669207` | `0.491616` | `7.6692` | `0.266768` | `51.1475` |
| `100.0` | `0.890313` | `8.116883` | `0.584416` | `9.1169` | `0.081169` | `74.0007` |
| `500.0` | `0.896002` | `8.615597` | `0.616384` | `9.6156` | `0.017231` | `82.8441` |

- Paired non-autonomous cases ($a_0 = 120 \times 0.20883297$, $\gamma=0.7$, $\tau=0.08$, $\ell=0.80203635$, $s=0.87531413$, $K_{\max}=16$): as $f$ increases from `0.5` to `200.0`, $\Phi_H$ rises from `0.118990` to `0.529651` and $F_{\geq 1}$ rises from `0.118544` to `0.454166` ($\bar{k}_{\geq 1}: 1.0038 \to 1.1662$), while $M_H(1)$ collapses **`2.90 million`$\times$** from `1.307e-1` to `4.513e-8`. The cycle-resolved sum $\sum_{k=1}^{16} k P_k$ matches $\Phi_H$ to `4.0e-15`–`1.5e-14` (overflow $P_{>16} \leq 5.0\times 10^{-37}$). Legacy 500-step splitting error reaches `9.78e-3` at $f=200$.
- Cross-check vs 80-dps `mpmath` (`idx ∈ {0,1,4}`): relative error `<= 3.10e-9`, `mpmath` mass conservation `<= 1.27e-80`.

---

## 2. Theorem 2 — Binary Fragment Doubling and Exact Neutron-Economy Cycle Bound

For binary fission $(Z_p, A_p) \to (Z_1, A_1) + (Z_2, A_2) + \nu_n\,n$ with $Z_1+Z_2 = Z_p$ and $A_1+A_2+\nu_n = A_p$:
- Heavy-nucleus number increases by $+1$ per fission event while baryon number and charge are conserved.
- **Exact net neutron cost per full doubling cycle.** Re-capturing *both* fragments $(A_1, A_2)$ back to $A_p$ requires $(A_p - A_1) + (A_p - A_2)$ neutrons, while $\nu_n$ prompt neutrons are returned; hence:
  $$\Delta N_{\mathrm{net}} = (A_p - A_1) + (A_p - A_2) - \nu_n \equiv A_p,$$
  identically independent of prompt multiplicity $\nu_n$ and fragment asymmetry $(A_1, A_2)$ (although $\nu_n$ shifts the instantaneous neutron density $Y_n(t)$ and fragment deposition masses).
- **Exact full-doubling ceiling.** Starting from seed $(Z_0, A_0)$ with $Y_{n,0} + A_0 Y_0 = 1$ and $Z_0 Y_0 = Y_e$, baryon conservation $A_p 2^k Y_0 \leq 1$ forces:
  $$k_{\max}(Y_e) = \log_2\!\left(\frac{Z_0}{A_p Y_e}\right).$$

**80-dps Arb certified bounds** for $^{78}\mathrm{Ni}$-like seeds ($Z_0=28, A_0=78$) climbing to $Z=104$ ($A_p=299$):

| $Y_e$ | $Y_{n,0}$ | $Y_{n,0}/Y_{s,0}$ | $2^{k_{\max}}$ | $k_{\max}$ (full doublings) |
|---:|---:|---:|---:|---:|
| `0.01` | `0.9721` | `2722.0` | `9.3645` | `3.2272` |
| `0.02` | `0.9443` | `1322.0` | `4.6823` | `2.2272` |
| `0.03` | `0.9164` | `855.3` | `3.1215` | `1.6422` |
| `0.05` | `0.8607` | `482.0` | `1.8729` | `0.9053` |
| `0.07` | `0.8050` | `322.0` | `1.3378` | `0.4199` |
| `0.10` | `0.7214` | `202.0` | `0.9365` | `-0.0947` |
| `0.15` | `0.5821` | `108.7` | `0.6243` | `-0.6797` |
| `0.18` | `0.4986` | `77.6` | `0.5203` | `-0.9427` |

Negative $k_{\max}$ means the global neutron budget cannot lift the *entire* seed population to $A_p = 299$ simultaneously; only the kinetically fast tail can reach $Z \geq 104$ (explaining the `86x` suppression observed in `disk_wind` vs `cold_tidal` below).

---

## 3. Theorem 3 — Identifiability, Steady-Cycling Robustness, Barrier-Wall Elasticity, and Nonlinear ON/OFF Bias

All identities verified identically by `SymPy 1.14.0`:
1. **Two-source Gram/VIF identifiability.** Separating late fission contributions $\Delta X(Z) = \Phi_L^{\mathrm{late}} Y_L(Z) + \Phi_H^{\mathrm{late}} Y_H(Z)$ yields $\det G = \|Y_L\|^2 \|Y_H\|^2 (1 - \cos^2\theta)$ and variance inflation factor $\mathrm{VIF} = (1 - \cos^2\theta)^{-1}$. For our parameterized yield kernels comparing $Z_p=96$ (lower) vs $Z_p=108$ (superheavy) (80-dps Arb):
   - `symmetric`: $\cos\theta = 0.4797$, $\mathrm{VIF} = 1.2988$, Hellinger $= 0.5545$.
   - `asymmetric_shell` ($Z_H=52$): $\cos\theta = 0.6347$, $\mathrm{VIF} = 1.6747$, Hellinger $= 0.4961$.
   - `broad_super_asym`: $\cos\theta = 0.7871$, $\mathrm{VIF} = 2.6283$, Hellinger $= 0.3636$.
   - **Notable degeneracy at $Z_p = 104$:** comparing `symmetric` vs `asymmetric_shell` at the *same* parent $Z_p = 104$ gives $\cos\theta = 0.9938$, $\mathrm{VIF} = 80.87$, Hellinger $= 0.0644$, because the magic heavy shell $Z_H = 52$ coincides with symmetric scission $Z_p/2 = 52$.
2. **Perron–Frobenius scaling invariance.** For a closed cyclic steady-cycling matrix under uniform rescaling $c > 0$, the normalized stationary abundance vector $X^*$ satisfies $\partial_c X^* \equiv 0$ and scales with waiting-point inverse $\beta$-decay rates $\lambda_{\beta,i}^{-1}$.
3. **Barrier-wall survival elasticity.** Along a multi-stage $\beta$-decay chain competing with fission multiplier $\kappa = e^{-B_f/T_{\mathrm{eff}}}$ and $\beta$df probability $P_{\beta df,i}$:
   $$\frac{\partial \ln S}{\partial \ln \kappa} = -\sum_i p_{\mathrm{fis},i}, \qquad \frac{\partial \ln S}{\partial B_f} = +\frac{1}{T_{\mathrm{eff}}}\sum_i p_{\mathrm{fis},i}.$$
   At $T_{\mathrm{eff}} = 0.65\,\mathrm{MeV}$ (Arb): $\Delta B_f = -1.5\,\mathrm{MeV}$ multiplies fission rates by `10.0512x` and $\Delta B_f = +1.5\,\mathrm{MeV}$ suppresses them by `0.0995x` (`101x` peak-to-peak rate swing across $\pm 1.5\,\mathrm{MeV}$).
4. **Nonlinear ON/OFF comparison bias.** In the linear ($\varepsilon = 0$) constant-drive limit, disabling $H \to S$ satisfies $\Phi_L^{\mathrm{ON}} - \Phi_L^{\mathrm{OFF}} \equiv P_{\mathrm{tag}} \Phi_L^{\mathrm{ON}}$ identically. Turning on neutron-depletion feedback $g_{\mathrm{ON}} = g_0(1 - \varepsilon f/(f+s))$ breaks this identity at $\mathcal{O}(\varepsilon)$ with strictly nonzero analytic coefficient, proving why ON/OFF reaction-network subtraction does *not* equal the true tagged-flow contribution whenever recycling modifies the free-neutron budget.

---

## 4. Reduced Charge-Resolved Tagged-Flow Reaction Network ($Z = 26\text{–}118$)

Implemented independently in zero-dependency ISO C++17 (`src/rprocess_fission_solver.cpp`, compiled with `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`). **Caveat:** this is a transparent, parameterized benchmark reaction network (not a full 8,000-nuclide microscopic SkyNet/PRISM/WinNet calculation). It tracks 93 elements ($Z = 26\text{–}118$) across 3 permanent lineages ($\tau=0$ direct, $\tau=1$ recycled through $88 \leq Z_p \leq 103$ only, $\tau=2$ recycled at least once through $Z_p \geq 104$), convex path mass $A(Z) = \mathrm{round}(2.58 Z + 0.0025 Z^2 + 3.5)$ (passing near $^{78}\mathrm{Ni}$, $^{133}\mathrm{Cd}$, $^{193}\mathrm{Tm}$, $^{262}\mathrm{U}$, $^{299}\mathrm{Rf}$, $^{343}\mathrm{Og}$, yielding exact prompt neutrons $\nu_n \in [5, 15]$), three dynamical fission channels (SF, $(n,f)$, and $\beta$df with $Z_p = Z+1$ tagging!), exact neutron-economy coupling ($K_n = 10^{-3}$), and deterministic post-freeze-out SF/$\alpha$/$\beta^-$ decay to 1 Gyr (using Bethe–Weizsäcker $Z_\beta(A)$ and $^{232}\mathrm{Th}$/$^{235,238}\mathrm{U}$/$^{206\text{–}209}\mathrm{Pb,Bi}$).

Across all 23 runs: maximum dynamical baryon error `<= 1.11e-14`, final decayed baryon error `<= 1.11e-14`, and fission-kernel charge error `<= 7.11e-14` (`~Zp * eps_mach`).

### Canonical Trajectories: Tagged-Flow vs ON/OFF Comparison

| Trajectory ($Y_e$) | $\Phi_{Z\geq 104}^{\mathrm{dyn}}$ (ON) | $\Phi_{Z\geq 104}^{\mathrm{post}}$ (OFF) | $X_{\mathrm{tag}=2}^{\mathrm{final}}$ (ON) | $X_{\mathrm{tag}=2}^{\mathrm{final}}$ (OFF) | Doubling (ON/OFF) | $L^1$ ON$-$OFF | $L^1$ Bias (ON$-$OFF$-X_{\mathrm{tag}=2}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `cold_tidal` (`0.03`) | `3.536e-4` | `3.584e-4` | `0.18973` | `0.11723` | `5.322` / `5.012` | `0.10264` | `0.18570` |
| `mid_dynamical` (`0.07`) | `2.319e-4` | `2.341e-4` | `0.09450` | `0.07634` | `2.263` / `2.179` | `0.06778` | `0.09181` |
| `disk_wind` (`0.15`) | `7.090e-6` | `6.502e-6` | `0.00220` | `0.00201` | `1.057` / `1.056` | `0.00051` | `0.00223` |

In `cold_tidal`, ON/OFF subtraction differs dramatically from tagged flow: $\Delta X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{ON-OFF}} = +0.000377$ vs $X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{tag}=2} = +0.000621$ (`1.648x` ratio), and $\Delta X_{\mathrm{Eu\text{--}Pt}}^{\mathrm{ON-OFF}} = -0.01251$ (negative!) vs $X_{\mathrm{Eu\text{--}Pt}}^{\mathrm{tag}=2} = +0.09800$ (positive!). In `disk_wind`, even the sign of $\Delta X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{ON-OFF}} = -5.00\times 10^{-7}$ disagrees with $X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{tag}=2} = +2.06\times 10^{-7}$.

### Sensitivity Matrix (`cold_tidal`, 15 runs): Fragile vs Surviving Features

- **Fragile (do not survive nuclear-input variations):**
  - $X_{Z\geq 104}$ at freeze-out: `9.25e-64` to `1.47e-4` (`59` decades, `CV = 3.72`).
  - Integrated dynamical flux $\Phi_{Z\geq 104}$: `9.77e-8` to `3.50e-3` (`35,796x`, `CV = 1.53`).
  - Final $Z \geq 104$ recycled mass $X_{\mathrm{tag}=2}$: `5.63e-5` to `0.9592` (`17,034x`, `CV = 1.14`):
    - $\Delta B_f \in [-1.5, +1.5]\,\mathrm{MeV}$ drives a `710x` swing (`0.00107` $\to$ `0.76057`).
    - $P_{\beta df,\max} \in [0, 0.95]$ drives a `16,000x` suppression (`0.95921` $\to$ `0.00006`), quantifying the Mumpower+ 2018 (`arXiv:1802.04398v1`) $\beta$df wall.
  - `Ru-Rh-Pd-Ag / Eu-Pt` ratio ($Z=44\text{–}47 / 63\text{–}78$): `0.00220` to `0.02328` (`10.6x`, `CV = 0.59`), shifting `7.7x` between `symmetric` (`0.003`), `asymmetric_shell` (`0.008`), and `broad_super_asym` (`0.023`).
- **Robust (survive nuclear-input variations):**
  - `Actinide / Eu-Pt`: `CV = 0.181` (`1.83x` span across all 15 runs).
  - `Peak-2 / Peak-3` ($A=124\text{–}136 / 188\text{–}202$): `CV = 0.185` (`2.95x` span).
  - Number-doubling factor: `CV = 0.185` (`4.87`–`5.38`, `<10%` across all 14 neutron-exhausted runs; only `c_beta = 0.3` stalls at `1.58` with `Yn_freeze = 0.691`).
  - Lanthanide mass fraction $X_{\mathrm{La}}$ ($Z=57\text{–}71$): `CV = 0.188` (`0.260`–`0.301` across all 14 neutron-exhausted runs).
  - **Theorem 1 saturation confirmed inside the network:** multiplying $Z \geq 104$ fission rates by `1,000x` ($c_H \in \{0.1, 1, 10, 100\}$) shifts $X_{\mathrm{tag}=2}$ by `< 0.5%` (`0.19023` $\to$ `0.18929`).

---

## 5. Read-Only Legacy Archive Audit (2,048 Replicas)

Audited read-only via `src/audit_legacy.py` (compact path-free summary in `data/legacy_audit.json`):
- **4 shards $\times$ 512 replicas = 2,048 replicas** at `heavy_loss ∈ {0.5, 1.5, 4.5, 13.5}`.
- Zero mass-conservation violations (`max_mass_err = 1.94e-10`, consistent with 10-digit JSON formatting), zero $\Phi_H < F_{\geq 1}$ violations, zero upper-endpoint mismatches.
- **Empirical parent-depletion paradox across shards:** mean $\Phi_H$ rises `3.64x` (`0.130699` $\to$ `0.475138`, repeat ratio `1.00516` $\to$ `1.10202`) while mean $M_H(1)$ collapses **`19,083x`** (`0.171748` $\to$ `0.000009`).
- **Identified structural & numerical defects:**
  1. First-order diagonal operator-splitting error reaches `0.00977` abs / **`1.40%` relative** on `high_flux` across the 48-replica continuous-RK4 audit sample.
  2. RNG streams are **not paired** across the four `heavy_loss` shards (no common random numbers).
  3. Single-mass $1 \to 1$ return omits fragment doubling ($\nu_f=2$), prompt neutrons ($\bar{\nu}_n$), self-consistent $Y_n$ depletion, nuclide/element resolution, fragment yield kernels, and post-freeze-out decay.

---

## 6. Dynamic Primary-Source Audit (`checked_by_calculation` vs `manual_reading_only`)

Stored in `data/primary_audit.json` (zero hardcoded `verified`/`confirmed`/`passed`/`ok` keys; `11` calculated checks, **`2` programmatically flagged**, plus `10` manual reading entries covering 17 verified arXiv PDFs and 4 Crossref-verified DOIs):
- **Flagged `CALC-05` — Superheavy yield coverage gap in BSkG3 II:** `arXiv:2612.36875v1` (TDGCM `FELIX` post-neutron fission yields) covers $90 \leq Z \leq 110$, stopping short of Part I's $Z = 118$ (`arXiv:2611.34413v1`); only `7/21 = 0.3333` of its charge range covers $Z \geq 104$, leaving $Z = 111\text{–}118$ uncovered.
- **Flagged `CALC-06` — Catalogue staleness:** `arXiv:2612.36875v1` was submitted on **22 Dec 2026**, **`21` days after** PC-2007's card date (`checked: 2026-12-01`).
- Unflagged calculated checks verify: NuDat SF partition `57+50=107` GS + `6+23=29` isomers `= 136` (`2508.16240v1`), $\log_{10}(5.3\times 10^3) = 3.7243 < 4.0$ (`2508.16240v1`), `0.631` vs `0.63 MeV` rounding (`2611.34413v1` vs `2604.25418v1`), `39` element chains and `6600/3300 = 2.0` PES/nucleus (`2604.25418v1`), `12` even-even chains `104 <= Z <= 126` (`2603.10361v1`), `110 + 150 = 260` mass lower edge and `63..78` vs `64..78` `[Eu/Fe]` reference nuance (`2312.06844v1`), $\tau(^{254}\mathrm{Cf})/\tau(^{256}\mathrm{Cf}) = 7082.93\times$ (`1806.09724v1`), `A_L + A_H = 104 + 170 = 274` distinct from $Z \geq 104$ (`2612.36875v1`), and $k_{\max}(0.01)/k_{\max}(0.05) = 3.5649 \approx 3.56\times$.

---

## 7. Honest Limitations

This submission is strictly a **partial result**. It does not compute a full 8,000-nuclide microscopic SkyNet/PRISM/WinNet network coupled to 3D GR$\nu$RMHD BNSM trajectories, nor does it resolve experimental dripline fission barriers or yields above $Z = 104$. All numbers from Section 4 belong to a transparent, explicitly parameterized benchmark model designed to isolate exact structural mechanisms (tagged flow vs ON/OFF bias, neutron-budget ceiling, barrier-wall and $\beta$df walls, and yield-kernel degeneracy) that govern any full-scale network.
