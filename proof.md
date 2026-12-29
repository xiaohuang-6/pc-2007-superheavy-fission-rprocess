# PC-2007 — Analytical Tagged-Flow Theory, Reduced Charge-Resolved $r$-Process Network, Legacy Archive Audit, and Dec 2026 Primary-Source Audit

**Problem:** [PC-2007 (`PC-002007`) — Impact of superheavy nuclei and fission recycling on astrophysical $r$-process nucleosynthesis](https://openrsi.foundation/openrsi-physics/commons/p/PC-002007/)  
**Scope:** **Partial result.** Full calibrated predictions of final isotope yields and elemental abundances across realistic binary neutron-star merger (BNSM) hydrodynamic trajectories require microscopic dripline nuclear masses, fission barriers, fragment yields, and $\beta$-decay/$\beta$df rates beyond current laboratory measurements (as restated in `arXiv:2510.21102v1`, Sec. 2.2 and Sec. 7.3, and highlighted by the Nov–Dec 2026 BSkG3 I/II releases `arXiv:2611.34413v1` and `arXiv:2612.36875v1`). Crucially, all quantitative $Z \geq 104$ flux values, the $Z_p = 111\text{–}112$ upper-boundary bound, and the fragile-vs-surviving robustness ranking in Section 4 apply **strictly to the FRDM/FRLDM-based mass, barrier, and yield inputs** used here, **not** to current public rates in general — Holmbeck et al. (2023, *ApJL* 951, L13, `doi:10.3847/2041-8213/acd9cb`, `arXiv:2304.02125v2`) show that under identical astrophysical conditions, $Z \geq 104$ mass fractions can differ by **over three orders of magnitude** across mass/barrier models (`FRDM2012+FRLDM2015`: $X_{Z\geq 104}=1.6\times 10^{-5}$ at $7.5\,\mathrm{h}$ vs `HFB` version 27 + HFB barriers: $3.0\times 10^{-2}$). Note that upheld challenge `#4956` corrected the statement threshold notation to $Z \geq 104$.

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

## 4. Published-Input Nuclide-Resolved Tagged-Flow Network (`Z = 15\text{–}112`, 21 Runs; FRDM/FRLDM Scope)

Addressing revision-1 Point 2 and revision-2 Points 1–3, we run an independent, zero-dependency ISO C++17 nuclide-resolved $(Z, A)$ tagged-flow $r$-process reaction network (`src/nuclide_rprocess_solver.cpp` → `data/nuclide_results.json`, compiled cleanly under `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`) driven entirely by cited, published nuclear-physics inputs (staged in `data/nuclear_inputs/`, BSD-3-Clause / open academic attribution, zero hand-set surrogates) and four published binary neutron-star merger (BNSM) ejecta trajectories. **Nuclear-model scope:** all $Z \geq 104$ flux values, the $Z = 111\text{–}112$ limit, and the robustness ranking in this section apply **strictly to FRDM/FRLDM-based mass, barrier, and yield inputs**, not to current public rates in general. On the same Rosswog dynamical ejecta trajectory, Holmbeck et al. (2023, *ApJL* 951, L13, `doi:10.3847/2041-8213/acd9cb`, `arXiv:2304.02125v2`) find: *"Under the same astrophysical conditions, there can be over three orders of magnitude difference in the mass fractions of superheavy elements that are synthesized, arising solely from what nuclear models are adopted"* (`FRDM2012+FRLDM2015`: $X_{Z\geq 104}=1.6\times 10^{-5}$ at $7.5\,\mathrm{h}$, intermediate `DZ+KTUY` reaching $Z=108$, vs `HFB` version 27 + HFB barriers of Goriely et al. 2007: $3.0\times 10^{-2}$). We do not claim generalization beyond the FRDM/FRLDM model family without independent non-FRDM mass/barrier/rate runs.

- **Species, masses, spins & partition functions:** `winvne_v2.0.dat` (`n`, `p`, `he4` + `15 <= Z <= 112`, **7,613 species**; Cyburt et al. 2010, *ApJS* 189, 240, `doi:10.1088/0067-0049/189/1/240`; `FRDM`/`AME11`). Exact Saha NSE initializes at $T_9 \approx 5\,\mathrm{GK}$.
- **$(n,\gamma)$, $(\gamma,n)$, $\alpha$, experimental $\beta^-$ (all $0n/1n/2n$ branches), and reverse detailed balance:** JINA `Reaclib_18_9_20` (**7,160** $(n,\gamma)$, **7,160** $(\gamma,n)$, **5,464** $\alpha$ [`4,882` theoretical $(\gamma,\alpha)$ + `582` experimental ground-state $\alpha$], and **ALL** experimental `wc12w`/`wc17w`/`wc07w` $\beta^-$ branches excluding `mo03w` so theoretical weak tables swap cleanly: **`952` `bm` ($0n$) + `174` `b1n` ($1n$) + `2` `b2n` ($2n$, $^{98,100}\mathrm{Rb}$)**; Cyburt et al. 2010). Restoring the $\beta$-delayed-neutron branches fixes total experimental half-lives (e.g., $^{133}\mathrm{In}$: `0.1650 s` vs `1.10 s` in rev 1; $^{85}\mathrm{As}$: `2.0200 s` vs `4.98 s` in rev 1; $^{132}\mathrm{Cd}$: `0.0970 s`; $^{134}\mathrm{Sn}$: `1.0500 s`). Every REACLIB reverse rate (`is_rev == 'v'`: all `7,160` $(\gamma,n)$ and all `4,882` theoretical $(\gamma,\alpha)$ fits, matching WinNet `jacobian_class.f90`) is multiplied by the exact detailed-balance partition-function ratio $G_{\mathrm{prod}}(T_9)/G_{\mathrm{react}}(T_9)$ ($G_n G_d / G_p$ for $(\gamma,n)$, $G_{^4\mathrm{He}} G_d / G_p$ for $(\gamma,\alpha)$).
- **Theoretical $\beta$-decay ($T_{1/2}, P_{0n}\text{–}P_{10n}$):** Möller et al. (2019), *ADNDT* 125, 1 (`doi:10.1016/j.adt.2018.03.003`, baseline) and Marketin, Huther & Martínez-Pinedo (2016), *Phys. Rev. C* 93, 025805 (`doi:10.1103/PhysRevC.93.025805`, sensitivity).
- **$\alpha$-decay:** Dong & Ren (2005), *Eur. Phys. J. A* 26, 69 Viola–Seaborg parameterization (filling unmeasured heavy/superheavy nuclides, $Z = 51\text{–}112$).
- **Fission channels:** $(n,f)$ from Panov et al. (2010), *A&A* 513, A61 (`doi:10.1051/0004-6361/200911967`, **3,230** entries, $Z = 84\text{–}111$); SF from Khuyagbaatar (2020), *Nucl. Phys. A* 1002, 121958 + FRLDM(2015) barriers of Möller et al. (2015), *Phys. Rev. C* 91, 024310 (**1,103** entries, $Z = 90\text{–}112$; matches experimental $^{238}\mathrm{U}$, $^{240}\mathrm{Pu}$, $^{252,254,256}\mathrm{Cf}$, $^{256}\mathrm{Rf}$, $^{260}\mathrm{Sg}$ SF half-lives to `0.96–1.05x`); $\beta$df from Mumpower, Kawano & Sprouse (2022), *Phys. Rev. C* 106, 065805 (`mp22`, baseline, $Z = 89\text{–}112$) and Panov et al. (2005), *Nucl. Phys. A* 747, 633 (`pa05`, $Z = 90\text{–}100$, zero $Z_p \geq 104$ $\beta$df).
- **Fragment yields:** Mumpower et al. (2020) `FISS_Mumpower` FRLDM primary yields (*Phys. Rev. C* 101, 054607, `doi:10.1103/PhysRevC.101.054607`, **2,472** parents in $84 \leq Z_p \leq 112$, $Y \geq 10^{-4}$ retaining $\geq 99.46\%$ yield), compared against analytic Kodama & Takahashi (1975), *Nucl. Phys. A* 239, 489, and a symmetric Gaussian control.
- **Published BNSM trajectories** (extended with Korobkin et al. 2012 homologous expansion $\rho \propto t^{-3}$ to $1\,\mathrm{Gyr} = 3.1536\times 10^{16}\,\mathrm{s}$, plus Freiburghaus et al. 1999 nuclear self-heating with exact `winvne` mass excesses and $f_{\mathrm{heat}} = 0.60$, plus an unheated control `rosswog2012_no_heat`):
  - `rosswog2012`: Korobkin et al. (2012), *MNRAS* 426, 1940 / Rosswog et al. (2013) / Piran et al. (2013) (`nsm_representative.dat`, $Y_e = 0.03488$).
  - `wu2016_0052` & `wu2016_0092`: Wu et al. (2016), *MNRAS* 463, 2323 (`trajectory_0052.dat`, $Y_e = 0.2060$ at $T_9 \approx 5.58$; `trajectory_0092.dat`, $Y_e = 0.2324$ at $T_9 \approx 6.07$).
  - `bovard2017_492`: Bovard et al. (2017), *Phys. Rev. D* 96, 124005 (`tracer_492.dat`, $Y_e = 0.2112$ at $T_9 \approx 5.04$).

**Numerical method & conservation.** Implicit Euler with exact per-$Z$ tridiagonal Thomas solves inside subtraction-free Block-Jacobi sweeps with flow-weighted convergence $A \max(1, h \lambda_{\mathrm{tot}}) |\Delta Y| < 10^{-12}$ (resolving short-lived secular-equilibrium daughters such as $^{214}\mathrm{Po}$ at $t = 1\,\mathrm{Gyr}$) and a globally convergent monotone 1D root find on $Y_n \in [0, 1]$. Across all 21 revision-2 runs: `max_baryon_err <= 5.74e-9`, `max_tag_sum_err <= 2.50e-10`, and `min_Y = 0` (exact non-negativity). Deterministic replay of `rosswog2012_base` matches bit-for-bit (`RUN0_REPLAY_EXACT_MATCH=YES`).

**True no-superheavy-fission `OFF` control.** In every `shn_off` run, ALL $Z_p \geq 104$ fission channels (SF, $(n,f)$, and $\beta$df with compound $Z_p = Z + 1 \geq 104$, with the full $\beta^-$ rate routed to surviving daughters) are disabled across the entire evolution $[t_{\mathrm{start}},\,1\,\mathrm{Gyr}]$ — zero post-freeze-out forced fission. All 4 `shn_off` runs certify `phi_high_total = 0.0` and `X_tag2_final = 0.0` identically.

### Published-Input Trajectories: Tagged-Flow vs True-OFF (`1 Gyr`, FRDM/FRLDM Baseline, Rev 2)

| Trajectory ($Y_e$) | $\Phi_{Z\leq 103}$ | $\Phi_{Z\geq 104}$ (ON / OFF) | $X_{\mathrm{tag}=2}$ (ON / OFF) | $L^1$ ON$-$OFF | $L^1$ Bias | $\Delta X_{\mathrm{Eu\text{--}Pt}}^{\mathrm{ON-OFF}}$ (`tag2`) | $\Delta X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{ON-OFF}}$ (`tag2`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `rosswog2012` (`0.0349`) | `5.225e-3` | `4.092e-10` / `0` | `1.130e-7` / `0` | `1.712e-8` | `1.106e-7` | `+4.348e-9` (`+4.057e-8`) | **`-1.315e-9`** (`+7.647e-9`) |
| `bovard2017_492` (`0.2112`) | `3.448e-6` | `2.945e-13` / `0` | `8.132e-11` / `0` | `1.098e-11` | `7.958e-11` | `+2.918e-12` (`+2.949e-11`) | **`-1.124e-12`** (`+5.545e-12`) |
| `wu2016_0052` (`0.2060`) | `1.909e-8` | `0` / `0` | `0` / `0` | `0` | `0` | `0` (`0`) | `0` (`0`) |
| `wu2016_0092` (`0.2324`) | `2.805e-11` | `1.60e-293` / `0` | `0` / `0` | `0` | `0` | `0` (`0`) | `0` (`0`) |

Key findings from the revision-2 FRDM/FRLDM-input network (relative to revision 1 before restoring `174 b1n + 2 b2n` branches and reverse-rate PF ratios, where `rosswog2012` gave `phi_H = 6.213e-10`, `A=188–202 = 0.3586`, and `bovard2017_492` gave `1.819e-12`):
1. **Solar-like $r$-process peaks in `rosswog2012_base`:** `A=196` (`0.0745`), `A=195` (`0.0706`), `A=197` (`0.0538`), `A=194` (`0.0504`), `A=135` (`0.0489`), `A=130` (`0.0297`), `A=232` (`0.0207`), `A=209` (`0.0186`); total $A=124\text{–}136$ (`0.2272`), $A=188\text{–}202$ (`0.3427`, `-4.43%` vs rev 1), $X_{\mathrm{La}} = 0.1911$, $X_{\mathrm{Eu\text{--}Pt}} = 0.4454$, $X_{\mathrm{act}} = 0.0374$, and `doubling_1s = 4.437x`.
2. **Sub-$Z=104$ fission wall suppresses $Z \geq 104$ by $\sim 10^6\times$ relative to the naive surrogate (FRDM/FRLDM only):** `flux_by_Zp` peaks at $Z_p = 94$ (`3.606e-3`, `69.0%` of total $Z_p \leq 103$ fission), drops to `3.843e-6` at $Z_p = 100$ and `4.093e-8` at $Z_p = 103$, then hits `4.092e-10` at $Z_p = 104$ (`99.9923%` occurring late at $t > 10\,\mathrm{s}$ via SF `2.872e-10` + $\beta$df `1.220e-10`, with $(n,f)$ `1.730e-14`), `4.337e-14` at $Z_p = 105$, `3.278e-20` at $Z_p = 106$, and `0` at $Z_p = 109\text{–}112$.
3. **Quantified $Z = 111\text{–}112$ input-gap exposure (FRDM/FRLDM inputs only):** Across all 21 runs, maximum combined flux in $Z_p = 111\text{–}112$ is **`3.243e-14`** (attained only in `rosswog2012_nf_x0p01`: `1.008e-14` at $Z_p=111$, `2.235e-14` at $Z_p=112$; `1.262e-20` unheated; `1.714e-24` in `Marketin 2016`; `0` in baseline), showing that *for these FRDM/FRLDM-based mass and barrier inputs* the `BSkG3 II` ($Z \leq 110$) and `WinNet` ($Z \leq 111\text{–}112$) upper-charge boundaries carry negligible integrated fission flow. This bound does **not** apply to higher-barrier models such as HFB (`arXiv:2304.02125v2`).
4. **Genuine ON/OFF vs tagged-flow discrepancy in `Ru-Rh-Pd-Ag`:** Because surviving $Z \geq 104$ nuclei in true-OFF $\alpha$-decay down into $Z \leq 103$ where lower-$Z$ fission remains active with slightly higher `Ru-Rh-Pd-Ag` yield than $Z=104$, $\Delta X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{ON-OFF}}$ is negative (`-1.315e-9` in `rosswog2012`, `-1.124e-12` in `bovard2017_492`) while $X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{tag}=2}$ is positive (`+7.647e-9`, `+5.545e-12`); meanwhile $L^1$ bias is `97.9%` of $X_{\mathrm{tag}=2}$ in both trajectories (`1.106e-7` vs `1.130e-7`; `7.958e-11` vs `8.132e-11`).
5. **Theorem 1 saturation confirmed to `3.2e-7%`:** Scaling all $Z_p \geq 104$ fission rates by `1,000x` (`cH ∈ {0.1, 1, 10, 100}`) leaves `phi_high_total = 4.0921362229e-10` $\to$ `4.0921362097e-10` (`rel_spread = 3.21e-9`) and `X_tag2_final = 1.129535e-7` invariant (while internal channel branching shifts $\beta$df from `2.55e-11` to `2.27e-10` and SF from `3.84e-10` to `1.82e-10`).

### Revised Fragile vs Surviving Features (`rosswog2012`, 14 FRDM/FRLDM-Based ON Runs, Rev 2)

*(Applies strictly to FRDM/FRLDM-based mass/barrier variations around the baseline; independent mass/barrier models can shift $Z \geq 104$ production by $>10^3\times$, `arXiv:2304.02125v2`.)*

| Observable | Min | Max | Max/Min | CV | Status |
|---|---:|---:|---:|---:|---|
| `max_X_Zge104` | `3.47e-19` | `1.66e-7` | `4.79e11x` | `2.442` | Fragile |
| `X_tag2_final` | `4.77e-15` | `3.86e-5` | `8.09e9x` | `2.954` | Fragile |
| `phi_high_total` | `1.75e-17` | `1.40e-7` | `7.98e9x` | `2.953` | Fragile |
| `Ru-Rh-Pd-Ag / Eu-Pt` | `1.10e-4` | `0.1011` | `917x` | `0.429` | Fragile (`FRLDM2020`: `0.0754` vs `KT75`: `0.0199` vs `Sym`: `0.0001`) |
| `Actinide / Eu-Pt` | `0.0217` | `0.1132` | `5.22x` | `0.271` | **Downgraded** to moderate sensitivity (vs `1.83x` in surrogate!) |
| `X_La_total` ($Z=57\text{–}71$) | `0.0813` | `0.2326` | `2.86x` | `0.183` | Moderate (drops `2.4x` under symmetric yields) |
| `Peak-2 / Peak-3` | `0.534` | `1.065` | `2.00x` | `0.200` | Moderate |
| **`X_EuPt_total`** ($Z=63\text{–}78$) | `0.327` | `0.532` | **`1.63x`** | **`0.104`** | **Surviving** |
| **`doubling_1s`** | `4.270` | `5.725` | **`1.34x`** | **`0.076`** | **Surviving** |
| **`phi_low_total`** ($Z_p \leq 103$) | `5.021e-3` | `5.392e-3` | **`1.07x`** | **`0.014`** | **Surviving** |

Individual input-model swaps vs `rosswog2012_base` (`phi_H = 4.092e-10`): `nf_x0p01` (`+341x`, `1.396e-7`), `nf_x100` (`2.34e7x` lower, `1.750e-17`), `sf_x0p01` (`+33.0x`, `1.350e-8`), `sf_x100` (`476x` lower, `8.595e-13`), `bdf_off` (`+32.0x`, `1.309e-8`), `bdf_pa05` (`31,300x` lower, `1.306e-14`), `Marketin 2016` (`46,400x` lower, `8.825e-15`), `no_heat` (`+2.05x`, `8.396e-10`), `KT75` (`0.79x`, `3.240e-10`), `Symmetric` (`0.16x`, `6.473e-11`).

---

## 4b. Synthetic Control Benchmark (`src/rprocess_fission_solver.cpp`, Point-1 Bug Fix Verified)

We retain the original reduced charge-resolved benchmark ($Z = 26\text{–}118$, 23 runs) strictly as a **synthetic control benchmark** isolating Theorems 1–3, **with the revision-1 Point-1 bug fixed**: `shn_off` now disables post-freeze-out $Z \geq 104$ SF (`f_sf = cfg.shn_fiss_enabled ? 1.0 : 0.0`, asserting `phi_high_total = phi_high_post_sf = X_tag2_final = 0.0` identically across all 3 `shn_off` runs; surviving $Z \geq 104$ nuclei follow the alpha-decay chain instead).

Across all 23 runs: maximum dynamical baryon error `<= 1.11e-14`, final decayed baryon error `<= 1.11e-14`, and fission-kernel charge error `<= 7.11e-14`.

### Synthetic Control Benchmark: Corrected Tagged-Flow vs True-OFF

| Trajectory ($Y_e$) | $\Phi_{Z\geq 104}$ (ON / OFF) | $\Phi_{Z\geq 104}^{\mathrm{post}}$ (OFF) | $X_{\mathrm{tag}=2}^{\mathrm{final}}$ (ON / OFF) | Doubling (ON / OFF) | $L^1$ ON$-$OFF | $L^1$ Bias | $\Delta X_{\mathrm{Eu\text{--}Pt}}^{\mathrm{ON-OFF}}$ (`tag2`) | $\Delta X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{ON-OFF}}$ (`tag2`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `cold_tidal` (`0.03`) | `3.536e-4` / `0` | `0` | `0.18973` / `0` | `5.322` / `5.012` | `0.18690` | `0.15251` | **`+0.06491`** (`+0.09800`) | `+0.000378` (`+0.000621`) |
| `mid_dynamical` (`0.07`) | `2.319e-4` / `0` | `0` | `0.09450` / `0` | `2.263` / `2.179` | `0.12086` | `0.07030` | `+0.04599` (`+0.05065`) | `+0.000182` (`+0.000287`) |
| `disk_wind` (`0.15`) | `7.090e-6` / `0` | `0` | `0.00220` / `0` | `1.057` / `1.056` | `0.00353` | `0.00170` | `+0.00125` (`+0.00128`) | `-3.54e-7` (`+2.06e-7`) |

**Correction / retraction of prior claim:** Fixing the leaked post-freeze-out $Z \geq 104$ SF in `shn_off` reproduces the reviewer's check exactly: `cold_tidal` $\Delta X_{\mathrm{Eu\text{--}Pt}}^{\mathrm{ON-OFF}}$ shifts from the erroneous `-0.01251` to **`+0.06491`** (tagged: `+0.09800`, ratio `1.51x`). We **retract** the prior Eu–Pt sign-flip claim in the synthetic benchmark; the remaining ON/OFF discrepancy (`L1_bias = 0.15251` in `cold_tidal`, `1.643x` ratio on `Ru-Rh-Pd-Ag`, and sign disagreement on `disk_wind` `Ru-Rh-Pd-Ag`: `-3.54e-7` vs `+2.06e-7`) reflects genuine neutron-economy feedback and alpha-decay redistribution.

### Synthetic Control Sensitivity (`cold_tidal`, 15 ON runs)

Unchanged from the initial submission (only `shn_off` was modified): `X_Zge104_freeze` (`59` decades, `CV=3.72`), `phi_high_total` (`35,796x`, `CV=1.53`), `X_tag2_final` (`17,034x`, `CV=1.14`: `710x` across $\Delta B_f \in [-1.5, +1.5]\,\mathrm{MeV}$ and `16,000x` across $P_{\beta df,\max} \in [0, 0.95]$), `Ru-Rh-Pd-Ag / Eu-Pt` (`10.6x`, `CV=0.59`), `Actinide / Eu-Pt` (`CV=0.181`, `1.83x`), `Peak-2 / Peak-3` (`CV=0.185`, `2.95x`), `doubling_factor` (`CV=0.185`), `X_La_total` (`CV=0.188`), and `cH` saturation (`0.19023` $\to$ `0.18929`). Contrast with Section 4 above shows why published inputs are essential: `Actinide / Eu-Pt` is substantially more sensitive (`4.70x`) and `phi_H` drops by $\sim 10^6\times$ under realistic $Z \leq 103$ $(n,f)$/$\beta$df/SF barriers.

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

Stored in `data/primary_audit.json` (zero hardcoded `verified`/`confirmed`/`passed`/`ok` keys; `18` calculated checks, **`4` programmatically flagged**, plus `17` manual reading entries covering 18 verified arXiv PDFs, 5 Crossref-verified DOIs, and all staged WinNet/FRLDM2015 nuclear-input and BNSM-trajectory references):
- **Flagged `CALC-05` — Superheavy yield coverage gap in BSkG3 II:** `arXiv:2612.36875v1` (TDGCM `FELIX` post-neutron fission yields) covers $90 \leq Z \leq 110$, stopping short of Part I's $Z = 118$ (`arXiv:2611.34413v1`); only `7/21 = 0.3333` of its charge range covers $Z \geq 104$, leaving $Z = 111\text{–}118$ uncovered.
- **Flagged `CALC-06` — Catalogue staleness:** `arXiv:2612.36875v1` was submitted on **22 Dec 2026**, **`21` days after** PC-2007's card date (`checked: 2026-12-01`).
- **Flagged `CALC-14` — Public library upper-$Z$ boundary:** `winvne_v2.0.dat` stops at $Z = 112$ (Panov 2010 and Möller 2019 at $Z = 111$; Marketin 2016 at $Z = 110$), leaving $Z = 113\text{–}118$ absent from standard public rate libraries (though Section 4 measures $Z_p = 111\text{–}112$ flux $\leq 3.24\times 10^{-14}$ under FRDM/FRLDM-based inputs).
- **Flagged `CALC-15` — `pa05` $\beta$df upper-$Z$ boundary:** Panov et al. (2005) `fiss_bdf_pa05.tsv` stops at $Z = 100$ (zero $Z_p \geq 104$ $\beta$df entries vs 387 in `mp22`).
- Unflagged calculated checks include revision-2 dynamic REACLIB checks **`CALC-16`** ($T_{1/2}(^{133}\mathrm{In}) = 0.1650\,\mathrm{s}$ vs `0.165 s`), **`CALC-17`** ($T_{1/2}(^{85}\mathrm{As}) = 2.0200\,\mathrm{s}$ vs `2.020 s`), and **`CALC-18`** (`174` unique `b1n` parents + `2` `b2n` entries), alongside NuDat SF partition `57+50=107` GS + `6+23=29` isomers `= 136` (`2508.16240v1`), $\log_{10}(5.3\times 10^3) = 3.7243 < 4.0$ (`2508.16240v1`), `0.631` vs `0.63 MeV` rounding (`2611.34413v1` vs `2604.25418v1`), `39` element chains and `6600/3300 = 2.0` PES/nucleus (`2604.25418v1`), `12` even-even chains `104 <= Z <= 126` (`2603.10361v1`), `110 + 150 = 260` mass lower edge and `63..78` vs `64..78` `[Eu/Fe]` reference nuance (`2312.06844v1`), $\tau(^{254}\mathrm{Cf})/\tau(^{256}\mathrm{Cf}) = 7082.93\times$ (`1806.09724v1`), `A_L + A_H = 104 + 170 = 274` distinct from $Z \geq 104$ (`2612.36875v1`), $k_{\max}(0.01)/k_{\max}(0.05) = 3.5649 \approx 3.56\times$, `Khuyagbaatar (2020)` $^{254}\mathrm{Cf}$ SF half-life ratio `1.002x` vs `60.5 d`, and `Mumpower et al. (2022)` $P_{\beta df}(^{299}\mathrm{Lr}) = 0.982$ ($Z_p = 104$). New manual entry **`MAN-17`** records Holmbeck et al. (2023), *ApJL* 951, L13 (`arXiv:2304.02125v2`, `doi:10.3847/2041-8213/acd9cb`).

---

## 7. Honest Limitations

This submission is strictly a **partial result**. While Section 4 evaluates a **7,613-nuclide** ($Z = 15\text{–}112$) single-zone tagged-flow network using published nuclear-data tables (REACLIB with all `wc12w`/`wc17w`/`wc07w` $0n/1n/2n$ $\beta^-$ branches and exact reverse-rate partition-function ratios, Möller 2019, Marketin 2016, Panov 2005/2010, Khuyagbaatar 2020 + FRLDM2015, Mumpower 2020/2022, Kodama–Takahashi 1975, Dong–Ren 2005) and four published BNSM ejecta trajectories (Korobkin/Rosswog 2012, Wu 2016, Bovard 2017), **all $Z \geq 104$ fluxes, the $Z = 111\text{–}112$ limit, and the robustness ranking apply strictly to FRDM/FRLDM-based mass, barrier, and yield inputs**, not to current public rates in general. As Holmbeck et al. (2023, *ApJL* 951, L13, `doi:10.3847/2041-8213/acd9cb`, `arXiv:2304.02125v2`) demonstrate, switching mass and barrier models (`FRDM2012+FRLDM2015` vs `DZ+KTUY` vs `HFB` version 27 + HFB barriers) under identical astrophysical conditions shifts $Z \geq 104$ mass fractions by **over three orders of magnitude** (`1.6e-5` to `3.0e-2` at $7.5\,\mathrm{h}$). In addition, the network uses a simplified single-zone EOS/self-heating model (without full neutrino-transport weak evolution after $T_9 = 5\,\mathrm{GK}$, screening, or 3D multi-tracer mass weighting) and stops at public table limit $Z = 112$. Section 4b is retained explicitly as a synthetic control benchmark with the Point-1 OFF-control bug corrected. Full resolution of PC-2007 still requires independent non-FRDM mass/barrier/yield ensembles coupled to dripline-accurate rates and full multi-tracer GR$\nu$RMHD merger simulations.
