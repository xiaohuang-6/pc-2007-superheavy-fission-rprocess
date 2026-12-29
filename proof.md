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

## 4. Published-Input Nuclide-Resolved Tagged-Flow Network (`Z = 15\text{–}112`, 21 Runs)

Addressing revision-1 Point 2 directly, we added an independent, zero-dependency ISO C++17 nuclide-resolved $(Z, A)$ tagged-flow $r$-process reaction network (`src/nuclide_rprocess_solver.cpp` → `data/nuclide_results.json`, compiled cleanly under `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`) driven entirely by cited, published nuclear-physics inputs (staged in `data/nuclear_inputs/`, BSD-3-Clause / open academic attribution, zero hand-set surrogates) and four published binary neutron-star merger (BNSM) ejecta trajectories:

- **Species, masses, spins & partition functions:** `winvne_v2.0.dat` (`n`, `p`, `he4` + `15 <= Z <= 112`, **7,613 species**; Cyburt et al. 2010, *ApJS* 189, 240, `doi:10.1088/0067-0049/189/1/240`; `FRDM`/`AME11`). Exact Saha NSE initializes at $T_9 \approx 5\,\mathrm{GK}$.
- **$(n,\gamma)$, $(\gamma,n)$, experimental $\alpha$ & $\beta^-$:** JINA `Reaclib_18_9_20` (**7,160** $(n,\gamma)$, **7,160** $(\gamma,n)$, **5,464** $\alpha$, **952** experimental `wc12w`/`wc17w`/`wc07w` $\beta^-$ excluding `mo03w` so theoretical weak tables swap cleanly; Cyburt et al. 2010).
- **Theoretical $\beta$-decay ($T_{1/2}, P_{0n}\text{–}P_{10n}$):** Möller et al. (2019), *ADNDT* 125, 1 (`doi:10.1016/j.adt.2018.03.003`, baseline) and Marketin, Huther & Martínez-Pinedo (2016), *Phys. Rev. C* 93, 025805 (`doi:10.1103/PhysRevC.93.025805`, sensitivity).
- **$\alpha$-decay:** Dong & Ren (2005), *Eur. Phys. J. A* 26, 69 Viola–Seaborg parameterization (filling unmeasured heavy/superheavy nuclides, $Z = 51\text{–}112$).
- **Fission channels:** $(n,f)$ from Panov et al. (2010), *A&A* 513, A61 (`doi:10.1051/0004-6361/200911967`, **3,230** entries, $Z = 84\text{–}111$); SF from Khuyagbaatar (2020), *Nucl. Phys. A* 1002, 121958 + FRLDM(2015) barriers of Möller et al. (2015), *Phys. Rev. C* 91, 024310 (**1,103** entries, $Z = 90\text{–}112$; matches experimental $^{238}\mathrm{U}$, $^{240}\mathrm{Pu}$, $^{252,254,256}\mathrm{Cf}$, $^{256}\mathrm{Rf}$, $^{260}\mathrm{Sg}$ SF half-lives to `0.96–1.05x`); $\beta$df from Mumpower, Kawano & Sprouse (2022), *Phys. Rev. C* 106, 065805 (`mp22`, baseline, $Z = 89\text{–}112$) and Panov et al. (2005), *Nucl. Phys. A* 747, 633 (`pa05`, $Z = 90\text{–}100$, zero $Z_p \geq 104$ $\beta$df).
- **Fragment yields:** Mumpower et al. (2020) `FISS_Mumpower` FRLDM primary yields (*Phys. Rev. C* 101, 054607, `doi:10.1103/PhysRevC.101.054607`, **2,472** parents in $84 \leq Z_p \leq 112$, $Y \geq 10^{-4}$ retaining $\geq 99.46\%$ yield), compared against analytic Kodama & Takahashi (1975), *Nucl. Phys. A* 239, 489, and a symmetric Gaussian control.
- **Published BNSM trajectories** (extended with Korobkin et al. 2012 homologous expansion $\rho \propto t^{-3}$ to $1\,\mathrm{Gyr} = 3.1536\times 10^{16}\,\mathrm{s}$, plus Freiburghaus et al. 1999 nuclear self-heating with exact `winvne` mass excesses and $f_{\mathrm{heat}} = 0.60$, plus an unheated control `rosswog2012_no_heat`):
  - `rosswog2012`: Korobkin et al. (2012), *MNRAS* 426, 1940 / Rosswog et al. (2013) / Piran et al. (2013) (`nsm_representative.dat`, $Y_e = 0.03488$).
  - `wu2016_0052` & `wu2016_0092`: Wu et al. (2016), *MNRAS* 463, 2323 (`trajectory_0052.dat`, $Y_e = 0.2060$ at $T_9 \approx 5.58$; `trajectory_0092.dat`, $Y_e = 0.2324$ at $T_9 \approx 6.07$).
  - `bovard2017_492`: Bovard et al. (2017), *Phys. Rev. D* 96, 124005 (`tracer_492.dat`, $Y_e = 0.2112$ at $T_9 \approx 5.04$).

**Numerical method & conservation.** Implicit Euler with exact per-$Z$ tridiagonal Thomas solves inside subtraction-free Block-Jacobi sweeps with flow-weighted convergence $A \max(1, h \lambda_{\mathrm{tot}}) |\Delta Y| < 10^{-12}$ (resolving short-lived secular-equilibrium daughters such as $^{214}\mathrm{Po}$ at $t = 1\,\mathrm{Gyr}$) and a globally convergent monotone 1D root find on $Y_n \in [0, 1]$. Across all 21 runs: `max_baryon_err <= 6.05e-9`, `max_tag_sum_err <= 2.63e-10`, and `min_Y = 0` (exact non-negativity). Deterministic replay of `rosswog2012_base` matches bit-for-bit (`RUN0_REPLAY_EXACT_MATCH=YES`).

**True no-superheavy-fission `OFF` control.** In every `shn_off` run, ALL $Z_p \geq 104$ fission channels (SF, $(n,f)$, and $\beta$df with compound $Z_p = Z + 1 \geq 104$, with the full $\beta^-$ rate routed to surviving daughters) are disabled across the entire evolution $[t_{\mathrm{start}},\,1\,\mathrm{Gyr}]$ — zero post-freeze-out forced fission. All 4 `shn_off` runs certify `phi_high_total = 0.0` and `X_tag2_final = 0.0` identically.

### Published-Input Trajectories: Tagged-Flow vs True-OFF (`1 Gyr`)

| Trajectory ($Y_e$) | $\Phi_{Z\leq 103}$ | $\Phi_{Z\geq 104}$ (ON / OFF) | $X_{\mathrm{tag}=2}$ (ON / OFF) | $L^1$ ON$-$OFF | $L^1$ Bias | $\Delta X_{\mathrm{Eu\text{--}Pt}}^{\mathrm{ON-OFF}}$ (`tag2`) | $\Delta X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{ON-OFF}}$ (`tag2`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `rosswog2012` (`0.0349`) | `5.192e-3` | `6.213e-10` / `0` | `1.716e-7` / `0` | `2.369e-8` | `1.677e-7` | `+6.096e-9` (`+6.169e-8`) | **`-2.234e-9`** (`+1.159e-8`) |
| `bovard2017_492` (`0.2112`) | `3.146e-6` | `1.819e-12` / `0` | `5.027e-10` / `0` | `6.773e-11` | `4.916e-10` | `+1.872e-11` (`+1.830e-10`) | **`-6.858e-12`** (`+3.427e-11`) |
| `wu2016_0052` (`0.2060`) | `3.468e-8` | `0` / `0` | `0` / `0` | `0` | `0` | `0` (`0`) | `0` (`0`) |
| `wu2016_0092` (`0.2324`) | `2.956e-11` | `1.60e-293` / `0` | `0` / `0` | `0` | `0` | `0` (`0`) | `0` (`0`) |

Key findings from the published-input network:
1. **Solar-like $r$-process peaks in `rosswog2012_base`:** `A=196` (`0.0785`), `A=195` (`0.0729`), `A=197` (`0.0606`), `A=194` (`0.0511`), `A=135` (`0.0474`), `A=130` (`0.0296`), `A=232` (`0.0198`), `A=209` (`0.0171`); total $A=124\text{–}136$ (`0.2146`), $A=188\text{–}202$ (`0.3586`), $X_{\mathrm{La}} = 0.1957$, $X_{\mathrm{Eu\text{--}Pt}} = 0.4501$, $X_{\mathrm{act}} = 0.0377$, and `doubling_1s = 4.260x`.
2. **Sub-$Z=104$ fission wall suppresses $Z \geq 104$ by $\sim 10^6\times$ relative to the naive surrogate:** `flux_by_Zp` peaks at $Z_p = 94$ (`3.60e-3`, `69.3%` of total fission), drops to `4.92e-6` at $Z_p = 100$ and `5.98e-8` at $Z_p = 103$, then hits `6.21e-10` at $Z_p = 104$ (99.993% occurring late at $t > 10\,\mathrm{s}$ via SF `4.4e-10` + $\beta$df `1.8e-10`, with $(n,f)$ `1.3e-14`), `6.90e-14` at $Z_p = 105$, `5.30e-20` at $Z_p = 106$, and `0` at $Z_p = 110\text{–}112$.
3. **Quantified $Z = 111\text{–}112$ input-gap exposure:** Across all 21 runs, maximum combined flux in $Z_p = 111\text{–}112$ is **`8.15e-15`** (attained only in `rosswog2012_nf_x0p01`; `1.26e-20` unheated, `1.67e-24` in `Marketin 2016`, `0` in baseline), showing that under current public barriers/rates the `BSkG3 II` ($Z \leq 110$) and `WinNet` ($Z \leq 111\text{–}112$) upper-charge boundaries carry negligible integrated fission flow.
4. **Genuine ON/OFF vs tagged-flow discrepancy in `Ru-Rh-Pd-Ag`:** Because surviving $Z \geq 104$ nuclei in true-OFF $\alpha$-decay down into $Z \leq 103$ where lower-$Z$ fission remains active with slightly higher `Ru-Rh-Pd-Ag` yield than $Z=104$, $\Delta X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{ON-OFF}}$ is negative (`-2.234e-9` in `rosswog2012`, `-6.858e-12` in `bovard2017_492`) while $X_{\mathrm{Ru\text{--}Ag}}^{\mathrm{tag}=2}$ is positive (`+1.159e-8`, `+3.427e-11`); meanwhile $L^1$ bias is `98%` of $X_{\mathrm{tag}=2}$ in both trajectories (`1.677e-7` vs `1.716e-7`; `4.916e-10` vs `5.027e-10`).
5. **Theorem 1 saturation confirmed to `< 1.7e-7%`:** Scaling all $Z_p \geq 104$ fission rates by `1,000x` (`cH ∈ {0.1, 1, 10, 100}`) leaves `phi_high_total = 6.2127109560e-10` $\to$ `6.2127109455e-10` and `X_tag2_final = 1.71576e-7` completely invariant (while internal channel branching shifts $\beta$df from `3.8e-11` to `3.4e-10` and SF from `5.8e-10` to `2.8e-10`).

### Revised Fragile vs Surviving Features (`rosswog2012`, 14 Published-Input ON Runs)

| Observable | Min | Max | Max/Min | CV | Status |
|---|---:|---:|---:|---:|---|
| `max_X_Zge104` | `1.10e-17` | `1.83e-7` | `1.66e10x` | `2.356` | Fragile |
| `X_tag2_final` | `1.54e-13` | `4.22e-5` | `2.74e8x` | `2.785` | Fragile |
| `phi_high_total` | `5.60e-16` | `1.53e-7` | `2.73e8x` | `2.783` | Fragile |
| `Ru-Rh-Pd-Ag / Eu-Pt` | `9.38e-5` | `0.1015` | `1,082x` | `0.435` | Fragile (`FRLDM2020`: `0.0330` vs `KT75`: `0.0066` vs `Sym`: `0.0000`) |
| `Actinide / Eu-Pt` | `0.0239` | `0.1123` | `4.70x` | `0.260` | **Downgraded** to moderate sensitivity (vs `1.83x` in surrogate!) |
| `X_La_total` ($Z=57\text{–}71$) | `0.0980` | `0.2392` | `2.44x` | `0.172` | Moderate (drops `2x` under symmetric yields) |
| `Peak-2 / Peak-3` | `0.494` | `1.006` | `2.04x` | `0.211` | Moderate |
| **`X_EuPt_total`** ($Z=63\text{–}78$) | `0.335` | `0.536` | **`1.60x`** | **`0.101`** | **Surviving** |
| **`doubling_1s`** | `4.074` | `5.698` | **`1.40x`** | **`0.090`** | **Surviving** |
| **`phi_low_total`** ($Z_p \leq 103$) | `4.981e-3` | `5.385e-3` | **`1.08x`** | **`0.015`** | **Surviving** |

Individual input-model swaps vs `rosswog2012_base` (`phi_H = 6.213e-10`): `nf_x0p01` (`+246x`, `1.527e-7`), `nf_x100` (`1.11M x` lower, `5.596e-16`), `sf_x0p01` (`+32.1x`, `1.992e-8`), `sf_x100` (`459x` lower, `1.352e-12`), `bdf_off` (`+31.2x`, `1.940e-8`), `bdf_pa05` (`30,700x` lower, `2.024e-14`), `Marketin 2016` (`202x` lower, `3.083e-12`), `no_heat` (`+1.84x`, `1.145e-9`), `KT75` (`0.92x`, `5.718e-10`), `Symmetric` (`0.26x`, `1.605e-10`).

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

Stored in `data/primary_audit.json` (zero hardcoded `verified`/`confirmed`/`passed`/`ok` keys; `15` calculated checks, **`4` programmatically flagged**, plus `16` manual reading entries covering 17 verified arXiv PDFs, 4 Crossref-verified DOIs, and all staged WinNet/FRLDM2015 nuclear-input and BNSM-trajectory references):
- **Flagged `CALC-05` — Superheavy yield coverage gap in BSkG3 II:** `arXiv:2612.36875v1` (TDGCM `FELIX` post-neutron fission yields) covers $90 \leq Z \leq 110$, stopping short of Part I's $Z = 118$ (`arXiv:2611.34413v1`); only `7/21 = 0.3333` of its charge range covers $Z \geq 104$, leaving $Z = 111\text{–}118$ uncovered.
- **Flagged `CALC-06` — Catalogue staleness:** `arXiv:2612.36875v1` was submitted on **22 Dec 2026**, **`21` days after** PC-2007's card date (`checked: 2026-12-01`).
- **Flagged `CALC-14` — Public library upper-$Z$ boundary:** `winvne_v2.0.dat` stops at $Z = 112$ (Panov 2010 and Möller 2019 at $Z = 111$; Marketin 2016 at $Z = 110$), leaving $Z = 113\text{–}118$ absent from standard public rate libraries (though Section 4 measures $Z_p = 111\text{–}112$ flux $\leq 8.15\times 10^{-15}$).
- **Flagged `CALC-15` — `pa05` $\beta$df upper-$Z$ boundary:** Panov et al. (2005) `fiss_bdf_pa05.tsv` stops at $Z = 100$ (zero $Z_p \geq 104$ $\beta$df entries vs 387 in `mp22`).
- Unflagged calculated checks verify: NuDat SF partition `57+50=107` GS + `6+23=29` isomers `= 136` (`2508.16240v1`), $\log_{10}(5.3\times 10^3) = 3.7243 < 4.0$ (`2508.16240v1`), `0.631` vs `0.63 MeV` rounding (`2611.34413v1` vs `2604.25418v1`), `39` element chains and `6600/3300 = 2.0` PES/nucleus (`2604.25418v1`), `12` even-even chains `104 <= Z <= 126` (`2603.10361v1`), `110 + 150 = 260` mass lower edge and `63..78` vs `64..78` `[Eu/Fe]` reference nuance (`2312.06844v1`), $\tau(^{254}\mathrm{Cf})/\tau(^{256}\mathrm{Cf}) = 7082.93\times$ (`1806.09724v1`), `A_L + A_H = 104 + 170 = 274` distinct from $Z \geq 104$ (`2612.36875v1`), $k_{\max}(0.01)/k_{\max}(0.05) = 3.5649 \approx 3.56\times$, `Khuyagbaatar (2020)` $^{254}\mathrm{Cf}$ SF half-life ratio `1.002x` vs `60.5 d`, and `Mumpower et al. (2022)` $P_{\beta df}(^{299}\mathrm{Lr}) = 0.982$ ($Z_p = 104$).

---

## 7. Honest Limitations

This submission is strictly a **partial result**. While Section 4 now evaluates a full **7,613-nuclide** ($Z = 15\text{–}112$) single-zone tagged-flow network using published nuclear-data tables (REACLIB, Möller 2019, Marketin 2016, Panov 2005/2010, Khuyagbaatar 2020 + FRLDM2015, Mumpower 2020/2022, Kodama–Takahashi 1975, Dong–Ren 2005) and four published BNSM ejecta trajectories (Korobkin/Rosswog 2012, Wu 2016, Bovard 2017), it still uses a simplified single-zone EOS/self-heating model (without full neutrino-transport weak evolution after $T_9 = 5\,\mathrm{GK}$, screening, or 3D multi-tracer mass weighting) and stops at public table limit $Z = 112$. Section 4b is retained explicitly as a synthetic control benchmark with the Point-1 OFF-control bug corrected. Full resolution of PC-2007 still requires dripline-accurate barriers/yields/$\beta$df rates beyond laboratory measurements coupled to full multi-tracer GR$\nu$RMHD merger simulations.
