# PC-2007 — Tagged-Flow Theory, Reduced $r$-Process Network, Legacy Audit, and Dec 2026 Primary-Source Audit

Partial result for **Physics Commons [PC-2007 (`PC-002007`)](https://openrsi.foundation/openrsi-physics/commons/p/PC-002007/)**: *Impact of superheavy nuclei and fission recycling on astrophysical $r$-process nucleosynthesis* (respecting upheld challenge `#4956` correcting the threshold to $Z \geq 104$).

## Key Deliverables

1. **Exact symbolic proofs (`src/exact_symbolic_proofs.py` → `data/symbolic_proofs.json`):** `SymPy 1.14.0`, `80/80` zero-residual checks covering:
   - 8-state tagged-flow generator conservation, tag-lumping intertwining, exact cycle-resolved lineage decomposition, exact constant-drive closed forms with **exact light-fission cancellation** ($\partial_\ell P_{\mathrm{tag}} = \partial_\ell \Phi_H = 0$), geometric cycle-count PGF, **parent-depletion paradox** ($f \to \infty \implies \bar{T}_H \to 0$ while $\Phi_H \to g/s$), and exact $\mathcal{O}(\Delta t^2)$ local error of legacy diagonal operator splitting;
   - Exact binary-fission net neutron cost $\Delta N_{\mathrm{net}} \equiv A_p$ (independent of $\nu_n$ and asymmetry) and exact full-doubling ceiling $k_{\max}(Y_e) = \log_2(Z_0/(A_p Y_e))$;
   - Two-source Gram/VIF identifiability, Perron–Frobenius steady-cycling scale invariance, barrier-wall survival elasticity, and exact $\mathcal{O}(\varepsilon)$ **nonlinear ON/OFF feedback bias**.
2. **80-dps `mpmath` / 50-digit `python-flint` Arb certification + ISO C++17 cross-check (`src/arb_certify.py` → `data/arb_certified.json`):** Outward-rounded enclosures certifying steady-drive closed forms, $k_{\max}(Y_e)$ bounds, Fisher/VIF overlaps (including the $Z_p=104$ symmetry-vs-$Z_H=52$ degeneracy, $\mathrm{VIF}=80.87$), Arrhenius barrier-wall multipliers, and cross-checks against the independent C++17 solver (`res_err <= 3.10e-9`, `steady_ex <= 2.78e-15`, `baryon <= 1.11e-14`, `charge <= 7.11e-14`).
3. **Published-input 7,613-nuclide tagged-flow $r$-process network (`src/nuclide_rprocess_solver.cpp` → `data/nuclide_results.json`, `data/nuclear_inputs/`):** Zero-dependency ISO C++17 implicit-Euler solver (`-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, `n/p/he4 + 15 <= Z <= 112`) driven by cited published nuclear tables (`REACLIB` with all `wc12w`/`wc17w`/`wc07w` `952 bm + 174 b1n + 2 b2n` experimental $\beta^-$ branches and exact reverse-rate detailed-balance partition-function ratios on all `7,160` $(\gamma,n)$ and `4,882` theoretical $(\gamma,\alpha)$ fits; Möller 2019, Marketin 2016, Dong & Ren 2005, Panov 2005/2010, Khuyagbaatar 2020 + FRLDM 2015, Mumpower 2020/2022, Kodama & Takahashi 1975; BSD-3-Clause attribution in `data/nuclear_inputs/README.md`) and 4 published BNSM trajectories (Korobkin/Rosswog 2012, Wu et al. 2016 ×2, Bovard et al. 2017), 21 runs to $1\,\mathrm{Gyr}$ with true no-$Z\geq 104$-fission `OFF` controls (`phi_high = 0`, `X_tag2 = 0` identically), `max_baryon_err <= 5.74e-9`, `max_tag_sum_err <= 2.50e-10`, and exact replay of `rosswog2012_base`. **Model scope:** $Z \geq 104$ flux values, the $Z = 111\text{–}112$ limit (`<= 3.24e-14`), and the robustness ranking apply strictly to **FRDM/FRLDM-based** mass and barrier inputs (not current public rates in general; cf. Holmbeck et al. 2023, *ApJL* 951, L13, `arXiv:2304.02125v2`, reporting $>10^3\times$ variation across FRDM, DZ, and HFB models).
4. **Synthetic control ISO C++17 solver (`src/rprocess_fission_solver.cpp` → `data/cpp_results.json`):** Continuous 8-state RK4, $K_{\max}=16$ cycle-resolved decomposition, steady-drive asymptotics, and reduced $Z=26\text{–}118$ control benchmark (23 runs) with the revision-1 Point-1 post-freeze-out `shn_off` bug fixed (`cold_tidal` `d_EuPt = +0.06491` vs tagged `+0.09800`; prior sign-flip claim retracted).
5. **Read-only legacy archive audit (`src/audit_legacy.py` → `data/legacy_audit.json`):** Self-contained summary of all `4 × 512 = 2,048` archived exploratory replicas, confirming zero mass/inequality violations, empirical parent-depletion paradox (`19,083x` drop in $M_H(1)$ while $\Phi_H$ rises `3.64x`), up to `1.40%` operator-splitting error on sample48, and lack of CRN pairing across shards.
6. **Dynamic primary-source audit (`src/audit_primary_sources.py` → `data/primary_audit.json`):** `18` calculated checks (`4` flagged: `CALC-05` BSkG3 II `Z <= 110`, `CALC-06` `21-day` staleness of `arXiv:2612.36875v1`, `CALC-14` `winvne` `Z <= 112`, `CALC-15` `pa05` `Z <= 100`; plus `CALC-16..18` verifying $^{133}\mathrm{In}$ `0.165 s`, $^{85}\mathrm{As}$ `2.020 s`, and `174 b1n + 2 b2n`) + `17` manual reading entries (incl. `MAN-17`: Holmbeck et al. 2023 `arXiv:2304.02125v2`). Zero hardcoded `verified`/`confirmed`/`passed`/`ok` keys.
7. **Integrity & adversarial suite (`src/tamper_suite.py`, `src/build_manifest.py`, `verify.sh`, `trace/events.jsonl`):** `30/30` tamper tests rejected, `python3 -O` and `PYTHONOPTIMIZE=1` refused, SHA-256 manifest, `PYC_COUNT=0`, `LEAK_HITS=0`, and redacted `pc-trace/1` provenance log.

## Verification

Requires Python 3.11+ with `sympy`, `mpmath`, and `python-flint`, plus `g++` (C++17). No network access or external data archive is needed to run `./verify.sh`.

```bash
bash verify.sh
```

See [proof.md](proof.md) for derivations, tables, caveats, and scope boundaries, [log.md](log.md) for the chronological record of caught bugs and revisions, [check_output.txt](check_output.txt) for pinned verification output, and [trace/events.jsonl](trace/events.jsonl) for the redacted tool trace.

## License

Code is licensed under **Apache-2.0**; documentation, derivations, and generated data tables are licensed under **CC BY 4.0**. See [LICENSE](LICENSE). No third-party copyrighted PDFs, `.tex` sources, or private data are redistributed.
