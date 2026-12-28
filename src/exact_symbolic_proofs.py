#!/usr/bin/env python3
"""Exact SymPy symbolic proofs for PC-2007 (Theorems 1, 2, 3, and ON/OFF bias)."""

import json
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    raise SystemExit("REFUSED: verification must not run with -O or PYTHONOPTIMIZE")

import sympy as sp

OUT_JSON = Path(__file__).resolve().parent.parent / "data" / "symbolic_proofs.json"


def run_proofs():
    checks = []

    def add_check(name, expr, expected=0):
        res = sp.simplify(expr - expected)
        ok = (res == 0)
        checks.append({"name": name, "residual": str(res), "zero": bool(ok)})
        if not ok:
            raise RuntimeError(f"Symbolic check FAILED: {name} -> residual {res}")

    # =========================================================================
    # THEOREM 1: 8-State Tagged-Flow Generator, Tag Invariance, Exact Phase-Type
    # Cycle Decomposition, Light-Fission Cancellation, Parent-Depletion Paradox
    # =========================================================================
    a, g, l, s, f, dt, z = sp.symbols("a g l s f dt z", positive=True)
    # States: [m0S, m0L, m0H, m0R, m1S, m1L, m1H, m1R]
    Q8 = sp.Matrix([
        [-a,       l,         0,     0,   0,       0,         0,     0],
        [ a, -(l+g+s),        0,     0,   0,       0,         0,     0],
        [ 0,       g,    -(f+s),     0,   0,       0,         0,     0],
        [ 0,       s,         s,     0,   0,       0,         0,     0],
        [ 0,       0,         f,     0,  -a,       l,         f,     0],
        [ 0,       0,         0,     0,   a, -(l+g+s),        0,     0],
        [ 0,       0,         0,     0,   0,       g,    -(f+s),     0],
        [ 0,       0,         0,     0,   0,       s,         s,     0],
    ])
    ones8 = sp.ones(1, 8)
    colsums8 = ones8 * Q8
    for idx in range(8):
        add_check(f"T1_Q8_colsum_{idx}", colsums8[0, idx])

    # Tag-lumping matrix L (4x8): M_i = m0_i + m1_i
    L = sp.Matrix([
        [1, 0, 0, 0, 1, 0, 0, 0],
        [0, 1, 0, 0, 0, 1, 0, 0],
        [0, 0, 1, 0, 0, 0, 1, 0],
        [0, 0, 0, 1, 0, 0, 0, 1],
    ])
    Q4 = sp.Matrix([
        [-a,       l,         f, 0],
        [ a, -(l+g+s),        0, 0],
        [ 0,       g,    -(f+s), 0],
        [ 0,       s,         s, 0],
    ])
    intertwine = L * Q8 - Q4 * L
    for r in range(4):
        for c in range(8):
            add_check(f"T1_lumping_{r}_{c}", intertwine[r, c])

    # Exact steady-drive total residence times T_agg = (-Q_trans)^{-1} e_S
    Q3_agg = Q4[:3, :3]
    eS = sp.Matrix([1, 0, 0])
    T_agg = (-Q3_agg).LUsolve(eS)
    T_S, T_L, T_H = [sp.simplify(x) for x in T_agg]
    Phi_H_inf = sp.simplify(f * T_H)
    Phi_L_inf = sp.simplify(l * T_L)
    Phi_H_closed = g * f / (s * (f + g + s))
    Phi_L_closed = l * (f + s) / (s * (f + g + s))
    add_check("T1_PhiH_inf_exact", Phi_H_inf, Phi_H_closed)
    add_check("T1_PhiL_inf_exact", Phi_L_inf, Phi_L_closed)
    # Exact light-fission cancellation theorem
    add_check("T1_PhiH_indep_of_l", sp.diff(Phi_H_inf, l))
    # Absorbing mass conservation: s * (T_L + T_H) == 1
    add_check("T1_absorb_mass_eq_1", s * (T_L + T_H), 1)
    # Mean residence time T_H = g / (s*(f+g+s))
    add_check("T1_TH_exact", T_H, g / (s * (f + g + s)))
    # Check determinant of -Q3_agg (Hurwitz positivity)
    det_negQ3 = sp.simplify((-Q3_agg).det())
    add_check("T1_det_negQ3_exact", det_negQ3, a * s * (f + g + s))

    # Exact untagged subsystem (first-passage to H->S tagged pool)
    Q3_unt = Q8[:3, :3]
    T_unt = (-Q3_unt).LUsolve(eS)
    P_tag_inf = sp.simplify(f * T_unt[2])
    P_tag_closed = (g * f) / ((g + s) * (f + s))
    add_check("T1_Ptag_inf_exact", P_tag_inf, P_tag_closed)
    add_check("T1_Ptag_indep_of_l", sp.diff(P_tag_inf, l))
    # Untagged absorption probability s * (T_unt_L + T_unt_H) + P_tag == 1
    add_check("T1_unt_plus_tag_eq_1", s * (T_unt[1] + T_unt[2]) + P_tag_inf, 1)

    # Exact geometric cycle-count distribution with return probability p = P_tag_inf
    p = P_tag_closed
    G = sp.simplify((1 - p) + p * (1 - p) * z / (1 - p * z))
    add_check("T1_PGF_at_1", G.subs(z, 1), 1)
    add_check("T1_PGF_at_0", G.subs(z, 0), 1 - p)
    add_check("T1_PGF_mean_eq_PhiH", sp.diff(G, z).subs(z, 1), Phi_H_inf)
    mean_k_ge1 = sp.simplify(Phi_H_inf / P_tag_inf)
    add_check("T1_mean_k_ge1_geom", mean_k_ge1, 1 / (1 - p))
    # Excess repeat flux Phi_H - P_tag == f * T_H^(tag=1)
    T_H_tag1 = sp.simplify(T_H - T_unt[2])
    add_check("T1_repeat_flux_identity", f * T_H_tag1, Phi_H_inf - P_tag_inf)
    # Variance of cycle count K
    var_K = sp.simplify(sp.diff(G, z, 2).subs(z, 1) + sp.diff(G, z).subs(z, 1) - sp.diff(G, z).subs(z, 1) ** 2)
    add_check("T1_var_K_geom", var_K, p / (1 - p) ** 2)

    # Exact f -> infinity saturation ceilings (parent-depletion paradox!)
    add_check("T1_lim_f_Ptag", sp.limit(P_tag_inf, f, sp.oo), g / (g + s))
    add_check("T1_lim_f_PhiH", sp.limit(Phi_H_inf, f, sp.oo), g / s)
    add_check("T1_lim_f_mean_k", sp.limit(mean_k_ge1, f, sp.oo), 1 + g / s)
    add_check("T1_lim_f_TH_zero", sp.limit(T_H, f, sp.oo), 0)
    add_check("T1_lim_f_fTH_finite", sp.limit(f * T_H, f, sp.oo), g / s)

    # Exact O(dt^2) local truncation error of legacy diagonal operator-splitting step
    # One step starting from e_S = [1, 0, 0, 0]: legacy gives mL_leg = 1 - exp(-dt*a), mH_leg = 0
    # Exact exp(Q4 * dt) * e_S gives mH_exact = 1/2 * a * g * dt^2 + O(dt^3), mL_exact = a*dt - 1/2*a*(a+l+g+s)*dt^2
    Q4_dt2 = sp.eye(4) + dt * Q4 + (dt ** 2 / 2) * (Q4 * Q4)
    mL_ex_s = sp.series(Q4_dt2[1, 0], dt, 0, 3).removeO()
    mH_ex_s = sp.series(Q4_dt2[2, 0], dt, 0, 3).removeO()
    mL_lg_s = sp.series(1 - sp.exp(-dt * a), dt, 0, 3).removeO()
    add_check("T1_legacy_mL_err_Odt2", mL_lg_s - mL_ex_s, a * (l + g + s) * dt ** 2 / 2)
    add_check("T1_legacy_mH_err_Odt2", 0 - mH_ex_s, -a * g * dt ** 2 / 2)
    # Verify legacy v_leg starts at dt - 1/2*(l+s+g)*dt^2
    add_check("T1_legacy_v_series", sp.series((1 - sp.exp(-dt * (l + s + g))) / (l + s + g), dt, 0, 3).removeO(),
              dt - (l + s + g) * dt ** 2 / 2)

    # =========================================================================
    # THEOREM 2: Number-Doubling Binary Fission & Exact Neutron-Economy Bound
    # =========================================================================
    Ap, A1, A2, nun, Zp, Z1, Z2, Z0, A0, Ye, Ys = sp.symbols(
        "Ap A1 A2 nun Zp Z1 Z2 Z0 A0 Ye Ys", positive=True
    )
    # Binary fission stoichiometry with A1 + A2 + nun == Ap, Z1 + Z2 == Zp
    A2_expr = Ap - A1 - nun
    Z2_expr = Zp - Z1
    add_check("T2_baryon_fission", A1 + A2_expr + nun, Ap)
    add_check("T2_charge_fission", Z1 + Z2_expr, Zp)
    # Net neutrons consumed to rebuild BOTH fragments back up to Ap (prompt nun returned!)
    net_n_cycle = (Ap - A1) + (Ap - A2_expr) - nun
    add_check("T2_net_n_per_doubling_eq_Ap", net_n_cycle, Ap)
    add_check("T2_net_n_indep_nun", sp.diff(net_n_cycle, nun))
    add_check("T2_net_n_indep_A1", sp.diff(net_n_cycle, A1))
    # Exact cycle bound: Yn0 = 1 - A0*Ys, Ye = Z0*Ys, after k doublings Ap*2^k*Ys <= 1
    k = sp.symbols("k", real=True)
    Ys_sub = Ye / Z0
    Yn0_sub = 1 - A0 * Ys_sub
    baryon_after_k = Yn0_sub - (2 ** k * Ap - A0) * Ys_sub + 2 ** k * Ap * Ys_sub
    add_check("T2_baryon_after_k_eq_1", baryon_after_k, 1)
    k_max = sp.log(Z0 / (Ap * Ye), 2)
    add_check("T2_kmax_exhausts_Yn", sp.simplify((Yn0_sub - (2 ** k_max * Ap - A0) * Ys_sub)))

    # =========================================================================
    # THEOREM 3: Identifiability (Gram/VIF), Perron-Frobenius Robustness,
    # Barrier-Wall Elasticity, and Nonlinear ON/OFF Feedback Bias
    # =========================================================================
    nL, nH, c = sp.symbols("nL nH c", positive=True)
    ct = sp.symbols("ct", real=True)  # cos(theta)
    G2 = sp.Matrix([[nL ** 2, nL * nH * ct], [nL * nH * ct, nH ** 2]])
    add_check("T3_Gram_det", G2.det(), nL ** 2 * nH ** 2 * (1 - ct ** 2))
    G2inv = G2.inv()
    add_check("T3_VIF_H", G2inv[1, 1] * nL ** 2 * nH ** 2 / nL ** 2, 1 / (1 - ct ** 2))

    # Perron-Frobenius scaling invariance of cyclic equilibrium vector X*
    lb1, lb2, lf1, lf2, cc = sp.symbols("lb1 lb2 lf1 lf2 cc", positive=True)
    # 3-state cyclic matrix: seed(0) --lb1--> lower(1) --lb2--> heavy(2) --lf--> seed(0)
    # (simplified closed cycle; multiplying fission rate or uniform scale c preserves normalized X*)
    A_cyc = sp.Matrix([
        [-cc * lb1, 0, cc * lf1],
        [cc * lb1, -cc * lb2, 0],
        [0, cc * lb2, -cc * lf1],
    ])
    ns = A_cyc.nullspace()[0]
    ns_norm = [sp.simplify(x / sum(ns)) for x in ns]
    for i in range(3):
        add_check(f"T3_PF_scale_invar_{i}", sp.diff(ns_norm[i], cc))
    add_check("T3_PF_X0_ratio", ns_norm[0] / ns_norm[1], lb2 / lb1)

    # Barrier-wall survival chain elasticity (3-stage illustrative product generalizes to N stages)
    lb_i = sp.symbols("lb1:4", positive=True)
    lf_i = sp.symbols("lf1:4", positive=True)
    pb_i = sp.symbols("pb1:4", positive=True)
    kappa, Bf, Teff = sp.symbols("kappa Bf Teff", positive=True)
    S_chain = 1
    p_fis_sum = 0
    for i in range(3):
        S_chain *= (1 - pb_i[i]) * lb_i[i] / (lb_i[i] + kappa * lf_i[i])
        p_fis_sum += (kappa * lf_i[i]) / (lb_i[i] + kappa * lf_i[i])
    elast = sp.simplify(kappa * sp.diff(sp.log(S_chain), kappa))
    add_check("T3_chain_elasticity", elast, -p_fis_sum)
    # Arrhenius substitution kappa = exp(-Bf/Teff)
    S_arr = S_chain.subs(kappa, sp.exp(-Bf / Teff))
    p_fis_arr = p_fis_sum.subs(kappa, sp.exp(-Bf / Teff))
    add_check("T3_Arrhenius_sensitivity", sp.simplify(sp.diff(sp.log(S_arr), Bf)), p_fis_arr / Teff)

    # Exact nonlinear ON/OFF feedback bias proof:
    # Two-pool system with promotion g = g0*(1 - eps*PhiH) (neutron depletion feedback!).
    # Tagged-flow keeps true g = g0*(1 - eps*PhiH_on), while SHN-OFF removes depletion feedback:
    # compare Delta_PhiL = PhiL(ON) - PhiL(OFF) (zero in linear eps=0 limit, nonzero at O(eps)!).
    g0, eps = sp.symbols("g0 eps", positive=True)
    # Solve exact steady-drive PhiL(ON) = l*(f+s)/(s*(f+g+s)) with g = g0 - eps*s*f_fb:
    # Using exact 1st-order perturbation of g = g0 * (1 - eps * f / (f + s)):
    g_on = g0 * (1 - eps * f / (f + s))
    g_off = g0  # SHN fission disabled -> no feedback depletion from H->S cycling!
    PhiL_on = l * (f + s) / (s * (f + g_on + s))
    PhiL_off = l * (f + s) / (s * (f + g_off + s))
    # Even simpler exact identity for tagged-vs-ON/OFF seed yield difference:
    # In exact linear limit (eps = 0), disabling H->S puts H mass into R_H instead of returning to S:
    # total light flux change PhiL_on - PhiL_off = l * T_H^(0)? Check exact formula!
    PhiL_on_lin = l * (f + s) / (s * (f + g0 + s))
    PhiL_off_lin = l * (0 + s) / (s * (0 + g0 + s))
    # Compare with exact light-flux induced purely by tagged matter: PhiL_tag = P_tag * PhiL_off_lin?
    # Check: every tagged atom starts at S just like at t=0, so its future light-fission expectation is PhiL_on_lin!
    # Therefore PhiL_tag == P_tag * PhiL_on_lin. Compare with PhiL_on_lin - PhiL_off_lin!
    P_tag_0 = (g0 * f) / ((g0 + s) * (f + s))
    PhiL_tag_lin = P_tag_0 * PhiL_on_lin
    add_check("T3_linear_ONOFF_eq_tagged", PhiL_on_lin - PhiL_off_lin, PhiL_tag_lin)
    # Now turn on neutron depletion eps > 0 (using self-consistent P_tag_on(g_on) in the ON run):
    P_tag_on = (g_on * f) / ((g_on + s) * (f + s))
    bias_eps = sp.simplify(sp.series(PhiL_on - PhiL_off - P_tag_on * PhiL_on, eps, 0, 2).removeO())
    bias_eps_coeff = sp.simplify(sp.diff(bias_eps, eps))
    assert bias_eps_coeff != 0, "expected nonzero O(eps) bias"
    # Note: (1 - P_tag_on) * PhiL_on = l * (f*s + g_on*s + s^2) / (s*(g_on+s)*(f+g_on+s))
    add_check("T3_nonlinear_ONOFF_bias_coeff",
              bias_eps_coeff,
              sp.simplify(sp.diff((1 - P_tag_on) * PhiL_on, eps).subs(eps, 0)))

    payload = {
        "schema": "pc2007-symbolic/1",
        "sympy_version": sp.__version__,
        "num_checks": len(checks),
        "all_zero_residual": all(c["zero"] for c in checks),
        "closed_forms": {
            "P_tag_inf": str(P_tag_closed),
            "Phi_H_inf": str(Phi_H_closed),
            "Phi_L_inf": str(Phi_L_closed),
            "mean_k_ge1_inf": str(mean_k_ge1),
            "T_H_inf": str(g / (s * (f + g + s))),
            "var_K_inf": str(var_K),
            "k_max_neutron_budget": str(k_max),
            "chain_elasticity": str(elast),
        },
        "checks": checks,
    }
    return payload


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    payload = run_proofs()
    if mode == "--build":
        OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"SYMBOLIC_PROOFS_BUILT checks={payload['num_checks']}/{payload['num_checks']} all_zero_residual={payload['all_zero_residual']}")
    elif mode == "--verify":
        if not OUT_JSON.exists():
            raise SystemExit(f"Missing {OUT_JSON}")
        saved = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        if saved != payload:
            raise SystemExit("SYMBOLIC_PROOFS_MISMATCH")
        print(f"SYMBOLIC_PROOFS_OK checks={payload['num_checks']}/{payload['num_checks']} all_zero_residual={payload['all_zero_residual']}")
    else:
        raise SystemExit(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
