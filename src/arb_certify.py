#!/usr/bin/env python3
"""80-dps mpmath + 50-digit python-flint Arb certification & ISO C++17 cross-check for PC-2007."""

import json
import math
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    raise SystemExit("REFUSED: verification must not run with -O or PYTHONOPTIMIZE")

import flint
import mpmath as mp

flint.ctx.dps = 80
mp.mp.dps = 80

ROOT = Path(__file__).resolve().parent.parent
CPP_JSON = ROOT / "data" / "cpp_results.json"
NUC_JSON = ROOT / "data" / "nuclide_results.json"
OUT_JSON = ROOT / "data" / "arb_certified.json"


def arb_str(x: flint.arb, digits: int = 50) -> str:
    return x.str(digits)


def arb_enclosure(x: flint.arb) -> dict:
    # Outward-rounded decimal strings and ball radius
    lo_s = x.lower().str(20, radius=False)
    hi_s = x.upper().str(20, radius=False)
    lo = float(lo_s)
    hi = float(hi_s)
    rad_val = float((x.upper() - x.lower()).str(12, radius=False)) * 0.5
    return {"mid": arb_str(x, 50), "lo": lo, "hi": hi, "rad": rad_val}


def arb_log2(x: flint.arb) -> flint.arb:
    return x.log() / flint.arb(2).log()


def verify_reservoir_ode_mp(a0, gamma, tau, loss, slow, split, steps=800):
    """Independent high-precision RK4 integrator in 80-dps mpmath (non-autonomous 8-state ODE)."""
    a0 = mp.mpf(str(a0))
    gamma = mp.mpf(str(gamma))
    tau = mp.mpf(str(tau))
    loss = mp.mpf(str(loss))
    slow = mp.mpf(str(slow))
    split = mp.mpf(str(split))
    dt = mp.mpf(1) / steps
    y = [mp.mpf(1)] + [mp.mpf(0)] * 11

    def rhs(t, s):
        a = a0 * mp.exp(-t / tau)
        g = gamma * a
        d = [mp.mpf(0)] * 12
        for tag in (0, 1):
            o = tag * 4
            mS, mL, mH = s[o], s[o + 1], s[o + 2]
            d[o] += -a * mS + loss * mL
            d[o + 1] += a * mS - (loss + g + slow) * mL
            d[o + 2] += g * mL - (split + slow) * mH
            d[o + 3] += slow * (mL + mH)
            fl = split * mH
            d[4] += fl
            d[8] += fl
            d[9] += loss * mL
            if tag == 0:
                d[10] += fl
            else:
                d[11] += fl
        return d

    for i in range(steps):
        t = i * dt
        k1 = rhs(t, y)
        y2 = [y[j] + dt * k1[j] / 2 for j in range(12)]
        k2 = rhs(t + dt / 2, y2)
        y3 = [y[j] + dt * k2[j] / 2 for j in range(12)]
        k3 = rhs(t + dt / 2, y3)
        y4 = [y[j] + dt * k3[j] for j in range(12)]
        k4 = rhs(t + dt, y4)
        for j in range(12):
            y[j] += (dt / 6) * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j])
    return y


def build_yield_kernel_arb(model: str, Zp: int, Zmin: int = 26):
    """Exact 80-dps Arb normalized fragment yield kernel w(Z1 | Zp) for Fisher/VIF audit."""
    zs = list(range(Zmin, Zp - Zmin + 1))
    vals = {}
    s = flint.arb(0)
    half = flint.arb("0.5")
    for z1 in zs:
        dz = flint.arb(z1) - half * flint.arb(Zp)
        if model == "symmetric":
            sig = flint.arb("3.5")
            v = (-half * (dz / sig) ** 2).exp()
        elif model == "asymmetric_shell":
            zH = flint.arb(52)
            zL = flint.arb(Zp) - zH
            sig = flint.arb("2.8")
            sig_s = flint.arb("4.0")
            g1 = (-half * ((flint.arb(z1) - zH) / sig) ** 2).exp()
            g2 = (-half * ((flint.arb(z1) - zL) / sig) ** 2).exp()
            gs = (-half * (dz / sig_s) ** 2).exp()
            v = flint.arb("0.42") * (g1 + g2) + flint.arb("0.16") * gs
        elif model == "broad_super_asym":
            zH = flint.arb(56)
            zL = flint.arb(Zp) - zH
            sig = flint.arb("4.2")
            sig_s = flint.arb("5.5")
            g1 = (-half * ((flint.arb(z1) - zH) / sig) ** 2).exp()
            g2 = (-half * ((flint.arb(z1) - zL) / sig) ** 2).exp()
            gs = (-half * (dz / sig_s) ** 2).exp()
            v = flint.arb("0.25") * (g1 + g2) + flint.arb("0.50") * gs
        else:
            raise ValueError(model)
        vals[z1] = v
        s += v
    return {z1: v / s for z1, v in vals.items()}


def compute_fisher_vif(wL: dict, wH: dict):
    all_z = sorted(set(wL) | set(wH))
    dot = flint.arb(0)
    nL2 = flint.arb(0)
    nH2 = flint.arb(0)
    bc = flint.arb(0)  # Bhattacharyya coefficient for Hellinger distance
    for z in all_z:
        a = wL.get(z, flint.arb(0))
        b = wH.get(z, flint.arb(0))
        dot += a * b
        nL2 += a * a
        nH2 += b * b
        if a > 0 and b > 0:
            bc += (a * b).sqrt()
    cos_t = dot / (nL2 * nH2).sqrt()
    one = flint.arb(1)
    vif = one / (one - cos_t * cos_t)
    hellinger = (one - bc).sqrt()
    return {"cos_theta": float(cos_t), "vif": float(vif), "hellinger": float(hellinger)}


def compute_certification():
    if not CPP_JSON.exists():
        raise SystemExit(f"Missing {CPP_JSON}; compile and run C++17 solver first")
    cpp = json.loads(CPP_JSON.read_text(encoding="utf-8"))

    # 1. Steady-drive Arb certification & C++17 cross-check
    sd = cpp["steady_drive"]
    a = flint.arb(str(sd["a"]))
    gamma = flint.arb(str(sd["gamma"]))
    loss = flint.arb(str(sd["loss"]))
    slow = flint.arb(str(sd["slow"]))
    g = gamma * a
    steady_certs = []
    max_steady_rel_err = 0.0
    max_steady_num_err = 0.0
    for row in sd["rows"]:
        f = flint.arb(str(row["f"]))
        P_ex = (g * f) / ((g + slow) * (f + slow))
        PhiH_ex = (g * f) / (slow * (f + g + slow))
        PhiL_ex = loss * (f + slow) / (slow * (f + g + slow))
        mean_k = PhiH_ex / P_ex
        TH_ex = PhiH_ex / f
        var_K = P_ex / (flint.arb(1) - P_ex) ** 2
        # Compare against C++17 exact & numerical values
        e_P = abs(float(P_ex) - row["P_tag_exact"]) / float(P_ex)
        e_Phi = abs(float(PhiH_ex) - row["PhiH_exact"]) / float(PhiH_ex)
        e_num_P = abs(float(P_ex) - row["P_tag_num"]) / float(P_ex)
        e_num_Phi = abs(float(PhiH_ex) - row["PhiH_num"]) / float(PhiH_ex)
        max_steady_rel_err = max(max_steady_rel_err, e_P, e_Phi)
        max_steady_num_err = max(max_steady_num_err, e_num_P, e_num_Phi)
        # Identity check: mean_k == 1 / (1 - P_ex)
        id_res = float(abs(mean_k - flint.arb(1) / (flint.arb(1) - P_ex)))
        assert id_res < 1e-75
        steady_certs.append({
            "f": float(f),
            "P_tag": arb_enclosure(P_ex),
            "Phi_H": arb_enclosure(PhiH_ex),
            "Phi_L": arb_enclosure(PhiL_ex),
            "mean_k_ge1": arb_enclosure(mean_k),
            "T_H": arb_enclosure(TH_ex),
            "var_K": arb_enclosure(var_K),
            "cpp_exact_rel_err": max(e_P, e_Phi),
            "cpp_num_rel_err": max(e_num_P, e_num_Phi),
            "geom_identity_res": id_res,
        })
    # Exact saturation ceilings f -> inf
    ceil_P = g / (g + slow)
    ceil_PhiH = g / slow
    ceil_k = flint.arb(1) + g / slow

    # 2. Cross-check 2 representative non-autonomous reservoir ODE cases against 80-dps mpmath
    res_xcheck = []
    max_res_cpp_err = 0.0
    for idx in (0, 1, 4):
        c = cpp["reservoir_cases"][idx]
        y_mp = verify_reservoir_ode_mp(c["a0"], 0.7, 0.08, c["loss"], c["slow"], c["split"], steps=1200)
        tag_mp = y_mp[4] + y_mp[5] + y_mp[6] + y_mp[7]
        hf_mp = y_mp[8]
        lf_mp = y_mp[9]
        mass_res_mp = abs((y_mp[0] + y_mp[1] + y_mp[2] + y_mp[3] + tag_mp) - mp.mpf(1))
        assert mass_res_mp < mp.mpf("1e-70")
        e_hf = abs(float(hf_mp) - c["high_flux"]) / float(hf_mp)
        e_tg = abs(float(tag_mp) - c["tagged_sum"]) / float(tag_mp)
        e_lf = abs(float(lf_mp) - c["low_flux"]) / float(lf_mp)
        max_res_cpp_err = max(max_res_cpp_err, e_hf, e_tg, e_lf)
        res_xcheck.append({
            "idx": idx,
            "split": c["split"],
            "high_flux_mp": mp.nstr(hf_mp, 20),
            "tagged_sum_mp": mp.nstr(tag_mp, 20),
            "low_flux_mp": mp.nstr(lf_mp, 20),
            "cpp_rel_err_hf": e_hf,
            "cpp_rel_err_tag": e_tg,
            "cpp_rel_err_lf": e_lf,
            "mp_mass_res": float(mass_res_mp),
            "legacy_split500_err_hf": c["legacy_split500_err_hf"],
            "legacy_split500_err_tag": c["legacy_split500_err_tag"],
        })

    # 3. Theorem 2: Exact neutron-budget doubling-cycle ceiling k_max(Ye) for Z0=28 (78Ni), Ap=299 (306/299Rf)
    Z0 = flint.arb(28)
    Ap = flint.arb(299)
    budget_rows = []
    for ye_s in ("0.01", "0.02", "0.03", "0.05", "0.07", "0.10", "0.15", "0.18"):
        Ye = flint.arb(ye_s)
        ratio = Z0 / (Ap * Ye)
        kmax = arb_log2(ratio)
        # Verify 2^kmax * Ap * Ye / Z0 == 1
        chk = float(abs((flint.arb(2) ** kmax) * Ap * Ye / Z0 - flint.arb(1)))
        assert chk < 1e-75
        budget_rows.append({
            "Ye": float(Ye),
            "Yn0": float(flint.arb(1) - flint.arb(78) * Ye / Z0),
            "Yn_over_Ys": float((flint.arb(1) - flint.arb(78) * Ye / Z0) / (Ye / Z0)),
            "two_pow_kmax": arb_enclosure(ratio),
            "k_max": arb_enclosure(kmax),
            "identity_res": chk,
        })

    # 4. Theorem 3: Exact Fisher/VIF identifiability separating Z_p = 96 (lower) vs Z_p = 108 (superheavy)
    vif_rows = []
    for ym in ("symmetric", "asymmetric_shell", "broad_super_asym"):
        wL = build_yield_kernel_arb(ym, 96)
        wH = build_yield_kernel_arb(ym, 108)
        m = compute_fisher_vif(wL, wH)
        m["yield_model"] = ym
        m["Zp_low"] = 96
        m["Zp_high"] = 108
        vif_rows.append(m)

    # Also cross-kernel overlap (same parent Zp=104 under symmetric vs asymmetric_shell)
    w_sym_104 = build_yield_kernel_arb("symmetric", 104)
    w_asy_104 = build_yield_kernel_arb("asymmetric_shell", 104)
    cross_104 = compute_fisher_vif(w_sym_104, w_asy_104)

    # 5. Theorem 3: Arrhenius barrier-wall multiplication factors at Teff = 0.65 MeV
    Teff = flint.arb("0.65")
    barrier_rows = []
    for dbf_s in ("-1.5", "-1.0", "-0.5", "0.5", "1.0", "1.5"):
        dbf = flint.arb(dbf_s)
        mult = (-dbf / Teff).exp()
        barrier_rows.append({"dBf_MeV": float(dbf), "rate_mult": arb_enclosure(mult)})

    # 6. Audit C++17 reduced reaction-network conservation, ON/OFF bias, and Roederer+ 2023 signature
    net_by_name = {r["name"]: r for r in cpp["network_runs"]}
    max_baryon_dyn = max(r["baryon_err_dyn"] for r in cpp["network_runs"])
    max_baryon_fin = max(r["baryon_err_final"] for r in cpp["network_runs"])
    max_charge_err = max(r["charge_err_fiss_step"] for r in cpp["network_runs"])
    assert max_baryon_dyn < 1e-12, f"baryon_dyn={max_baryon_dyn}"
    assert max_baryon_fin < 1e-12, f"baryon_fin={max_baryon_fin}"
    assert max_charge_err < 1e-12, f"charge_err={max_charge_err}"

    # Verify ON/OFF comparison vs tagged-flow (true no-superheavy-fission OFF control!)
    on_off_rows = []
    for tr in ("cold_tidal", "mid_dynamical", "disk_wind"):
        on = net_by_name[f"{tr}_base"]
        off = net_by_name[f"{tr}_shn_off"]
        assert off["phi_high_total"] == 0.0, f"{tr} OFF phi_high_total={off['phi_high_total']}"
        assert off["phi_high_post_sf"] == 0.0, f"{tr} OFF phi_high_post_sf={off['phi_high_post_sf']}"
        assert off["X_tag2_final"] == 0.0, f"{tr} OFF X_tag2_final={off['X_tag2_final']}"
        d_Ru = on["X_RuRhPdAg_total"] - off["X_RuRhPdAg_total"]
        d_Eu = on["X_EuPt_total"] - off["X_EuPt_total"]
        d_La = on["X_La_total"] - off["X_La_total"]
        d_P2 = on["X_peak2_total"] - off["X_peak2_total"]
        d_P3 = on["X_peak3_total"] - off["X_peak3_total"]
        d_Yn = on["Yn_freeze"] - off["Yn_freeze"]
        # L1 elemental difference over Z = 26..92
        on_tot = [on["X_elem_tag0"][i] + on["X_elem_tag1"][i] + on["X_elem_tag2"][i] for i in range(67)]
        off_tot = [off["X_elem_tag0"][i] + off["X_elem_tag1"][i] + off["X_elem_tag2"][i] for i in range(67)]
        l1_onoff = sum(abs(on_tot[i] - off_tot[i]) for i in range(67))
        l1_bias = sum(abs((on_tot[i] - off_tot[i]) - on["X_elem_tag2"][i]) for i in range(67))
        on_off_rows.append({
            "trajectory": tr,
            "phi_high_on": on["phi_high_total"],
            "phi_high_post_sf_off": off["phi_high_post_sf"],
            "X_tag2_final_on": on["X_tag2_final"],
            "X_tag2_final_off": off["X_tag2_final"],
            "d_RuRhPdAg_onoff": d_Ru,
            "X_RuRhPdAg_tag2": on["X_RuRhPdAg_tag2"],
            "d_EuPt_onoff": d_Eu,
            "X_EuPt_tag2": on["X_EuPt_tag2"],
            "d_La_onoff": d_La,
            "d_peak2_onoff": d_P2,
            "d_peak3_onoff": d_P3,
            "d_Yn_freeze": d_Yn,
            "L1_elem_onoff": l1_onoff,
            "L1_bias_onoff_minus_tag2": l1_bias,
            "tag2_over_onoff_Ru_ratio": (on["X_RuRhPdAg_tag2"] / d_Ru) if abs(d_Ru) > 1e-12 else None,
        })

    # Verify exact robustness metrics across cold_tidal sensitivities (CV = std/mean)
    ct_keys = [k for k in net_by_name if k.startswith("cold_tidal_") and k != "cold_tidal_shn_off"]
    def cv(vals):
        mu = sum(vals) / len(vals)
        if mu == 0:
            return None
        var = sum((v - mu) ** 2 for v in vals) / len(vals)
        return math.sqrt(var) / mu

    def rng_ratio(vals):
        lo = min(vals)
        hi = max(vals)
        return (hi / lo) if lo > 0 else None

    obs_metrics = {}
    for label, fn in [
        ("phi_high_total", lambda r: r["phi_high_total"]),
        ("phi_low_total", lambda r: r["phi_low_total"]),
        ("X_tag2_final", lambda r: r["X_tag2_final"]),
        ("X_Zge104_freeze", lambda r: r["X_Zge104_freeze"]),
        ("X_peak2_over_peak3", lambda r: r["X_peak2_total"] / r["X_peak3_total"]),
        ("X_RuRhPdAg_over_EuPt", lambda r: r["X_RuRhPdAg_total"] / r["X_EuPt_total"]),
        ("X_La_total", lambda r: r["X_La_total"]),
        ("X_act_over_EuPt", lambda r: r["X_act_total"] / r["X_EuPt_total"]),
        ("doubling_factor", lambda r: r["doubling_factor"]),
    ]:
        vals = [fn(net_by_name[k]) for k in ct_keys]
        obs_metrics[label] = {
            "n": len(vals),
            "min": min(vals),
            "max": max(vals),
            "mean": sum(vals) / len(vals),
            "cv": cv(vals),
            "max_over_min": rng_ratio(vals),
        }

    # Verify exact path_A convexity -> non-negative prompt neutrons across all Zp in [88, 118]
    pA = cpp["path_A"]
    min_nu = 999
    max_nu = -999
    for Zp in range(88, 119):
        for z1 in range(26, Zp - 26 + 1):
            z2 = Zp - z1
            nu = pA[Zp - 26] - pA[z1 - 26] - pA[z2 - 26]
            min_nu = min(min_nu, nu)
            max_nu = max(max_nu, nu)
    assert min_nu >= 0, f"negative nu_n={min_nu}"

    # 7. Audit published-input 7,613-nuclide tagged-flow network (Point 2)
    if not NUC_JSON.exists():
        raise SystemExit(f"Missing {NUC_JSON}; run nuclide_rprocess_solver first")
    nuc = json.loads(NUC_JSON.read_text(encoding="utf-8"))
    assert len(nuc["runs"]) == 21, f"expected 21 nuclide runs, got {len(nuc['runs'])}"
    nuc_by_name = {r["name"]: r for r in nuc["runs"]}
    nuc_max_berr = max(r["max_baryon_err"] for r in nuc["runs"])
    nuc_max_terr = max(r["max_tag_sum_err"] for r in nuc["runs"])
    nuc_min_neg = min(r["max_neg_Y"] for r in nuc["runs"])
    assert nuc_max_berr < 1e-8, f"nuclide baryon err={nuc_max_berr}"
    assert nuc_max_terr < 1e-9, f"nuclide tag err={nuc_max_terr}"
    assert nuc_min_neg >= 0.0, f"nuclide negative Y={nuc_min_neg}"

    nuc_on_off = []
    for tr in ("rosswog2012", "wu2016_0052", "wu2016_0092", "bovard2017_492"):
        on = nuc_by_name[f"{tr}_base"]
        off = nuc_by_name[f"{tr}_shn_off"]
        assert off["phi_high_total"] == 0.0, f"{tr} OFF phi_high_total={off['phi_high_total']}"
        assert off["X_tag2_final"] == 0.0, f"{tr} OFF X_tag2_final={off['X_tag2_final']}"
        on_t = [on["X_elem_tag0"][i] + on["X_elem_tag1"][i] + on["X_elem_tag2"][i] for i in range(67)]
        off_t = [off["X_elem_tag0"][i] + off["X_elem_tag1"][i] + off["X_elem_tag2"][i] for i in range(67)]
        nuc_on_off.append({
            "trajectory": tr,
            "phi_high_on": on["phi_high_total"],
            "X_tag2_on": on["X_tag2_final"],
            "d_RuRhPdAg_onoff": on["X_RuRhPdAg_total"] - off["X_RuRhPdAg_total"],
            "X_RuRhPdAg_tag2": on["X_RuRhPdAg_tag2"],
            "d_EuPt_onoff": on["X_EuPt_total"] - off["X_EuPt_total"],
            "X_EuPt_tag2": on["X_EuPt_tag2"],
            "L1_elem_onoff": sum(abs(on_t[i] - off_t[i]) for i in range(67)),
            "L1_bias_onoff_minus_tag2": sum(abs((on_t[i] - off_t[i]) - on["X_elem_tag2"][i]) for i in range(67)),
        })

    nrk = [k for k in nuc_by_name if k.startswith("rosswog2012_") and k != "rosswog2012_shn_off"]
    nuc_robust = {}
    for label, fn in [
        ("phi_high_total", lambda r: r["phi_high_total"]),
        ("phi_low_total", lambda r: r["phi_low_total"]),
        ("X_tag2_final", lambda r: r["X_tag2_final"]),
        ("max_X_Zge104", lambda r: r["max_X_Zge104"]),
        ("X_RuRhPdAg_over_EuPt", lambda r: r["X_RuRhPdAg_total"] / r["X_EuPt_total"]),
        ("X_La_total", lambda r: r["X_La_total"]),
        ("X_EuPt_total", lambda r: r["X_EuPt_total"]),
        ("X_peak2_over_peak3", lambda r: r["X_peak2_total"] / r["X_peak3_total"]),
        ("X_act_over_EuPt", lambda r: r["X_act_total"] / r["X_EuPt_total"]),
        ("doubling_1s", lambda r: r["doubling_1s"]),
    ]:
        vals = [fn(nuc_by_name[k]) for k in nrk]
        nuc_robust[label] = {
            "n": len(vals),
            "min": min(vals),
            "max": max(vals),
            "mean": sum(vals) / len(vals),
            "cv": cv(vals),
            "max_over_min": rng_ratio(vals),
        }
    ch_vals = [nuc_by_name[k]["phi_high_total"] for k in ("rosswog2012_cH_0p1", "rosswog2012_base", "rosswog2012_cH_10", "rosswog2012_cH_100")]
    nuc_ch_sat_rel = (max(ch_vals) - min(ch_vals)) / nuc_by_name["rosswog2012_base"]["phi_high_total"]
    nuc_z111_112_max = max(r["flux_by_Zp"][27] + r["flux_by_Zp"][28] for r in nuc["runs"])

    return {
        "schema": "pc2007-arb/1",
        "flint_version": flint.__version__,
        "mpmath_version": mp.__version__,
        "dps": 80,
        "arb_digits": 50,
        "max_steady_exact_rel_err": max_steady_rel_err,
        "max_steady_num_rel_err": max_steady_num_err,
        "max_reservoir_cpp_rel_err": max_res_cpp_err,
        "max_network_baryon_err_dyn": max_baryon_dyn,
        "max_network_baryon_err_final": max_baryon_fin,
        "max_network_charge_err": max_charge_err,
        "prompt_nu_range": {"min": min_nu, "max": max_nu},
        "steady_ceilings": {
            "P_tag_lim": arb_enclosure(ceil_P),
            "Phi_H_lim": arb_enclosure(ceil_PhiH),
            "mean_k_lim": arb_enclosure(ceil_k),
        },
        "steady_drive_certs": steady_certs,
        "reservoir_mp_xcheck": res_xcheck,
        "neutron_budget_kmax": budget_rows,
        "fisher_vif_96_vs_108": vif_rows,
        "cross_kernel_sym_vs_asy_104": cross_104,
        "barrier_wall_mult_Teff_0p65": barrier_rows,
        "on_off_vs_tagged": on_off_rows,
        "cold_tidal_robustness": obs_metrics,
        "nuclide_net_max_baryon_err": nuc_max_berr,
        "nuclide_net_max_tag_sum_err": nuc_max_terr,
        "nuclide_net_min_neg_Y": nuc_min_neg,
        "nuclide_cH_saturation_rel": nuc_ch_sat_rel,
        "nuclide_flux_Z111_112_max": nuc_z111_112_max,
        "nuclide_on_off_vs_tagged": nuc_on_off,
        "nuclide_rosswog_robustness": nuc_robust,
    }


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    doc = compute_certification()
    if mode == "--build":
        OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
        print(
            f"ARB_CERT_BUILT dps={doc['dps']} arb={doc['arb_digits']} "
            f"res_err={doc['max_reservoir_cpp_rel_err']:.2e} "
            f"steady_ex={doc['max_steady_exact_rel_err']:.2e} "
            f"baryon={doc['max_network_baryon_err_final']:.2e} "
            f"charge={doc['max_network_charge_err']:.2e}"
        )
    elif mode == "--verify":
        if not OUT_JSON.exists():
            raise SystemExit(f"Missing {OUT_JSON}")
        saved = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        if saved != doc:
            raise SystemExit("ARB_CERT_MISMATCH")
        assert doc["max_reservoir_cpp_rel_err"] < 1e-8
        assert doc["max_steady_exact_rel_err"] < 1e-14
        print(
            f"ARB_CERT_OK dps={doc['dps']} arb={doc['arb_digits']} "
            f"res_err={doc['max_reservoir_cpp_rel_err']:.2e} "
            f"steady_ex={doc['max_steady_exact_rel_err']:.2e} "
            f"baryon={doc['max_network_baryon_err_final']:.2e} "
            f"charge={doc['max_network_charge_err']:.2e}"
        )
    else:
        raise SystemExit(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
