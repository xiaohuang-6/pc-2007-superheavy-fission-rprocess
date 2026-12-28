#!/usr/bin/env python3
"""Read-only audit of the archived 4-shard (2048-replica) exploratory toy runs for PC-2007.

--build reads the local archived JSON shards (not redistributed) and writes compact,
path-free statistics to data/legacy_audit.json.
--verify validates data/legacy_audit.json self-consistently in clean clones without
requiring access to the external archive.
"""

import json
import math
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    raise SystemExit("REFUSED: verification must not run with -O or PYTHONOPTIMIZE")

ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = ROOT / "data" / "legacy_audit.json"


def _legacy_dir() -> Path:
    val = os.environ.get("PC2007_LEGACY_DIR", "").strip()
    if not val:
        raise SystemExit("PC2007_LEGACY_DIR must be set for --build (external archive is not redistributed)")
    return Path(val)


def rk4_reference(a0, loss, slow, split, steps=8000, gamma=0.7, tau=0.08):
    dt = 1.0 / steps
    y = [1.0] + [0.0] * 9  # m0[4], m1[4], high_flux, low_flux
    for i in range(steps):
        def rhs(t, s):
            a = a0 * math.exp(-t / tau)
            g = gamma * a
            d = [0.0] * 10
            for tag in (0, 1):
                o = tag * 4
                mS, mL, mH = s[o], s[o + 1], s[o + 2]
                d[o] += -a * mS + loss * mL
                d[o + 1] += a * mS - (loss + g + slow) * mL
                d[o + 2] += g * mL - (split + slow) * mH
                d[o + 3] += slow * (mL + mH)
                d[4] += split * mH
                d[8] += split * mH
                d[9] += loss * mL
            return d
        t = i * dt
        k1 = rhs(t, y)
        k2 = rhs(t + 0.5 * dt, [y[j] + 0.5 * dt * k1[j] for j in range(10)])
        k3 = rhs(t + 0.5 * dt, [y[j] + 0.5 * dt * k2[j] for j in range(10)])
        k4 = rhs(t + dt, [y[j] + dt * k3[j] for j in range(10)])
        y = [y[j] + (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]) for j in range(10)]
    return y


def legacy_split(a0, loss, slow, split, steps=500, gamma=0.7, tau=0.08):
    dt = 1.0 / steps
    m = [[1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0]]
    heavy = 0.0
    light = 0.0
    for j in range(1, steps + 1):
        a = a0 * math.exp(-((j - 0.5) / steps) / tau)
        gain = gamma * a
        old = [list(m[0]), list(m[1])]
        for tag in (0, 1):
            u = old[tag][0] * (-math.expm1(-dt * a))
            gls = loss + slow + gain
            v = old[tag][1] * (-math.expm1(-dt * gls)) / gls
            ss = split + slow
            w = old[tag][2] * (-math.expm1(-dt * ss)) / ss
            m[tag][0] += loss * v - u
            m[tag][1] += u - v * gls
            m[tag][2] += gain * v - w * ss
            m[tag][3] += slow * (v + w)
            m[1][0] += split * w
            heavy += split * w
            light += loss * v
    return m[0] + m[1] + [heavy, light]


def build():
    shards = []
    rep_samples = []
    total_replicas = 0
    total_mass_violations = 0
    total_ineq_violations = 0
    total_high_mismatch = 0
    max_mass_err = 0.0
    max_high_mismatch = 0.0
    max_split_err_hf = 0.0
    max_split_rel_err_hf = 0.0
    max_split_err_tag = 0.0
    max_split_err_lf = 0.0
    rng_paired_check = []

    legacy_dir = _legacy_dir()
    for sh in range(4):
        p = legacy_dir / f"results_{sh}.json"
        data = json.loads(p.read_text(encoding="utf-8"))
        reps = data["replicas"]
        total_replicas += len(reps)
        hl_vals = sorted(set(r["heavy_loss"] for r in reps))
        rng_paired_check.append((reps[0]["low_loss"], reps[0]["freeze"], reps[0]["drive"], reps[0]["ye"]))
        sum_lf = sum(r["low_flux"] for r in reps) / len(reps)
        sum_hf = sum(r["high_flux"] for r in reps) / len(reps)
        sum_tg = sum(sum(r["tagged"]) for r in reps) / len(reps)
        sum_k = sum(r["high_flux"] / sum(r["tagged"]) for r in reps) / len(reps)
        max_k = max(r["high_flux"] / sum(r["tagged"]) for r in reps)
        sum_mH = sum(r["high"][2] for r in reps) / len(reps)
        sum_mR_t = sum(r["tagged"][3] for r in reps) / len(reps)
        sum_mR_u = sum(r["untagged"][3] for r in reps) / len(reps)
        sh_max_split = 0.0
        sh_max_rel = 0.0

        for idx, r in enumerate(reps):
            u, t = r["untagged"], r["tagged"]
            m_err = abs(sum(u) + sum(t) - 1.0)
            if m_err > max_mass_err:
                max_mass_err = m_err
            if m_err > 1e-8:
                total_mass_violations += 1
            if r["high_flux"] < sum(t) - 1e-9:
                total_ineq_violations += 1
            hm = abs((u[2] + t[2]) - r["high"][2])
            if hm > max_high_mismatch:
                max_high_mismatch = hm
            if hm > 1e-8:
                total_high_mismatch += 1
            # Audit operator-splitting discrepancy on first 12 replicas per shard (48 total)
            if idx < 12:
                a0 = 120.0 * r["drive"]
                lg = legacy_split(a0, r["low_loss"], r["freeze"], r["heavy_loss"], steps=500)
                rf = rk4_reference(a0, r["low_loss"], r["freeze"], r["heavy_loss"], steps=4000)
                e_hf = abs(lg[8] - rf[8])
                rel_hf = e_hf / rf[8] if rf[8] > 0 else 0.0
                e_tg = abs(sum(lg[4:8]) - sum(rf[4:8]))
                e_lf = abs(lg[9] - rf[9])
                sh_max_split = max(sh_max_split, e_hf)
                sh_max_rel = max(sh_max_rel, rel_hf)
                max_split_err_hf = max(max_split_err_hf, e_hf)
                max_split_rel_err_hf = max(max_split_rel_err_hf, rel_hf)
                max_split_err_tag = max(max_split_err_tag, e_tg)
                max_split_err_lf = max(max_split_err_lf, e_lf)
                if idx == 0:
                    rep_samples.append({
                        "shard": sh,
                        "replica": idx,
                        "heavy_loss": r["heavy_loss"],
                        "low_loss": r["low_loss"],
                        "freeze": r["freeze"],
                        "drive": r["drive"],
                        "ye": r["ye"],
                        "archive_high_flux": r["high_flux"],
                        "archive_tagged_sum": sum(t),
                        "archive_low_flux": r["low_flux"],
                        "replayed_split500_hf": lg[8],
                        "replayed_rk4_hf": rf[8],
                        "replayed_split500_tag": sum(lg[4:8]),
                        "replayed_rk4_tag": sum(rf[4:8]),
                        "replayed_split500_lf": lg[9],
                        "replayed_rk4_lf": rf[9],
                        "split_vs_rk4_abs_hf": e_hf,
                        "split_vs_rk4_rel_hf": rel_hf,
                    })

        shards.append({
            "shard": sh,
            "n_replicas": len(reps),
            "heavy_loss_values": hl_vals,
            "mean_low_flux": sum_lf,
            "mean_high_flux": sum_hf,
            "mean_tagged_sum": sum_tg,
            "ratio_mean_hf_to_tagged": sum_hf / sum_tg,
            "mean_per_replica_k_ge1": sum_k,
            "max_per_replica_k_ge1": max_k,
            "mean_mH_end": sum_mH,
            "mean_mR_tagged": sum_mR_t,
            "mean_mR_untagged": sum_mR_u,
            "max_split_err_hf_sample12": sh_max_split,
            "max_split_rel_err_hf_sample12": sh_max_rel,
        })

    # Verify whether RNG draws are paired (common random numbers) across shards
    paired_crn = (len(set(rng_paired_check)) == 1)

    doc = {
        "schema": "pc2007-legacy-audit/1",
        "total_shards": 4,
        "total_replicas": total_replicas,
        "mass_violations_gt_1e8": total_mass_violations,
        "high_flux_lt_tagged_violations": total_ineq_violations,
        "high_endpoint_mismatch_gt_1e8": total_high_mismatch,
        "max_mass_err": max_mass_err,
        "max_high_endpoint_mismatch": max_high_mismatch,
        "paired_common_random_numbers_across_shards": paired_crn,
        "sample48_max_split500_err_hf": max_split_err_hf,
        "sample48_max_split500_rel_err_hf": max_split_rel_err_hf,
        "sample48_max_split500_err_tag": max_split_err_tag,
        "sample48_max_split500_err_lf": max_split_err_lf,
        "structural_defects": [
            "O(dt) diagonal operator-splitting step error relative to coupled continuous 8-state ODE",
            "Non-paired RNG streams across heavy_loss={0.5, 1.5, 4.5, 13.5} shards (no CRN pairing)",
            "Single-mass 1->1 recycling omits binary fragment doubling (nu_f=2) and prompt neutrons (nu_n)",
            "Exogenous capture drive a(t) ignores self-consistent neutron-economy depletion",
            "Zero nuclide/element resolution, zero fragment mass-splitting kernel, zero beta-df/SF/nf split, zero post-freeze-out decay",
        ],
        "shards": shards,
        "representative_replays": rep_samples,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    print(
        f"LEGACY_AUDIT_BUILT rows={total_replicas} mass_viol={total_mass_violations} "
        f"ineq_viol={total_ineq_violations} crn_paired={paired_crn} "
        f"max_split_rel={max_split_rel_err_hf:.4e}"
    )


def verify():
    if not OUT_JSON.exists():
        raise SystemExit(f"Missing {OUT_JSON}")
    doc = json.loads(OUT_JSON.read_text(encoding="utf-8"))
    assert doc["total_shards"] == 4
    assert doc["total_replicas"] == 2048
    assert doc["mass_violations_gt_1e8"] == 0
    assert doc["high_flux_lt_tagged_violations"] == 0
    assert doc["high_endpoint_mismatch_gt_1e8"] == 0
    assert doc["paired_common_random_numbers_across_shards"] is False
    # Independently recompute all 4 representative shard-0-index replays from scratch!
    for s in doc["representative_replays"]:
        a0 = 120.0 * s["drive"]
        lg = legacy_split(a0, s["low_loss"], s["freeze"], s["heavy_loss"], steps=500)
        rf = rk4_reference(a0, s["low_loss"], s["freeze"], s["heavy_loss"], steps=4000)
        assert abs(lg[8] - s["replayed_split500_hf"]) < 1e-13
        assert abs(rf[8] - s["replayed_rk4_hf"]) < 1e-13
        assert abs(lg[8] - s["archive_high_flux"]) < 1e-7
        assert abs(sum(lg[4:8]) - s["archive_tagged_sum"]) < 1e-7
        assert abs(abs(lg[8] - rf[8]) - s["split_vs_rk4_abs_hf"]) < 1e-13
    # Verify monotone parent-depletion signature across heavy_loss shards (mean mH_end falls strictly)
    mH = [sh["mean_mH_end"] for sh in doc["shards"]]
    assert all(mH[i] > mH[i + 1] for i in range(3)), f"expected decreasing mH_end, got {mH}"
    print(
        f"LEGACY_AUDIT_OK rows={doc['total_replicas']} replays={len(doc['representative_replays'])}/4 "
        f"max_split_rel={doc['sample48_max_split500_rel_err_hf']:.4e} "
        f"crn_paired={doc['paired_common_random_numbers_across_shards']}"
    )


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    if mode == "--build":
        build()
    elif mode == "--verify":
        verify()
    else:
        raise SystemExit(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
