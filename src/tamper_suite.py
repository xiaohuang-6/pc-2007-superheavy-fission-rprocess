#!/usr/bin/env python3
"""26 adversarial math/physics, schema, and manifest SHA-256 tamper tests for PC-2007."""

import copy
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    raise SystemExit("REFUSED: verification must not run with -O or PYTHONOPTIMIZE")

ROOT = Path(__file__).resolve().parent.parent


def _run_py(script: Path, args):
    return subprocess.run(
        [sys.executable, "-B", str(script)] + list(args),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )


def _check_reject(name, fn, results):
    rejected = False
    reason = ""
    try:
        rejected, reason = fn()
    except Exception as exc:
        rejected = True
        reason = f"exc:{type(exc).__name__}"
    results.append((name, rejected, reason))
    if not rejected:
        raise RuntimeError(f"TAMPER TEST NOT REJECTED: {name} ({reason})")


def _clone_data(tmp: Path):
    shutil.copytree(ROOT / "src", tmp / "src")
    (tmp / "data").mkdir(parents=True, exist_ok=True)
    for item in (ROOT / "data").iterdir():
        if item.name == "nuclear_inputs":
            (tmp / "data" / item.name).symlink_to(item)
        elif item.is_file():
            shutil.copy2(item, tmp / "data" / item.name)
    shutil.copy2(ROOT / "manifest.json", tmp / "manifest.json")


def run_suite():
    results = []

    def tamper_json_run(rel_json: str, mutator, verifier_rel: str):
        def _fn():
            with tempfile.TemporaryDirectory() as td:
                tmp = Path(td)
                _clone_data(tmp)
                p = tmp / rel_json
                d = json.loads(p.read_text(encoding="utf-8"))
                mutator(d)
                p.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")
                pr = _run_py(tmp / verifier_rel, ["--verify"])
                return (pr.returncode != 0, f"rc={pr.returncode}")
        return _fn

    def tamper_manifest(mutator):
        def _fn():
            with tempfile.TemporaryDirectory() as td:
                tmp = Path(td)
                _clone_data(tmp)
                mutator(tmp)
                pr = _run_py(tmp / "src/build_manifest.py", ["--verify"])
                return (pr.returncode != 0, f"rc={pr.returncode}")
        return _fn

    # --- 1..5: Symbolic proof tampering ---
    _check_reject("T01_sym_flip_all_zero_false",
                  tamper_json_run("data/symbolic_proofs.json", lambda d: d.update({"all_zero_residual": False}), "src/exact_symbolic_proofs.py"), results)
    _check_reject("T02_sym_corrupt_PhiH_formula",
                  tamper_json_run("data/symbolic_proofs.json", lambda d: d["closed_forms"].update({"Phi_H_inf": "g*f/(s*(f+g+l+s))"}), "src/exact_symbolic_proofs.py"), results)
    _check_reject("T03_sym_corrupt_Ptag_formula",
                  tamper_json_run("data/symbolic_proofs.json", lambda d: d["closed_forms"].update({"P_tag_inf": "g*f/(g*f+s*(f+g+l+s))"}), "src/exact_symbolic_proofs.py"), results)
    _check_reject("T04_sym_corrupt_check_residual",
                  tamper_json_run("data/symbolic_proofs.json", lambda d: d["checks"][0].update({"residual": "1"}), "src/exact_symbolic_proofs.py"), results)
    _check_reject("T05_sym_drop_check_entry",
                  tamper_json_run("data/symbolic_proofs.json", lambda d: d["checks"].pop(), "src/exact_symbolic_proofs.py"), results)

    # --- 6..13: Arb + C++17 physics tampering ---
    _check_reject("T06_cpp_corrupt_high_flux",
                  tamper_json_run("data/cpp_results.json", lambda d: d["reservoir_cases"][0].update({"high_flux": d["reservoir_cases"][0]["high_flux"] + 1e-4}), "src/arb_certify.py"), results)
    _check_reject("T07_cpp_corrupt_tagged_sum",
                  tamper_json_run("data/cpp_results.json", lambda d: d["reservoir_cases"][0].update({"tagged_sum": d["reservoir_cases"][0]["tagged_sum"] * 1.001}), "src/arb_certify.py"), results)
    _check_reject("T08_cpp_corrupt_steady_exact_Ptag",
                  tamper_json_run("data/cpp_results.json", lambda d: d["steady_drive"]["rows"][0].update({"P_tag_exact": 0.5}), "src/arb_certify.py"), results)
    _check_reject("T09_cpp_violate_baryon_dyn",
                  tamper_json_run("data/cpp_results.json", lambda d: d["network_runs"][0].update({"baryon_err_dyn": 1e-6}), "src/arb_certify.py"), results)
    _check_reject("T10_cpp_violate_baryon_final",
                  tamper_json_run("data/cpp_results.json", lambda d: d["network_runs"][0].update({"baryon_err_final": 1e-6}), "src/arb_certify.py"), results)
    _check_reject("T11_cpp_violate_charge_err",
                  tamper_json_run("data/cpp_results.json", lambda d: d["network_runs"][0].update({"charge_err_fiss_step": 1e-6}), "src/arb_certify.py"), results)
    _check_reject("T12_cpp_corrupt_path_A_convexity",
                  tamper_json_run("data/cpp_results.json", lambda d: d["path_A"].__setitem__(104 - 26, 200), "src/arb_certify.py"), results)
    _check_reject("T13_arb_corrupt_kmax_budget",
                  tamper_json_run("data/arb_certified.json", lambda d: d["neutron_budget_kmax"][0]["k_max"].update({"lo": 9.9}), "src/arb_certify.py"), results)

    # --- 14..18: Legacy audit tampering ---
    _check_reject("T14_leg_false_crn_claim",
                  tamper_json_run("data/legacy_audit.json", lambda d: d.update({"paired_common_random_numbers_across_shards": True}), "src/audit_legacy.py"), results)
    _check_reject("T15_leg_corrupt_replay_hf",
                  tamper_json_run("data/legacy_audit.json", lambda d: d["representative_replays"][0].update({"replayed_rk4_hf": 0.99}), "src/audit_legacy.py"), results)
    _check_reject("T16_leg_corrupt_replica_count",
                  tamper_json_run("data/legacy_audit.json", lambda d: d.update({"total_replicas": 1024}), "src/audit_legacy.py"), results)
    _check_reject("T17_leg_hide_ineq_violation",
                  tamper_json_run("data/legacy_audit.json", lambda d: d.update({"high_flux_lt_tagged_violations": 1}), "src/audit_legacy.py"), results)
    _check_reject("T18_leg_invert_parent_depletion",
                  tamper_json_run("data/legacy_audit.json", lambda d: d["shards"][0].update({"mean_mH_end": 0.001}), "src/audit_legacy.py"), results)

    # --- 19..22: Primary-source audit tampering ---
    _check_reject("T19_pri_corrupt_calc_value",
                  tamper_json_run("data/primary_audit.json", lambda d: d["checked_by_calculation"][0].update({"computed": 999999.0}), "src/audit_primary_sources.py"), results)
    _check_reject("T20_pri_corrupt_discrepancy_flag",
                  tamper_json_run("data/primary_audit.json", lambda d: d["checked_by_calculation"][0].update({"flagged": not d["checked_by_calculation"][0]["flagged"]}), "src/audit_primary_sources.py"), results)
    _check_reject("T21_pri_inject_hardcoded_verified_key",
                  tamper_json_run("data/primary_audit.json", lambda d: d["checked_by_calculation"][0].update({"verified": True}), "src/audit_primary_sources.py"), results)
    _check_reject("T22_pri_drop_manual_entry",
                  tamper_json_run("data/primary_audit.json", lambda d: d["manual_reading_only"].pop(), "src/audit_primary_sources.py"), results)

    # --- 23..26: Manifest SHA-256 & optimize-mode tampering ---
    _check_reject("T23_manifest_bitflip_data",
                  tamper_manifest(lambda tmp: (tmp / "data/cpp_results.json").write_bytes((tmp / "data/cpp_results.json").read_bytes() + b" ")), results)
    _check_reject("T24_manifest_extra_untracked_file",
                  tamper_manifest(lambda tmp: (tmp / "data/rogue.json").write_text("{}", encoding="utf-8")), results)
    _check_reject("T25_manifest_missing_file",
                  tamper_manifest(lambda tmp: (tmp / "data/symbolic_proofs.json").unlink()), results)
    def _opt_test():
        pr = subprocess.run([sys.executable, "-O", "-B", str(ROOT / "src/exact_symbolic_proofs.py"), "--verify"],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        return (pr.returncode != 0, f"rc={pr.returncode}")
    _check_reject("T26_python_minus_O_refused", _opt_test, results)

    # --- 27..30: Published-input nuclide network tampering ---
    _check_reject("T27_nuc_off_nonzero_phi_high",
                  tamper_json_run("data/nuclide_results.json", lambda d: d["runs"][1].update({"phi_high_total": 1e-6}), "src/arb_certify.py"), results)
    _check_reject("T28_nuc_off_nonzero_tag2",
                  tamper_json_run("data/nuclide_results.json", lambda d: d["runs"][1].update({"X_tag2_final": 1e-4}), "src/arb_certify.py"), results)
    _check_reject("T29_nuc_violate_baryon_err",
                  tamper_json_run("data/nuclide_results.json", lambda d: d["runs"][0].update({"max_baryon_err": 1e-4}), "src/arb_certify.py"), results)
    _check_reject("T30_nuc_violate_tag_sum_err",
                  tamper_json_run("data/nuclide_results.json", lambda d: d["runs"][0].update({"max_tag_sum_err": 1e-4}), "src/arb_certify.py"), results)

    print(f"TAMPER_TESTS_REJECTED={len(results)}/{len(results)}")


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    if mode != "--verify":
        raise SystemExit(f"Unknown mode: {mode}")
    run_suite()


if __name__ == "__main__":
    main()
