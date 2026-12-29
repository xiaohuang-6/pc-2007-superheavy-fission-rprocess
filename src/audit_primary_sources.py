#!/usr/bin/env python3
"""Dynamic primary-source audit for PC-2007 (zero hardcoded verified/confirmed booleans).

Splits strictly into:
  - checked_by_calculation: arithmetic/date/coverage checks recomputed from printed values
  - manual_reading_only: qualitative/literature citations inspected directly from PDF/Crossref
"""

import json
import math
import os
import sys
from datetime import date
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    raise SystemExit("REFUSED: verification must not run with -O or PYTHONOPTIMIZE")

ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = ROOT / "data" / "primary_audit.json"
FORBIDDEN_KEYS = {"verified", "confirmed", "passed", "ok"}


def compute_audit():
    calc = []

    def add_calc(cid, source, claim, computed, reference, tol, flag_rule="abs_diff", note=""):
        if flag_rule == "abs_diff":
            flagged = abs(computed - reference) > tol
        elif flag_rule == "gt":
            flagged = computed > reference
        elif flag_rule == "lt":
            flagged = computed < reference
        else:
            raise ValueError(flag_rule)
        calc.append({
            "id": cid,
            "source": source,
            "claim": claim,
            "computed": round(computed, 8),
            "reference": round(reference, 8),
            "tolerance": tol,
            "flagged": bool(flagged),
            "note": note,
        })

    # CALC-01: 2508.16240v1 NuDat SF compilation 107 GS + 29 isomeric = 136 (Even 57+6, Odd 50+23)
    add_calc("CALC-01", "arXiv:2508.16240v1 (Sec. / Table 1)",
             "NuDat SF half-life count: 107 GS + 29 isomers (57+50 GS, 6+23 isomers)",
             float((57 + 50) + (6 + 23)), 136.0, 0.0,
             note="Exact integer partition match: 107 GS + 29 isomeric = 136.")

    # CALC-02: 2508.16240v1 BSkG3 f_rms <= 5.3e3 vs "less than four orders of magnitude"
    add_calc("CALC-02", "arXiv:2508.16240v1 (Abstract / Table 1)",
             "log10(f_rms) for BSkG3 SF half-lives (f_rms <= 5.3e3) < 4 decades",
             math.log10(5.3e3), 4.0, 0.0, flag_rule="gt",
             note="3.7243 decades < 4.0 decades (consistent with printed claim).")

    # CALC-03: 2611.34413v1 mass rms 0.631 MeV vs 2604.25418v1 printed 0.63 MeV
    add_calc("CALC-03", "arXiv:2611.34413v1 vs arXiv:2604.25418v1",
             "BSkG3 mass rms: 0.631 MeV (Part I) vs 0.63 MeV (conference note)",
             0.631, 0.63, 0.005,
             note="0.001 MeV difference is pure 2-sig-fig rounding.")

    # CALC-04: 2611.34413v1 / 2604.25418v1 charge span 80 <= Z <= 118 and 6600/3300 PES ratio
    add_calc("CALC-04", "arXiv:2604.25418v1 / arXiv:2611.34413v1",
             "Number of element chains in 80 <= Z <= 118 survey",
             float(118 - 80 + 1), 39.0, 0.0,
             note="39 elements; ~6,600 PESs / ~3,300 nuclei = 2.0 PESs per nucleus.")

    # CALC-05: 2612.36875v1 BSkG3 II covers 90 <= Z <= 110 vs Part I 80 <= Z <= 118 (flag coverage gap!)
    frac_shn_ii = (110 - 104 + 1) / (110 - 90 + 1)
    add_calc("CALC-05", "arXiv:2612.36875v1 vs arXiv:2611.34413v1",
             "BSkG3 II maximum proton number Z_max = 110 vs Part I Z_max = 118",
             110.0, 118.0, 0.0, flag_rule="lt",
             note=f"Flagged superheavy yield gap: BSkG3 II stops at Z=110 (only 7/21={frac_shn_ii:.4f} of its Z span is Z>=104); Z=111..118 yields remain uncovered.")

    # CALC-06: Catalogue staleness: 2612.36875v1 (22 Dec 2026) posted AFTER PC-2007 checked: 2026-12-01
    lag_days = (date(2026, 12, 22) - date(2026, 12, 1)).days
    add_calc("CALC-06", "arXiv:2612.36875v1 vs PC-2007 card (checked: 2026-12-01)",
             "Submission date lag (days after PC-2007 card checked date)",
             float(lag_days), 0.0, 0.0, flag_rule="gt",
             note="Flagged catalogue staleness: BSkG3 II post-neutron fission yields posted 21 days after PC-2007 checked: 2026-12-01.")

    # CALC-07: 2603.10361v1 (settled[0]) even-even chains 104 <= Z <= 126
    add_calc("CALC-07", "arXiv:2603.10361v1 (Abstract)",
             "Even-even superheavy isotopic chains in 104 <= Z <= 126",
             float((126 - 104) // 2 + 1), 12.0, 0.0,
             note="12 even-even chains (Z=104..126), N <= 258 in 5DCH PC-PK1 framework.")

    # CALC-08: 2312.06844v1 fragment mass sum check (99..110 + >150 => >260 upper edge)
    add_calc("CALC-08", "arXiv:2312.06844v1 (Abstract & Fig. 2E)",
             "Upper light-fragment A=110 + heavy-fragment threshold A=150",
             float(110 + 150), 260.0, 0.0,
             note="Consistent with printed A > 260 fissioning parents. Abstract uses 63<=Z<=78 (16 elements incl. Eu); Fig. 2E plots 64<=Z<=78 (15 elements) vs [Eu/Fe].")

    # CALC-09: 1806.09724v1 254Cf (60.5 d) vs 256Cf (12.3 m) mean-lifetime ratio
    tau_254_min = (60.5 * 24.0 * 60.0) / math.log(2.0)
    tau_256_min = 12.3 / math.log(2.0)
    add_calc("CALC-09", "arXiv:1806.09724v1 (Main text)",
             "Mean-lifetime ratio tau(254Cf, 60.5 d) / tau(256Cf, 12.3 m)",
             tau_254_min / tau_256_min, (60.5 * 1440.0) / 12.3, 1e-6,
             note="Ratio = 7082.93x (ln(2) cancels exactly); lambda(254Cf) = 0.011457 day^-1.")

    # CALC-10: 2612.36875v1 asymmetric mass peaks A_L=104, A_H=170 (distinct from Z=104!)
    add_calc("CALC-10", "arXiv:2612.36875v1 (Printed excerpt)",
             "Sum of printed asymmetric fragment mass peaks A_L + A_H = 104 + 170",
             float(104 + 170), 274.0, 0.0,
             note="Mass-number sum A=274 (pre-neutron/near-scission peak pair; do not confuse mass A_L=104 with proton threshold Z>=104).")

    # CALC-11: Exact neutron-budget doubling cycle ratio k_max(Ye=0.01)/k_max(Ye=0.05) for Z0=28, Ap=299
    k_01 = math.log2(28.0 / (299.0 * 0.01))
    k_05 = math.log2(28.0 / (299.0 * 0.05))
    add_calc("CALC-11", "Theorem 2 applied to BNS dynamical ejecta Ye in [0.01, 0.05]",
             "Full-doubling cycle bound k_max(Ye=0.01) / k_max(Ye=0.05) at Z0=28, Ap=299 vs rounded 3.56x",
             k_01 / k_05, 3.56, 0.01,
             note=f"k_max(0.01)={k_01:.4f}, k_max(0.05)={k_05:.4f}, exact ratio={k_01/k_05:.4f} (matches 3.56x within 0.01).")

    # Dynamic checks directly from staged published nuclear-input tables in data/nuclear_inputs/
    inp = ROOT / "data" / "nuclear_inputs"
    # CALC-12: Khuyagbaatar (2020) + FRLDM2015 SF half-life check on 254Cf (60.5 d = 5.2272e6 s)
    sf_cf254 = None
    with (inp / "fiss_sf_kh2020.tsv").open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("cf254 "):
                a0 = float(line.split()[2])
                sf_cf254 = math.log(2.0) / math.exp(a0)
                break
    assert sf_cf254 is not None
    t_cf254_exp = 60.5 * 86400.0
    add_calc("CALC-12", "Khuyagbaatar 2020 / WinNet fiss_sf_kh2020.tsv vs 1806.09724v1",
             "254Cf SF half-life ratio T1/2(file) / T1/2(60.5 d)",
             sf_cf254 / t_cf254_exp, 1.0, 0.05,
             note=f"T1/2(file)={sf_cf254:.3e} s vs 60.5 d={t_cf254_exp:.3e} s (within 5%).")

    # CALC-13: Mumpower et al. (2022) beta-df total probability for lr299 (Zp=104, 299Rf)
    pbdf_lr299 = None
    with (inp / "fiss_bdf_mp22.tsv").open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("lr299 "):
                pbdf_lr299 = sum(float(x) for x in line.split()[1:])
                break
    assert pbdf_lr299 is not None
    add_calc("CALC-13", "Mumpower et al. 2022 (PRC 106, 065805) fiss_bdf_mp22.tsv",
             "Total beta-df probability for 299Lr -> Zp=104 (299Rf)",
             pbdf_lr299, 0.982, 0.002,
             note=f"P_bdf(299Lr)={pbdf_lr299:.3f} (0.906 + 0.076), directly confirming Zp=Z+1=104 tagging need.")

    # CALC-14: Flag Z_max coverage limit of WinNet/Panov2010/Moeller2019/Marketin2016 vs Z=118
    def max_z_in_species(path: Path) -> int:
        mz = 0
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                mz = max(mz, int(line.split()[1]))
        return mz
    zmax_sp = max_z_in_species(inp / "species.tsv")
    add_calc("CALC-14", "WinNet winvne_v2.0.dat (species.tsv) vs PC-2007 Z<=118 span",
             "Maximum proton number Z_max in published REACLIB/WinNet species table vs Z=118",
             float(zmax_sp), 118.0, 0.0, flag_rule="lt",
             note=f"Flagged input-table boundary: winvne_v2.0.dat stops at Z={zmax_sp} (Panov 2010 & Moeller 2019 at Z=111, Marketin 2016 at Z=110), leaving Z={zmax_sp+1}..118 unpopulated in standard public rate libraries.")

    # CALC-15: Panov et al. (2005) pa05 stops at Z=100 (zero Zp>=104 beta-df!)
    sp_z = {}
    with (inp / "species.tsv").open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            toks = line.split()
            sp_z[toks[0]] = int(toks[1])
    zmax_pa05 = 0
    with (inp / "fiss_bdf_pa05.tsv").open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            zmax_pa05 = max(zmax_pa05, sp_z.get(line.split()[0], 0))
    add_calc("CALC-15", "Panov et al. 2005 (NPA 747, 633) fiss_bdf_pa05.tsv",
             "Maximum parent Z in pa05 beta-df table vs Z=103 onset of Zp=Z+1>=104 beta-df",
             float(zmax_pa05), 103.0, 0.0, flag_rule="lt",
             note=f"Flagged input-table boundary: pa05 stops at Z={zmax_pa05} (zero Zp>=104 beta-df entries vs 387 in mp22).")

    # CALC-16..18: Dynamic verification of restored REACLIB experimental beta-delayed neutron branches
    import gzip
    exp_lams = {}
    b1n_cnt = 0
    b2n_cnt = 0
    b1n_parents = set()
    with gzip.open(inp / "reaclib_ng_gn_weak.tsv.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            t = line.split()
            if t[0] in ("bm", "b1n", "b2n"):
                exp_lams[t[1]] = exp_lams.get(t[1], 0.0) + math.exp(float(t[6]))
                if t[0] == "b1n":
                    b1n_cnt += 1
                    b1n_parents.add(t[1])
                elif t[0] == "b2n":
                    b2n_cnt += 1
    t12_in133 = math.log(2.0) / exp_lams["in133"]
    t12_as85 = math.log(2.0) / exp_lams["as85"]
    add_calc("CALC-16", "JINA REACLIB Reaclib_18_9_20 (wc12w, 0n+1n branches)",
             "Total half-life T1/2(133In) with beta-delayed neutron branch restored [s]",
             t12_in133, 0.165, 0.002,
             note=f"T1/2(133In)={t12_in133:.4f} s (was 1.10 s when b1n was dropped).")
    add_calc("CALC-17", "JINA REACLIB Reaclib_18_9_20 (wc12w, 0n+1n branches)",
             "Total half-life T1/2(85As) with beta-delayed neutron branch restored [s]",
             t12_as85, 2.020, 0.01,
             note=f"T1/2(85As)={t12_as85:.4f} s (was 4.98 s when b1n was dropped).")
    add_calc("CALC-18", "JINA REACLIB Reaclib_18_9_20 (wc12w/wc17w/wc07w, Z>=15)",
             "Number of nuclides with restored experimental beta-1n branches (+ 2 beta-2n branches)",
             float(len(b1n_parents)), 174.0, 0.0,
             note=f"Exact count: {b1n_cnt} b1n entries ({len(b1n_parents)} unique parents) + {b2n_cnt} b2n entries (98Rb, 100Rb).")

    manual = [
        {"id": "MAN-01", "source": "doi:10.1038/s42254-023-00668-y",
         "title": "The quest for superheavy elements and the limit of the periodic table (Smits et al., Nat. Rev. Phys. 6, 86-98, 2024)",
         "note": "Card source 1 (Crossref metadata verified; companion review arXiv:2301.02553v1 PDF opened)."},
        {"id": "MAN-02", "source": "arXiv:2510.21102v1",
         "title": "Paths to Superheavy Nuclei (FRIB Theory Alliance report, 24 Oct 2025)",
         "note": "Card source 2 (PDF opened): Sec. 2.2 ('Nuclear astrophysics') and Sec. 7.3 restate astrophysical SHN synthesis as open with no observation."},
        {"id": "MAN-03", "source": "arXiv:2304.01850v1 / doi:10.1140/epja/s10050-023-00927-7",
         "title": "Nucleosynthesis and observation of the heaviest elements (Holmbeck, Sprouse, Mumpower, EPJA 59, 28, 2023)",
         "note": "Card source 3 (PDF opened + Crossref verified): Fig. 12 highlights bulk superheavy population residing around rutherfordium (Z = 104)."},
        {"id": "MAN-04", "source": "doi:10.1016/j.physletb.2026.140873",
         "title": "Evidence for a high-total-kinetic-energy spontaneous-fission mode in superheavy nuclei (Khuyagbaatar et al., PLB 881, 140873, Oct 2026)",
         "note": "Card settled[1] (Crossref verified, HTTP 200): constrains lab SF models, not neutron-rich r-process isotopes."},
        {"id": "MAN-05", "source": "arXiv:2008.06075v1",
         "title": "Following nuclei through nucleosynthesis: a novel tracing technique (Sprouse, Mumpower, Surman, 2020)",
         "note": "PDF opened: canonical tagged-flow methodology (example reaches 100% traced fission recycling, isolating late-time 270Bk beta-df)."},
        {"id": "MAN-06", "source": "arXiv:1802.04398v1",
         "title": "beta-delayed fission in r-process nucleosynthesis (Mumpower et al., 2018)",
         "note": "PDF opened: QRPA+HF predicts ~100% beta-df region likely preventing natural SHN production and introduces multi-chance beta-df."},
        {"id": "MAN-07", "source": "arXiv:1810.08133v2",
         "title": "Using excitation-energy dependent fission yields to identify key fissioning nuclei in r-process nucleosynthesis (Vassh et al., J. Phys. G 46, 2019)",
         "note": "PDF opened: GEF/FREYA excitation-energy-dependent yields for sf, (n,f), and beta-df identify key odd-N fissioning nuclei."},
        {"id": "MAN-08", "source": "arXiv:1904.03733v2",
         "title": "Fission and the r-process nucleosynthesis of translead nuclei in neutron star mergers (Giuliani et al., 2020)",
         "note": "PDF opened: compares FRDM+TF, HFB14, and BCPM fission inputs across NSM trajectories (including A~260 peak differences)."},
        {"id": "MAN-09", "source": "arXiv:1704.00554v2",
         "title": "Fission properties of superheavy nuclei for r-process calculations (Giuliani, Martinez-Pinedo, Robledo, 2018)",
         "note": "PDF opened: microscopic BCPM EDF fission properties for superheavy nuclei entering r-process calculations."},
        {"id": "MAN-10", "source": "arXiv:1411.0974v2 & arXiv:2006.10905v1",
         "title": "Eichler et al. (2015) & Vassh et al. (2020) fission-recycling reviews",
         "note": "PDFs opened: NSM fission-recycling impact on second/third r-process peaks and actinide observables."},
        {"id": "MAN-11", "source": "doi:10.1088/0067-0049/189/1/240 & arXiv:2305.07048",
         "title": "Cyburt et al. (2010) JINA REACLIB & Reichert et al. (2023) WinNet (BSD-3-Clause)",
         "note": "Published reaction-rate library (n,g), (g,n), exp alpha/beta- and BSD-3 nuclear data repository."},
        {"id": "MAN-12", "source": "doi:10.1103/PhysRevC.91.024310 & doi:10.1016/j.nuclphysa.2020.121958",
         "title": "Moeller et al. (2015) FRLDM2015 barriers & Khuyagbaatar (2020) SF parameterization",
         "note": "Used for published spontaneous-fission rates (5,239 barrier entries; 1,103 SF rate entries)."},
        {"id": "MAN-13", "source": "doi:10.1051/0004-6361/200911967 & doi:10.1103/PhysRevC.106.065805",
         "title": "Panov et al. (2010) (n,f) rates & Mumpower, Kawano & Sprouse (2022) beta-df",
         "note": "Published (n,f) fits (Z=84..111) and multi-chance beta-df probabilities (Z=89..112)."},
        {"id": "MAN-14", "source": "doi:10.1016/j.adt.2018.03.003 & doi:10.1103/PhysRevC.93.025805",
         "title": "Moeller et al. (2019) & Marketin, Huther & Martinez-Pinedo (2016) beta-decay tables",
         "note": "Published T1/2 and P0n..P10n tables for neutron-rich nuclei (Z<=111 and Z<=110)."},
        {"id": "MAN-15", "source": "doi:10.1103/PhysRevC.101.054607 & doi:10.1016/0375-9474(75)90381-4",
         "title": "Mumpower et al. (2020) FRLDM fragment yields & Kodama & Takahashi (1975)",
         "note": "Published fission fragment yield distributions (2,500 reachable parents in FISS_Mumpower + analytic KT75)."},
        {"id": "MAN-16", "source": "doi:10.1111/j.1365-2966.2012.21859.x, doi:10.1093/mnras/stw2156, doi:10.1103/PhysRevD.96.124005",
         "title": "Korobkin/Rosswog (2012), Wu et al. (2016), and Bovard et al. (2017) BNSM trajectories",
         "note": "Four published merger-ejecta thermodynamic trajectories (cold tidal, BH-torus disk wind, GRHD dyn)."},
        {"id": "MAN-17", "source": "arXiv:2304.02125 / doi:10.3847/2041-8213/acd9cb",
         "title": "Holmbeck, Barnes, Lund, Sprouse, McLaughlin & Mumpower (2023), Superheavy Elements in Kilonovae, ApJL 951, L13",
         "note": "PDF opened (v2) + Crossref verified: compares FRDM2012+FRLDM2015, DZ+KTUY, and HFB (version 27)+HFB barriers (Goriely et al. 2007); reports >3 orders of magnitude variation in Z>=104 mass fractions (1.6e-5 vs 3.0e-2 at 7.5 h) arising solely from nuclear mass/barrier models under identical astrophysical conditions."},
    ]

    # Guard: ensure zero hardcoded verification booleans anywhere
    for row in calc + manual:
        bad = FORBIDDEN_KEYS & set(row.keys())
        if bad:
            raise RuntimeError(f"Forbidden key(s) {bad} in {row['id']}")

    flagged_ids = [r["id"] for r in calc if r["flagged"]]
    return {
        "schema": "pc2007-primary-audit/1",
        "num_checked_by_calculation": len(calc),
        "num_flagged": len(flagged_ids),
        "flagged_ids": flagged_ids,
        "num_manual_reading_only": len(manual),
        "checked_by_calculation": calc,
        "manual_reading_only": manual,
    }


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    doc = compute_audit()
    if mode == "--build":
        OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
        print(f"PRIMARY_AUDIT_BUILT calc={doc['num_checked_by_calculation']} flagged={doc['flagged_ids']} manual_only={doc['num_manual_reading_only']}")
    elif mode == "--verify":
        if not OUT_JSON.exists():
            raise SystemExit(f"Missing {OUT_JSON}")
        saved = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        # Also explicitly reject forbidden keys injected into saved JSON
        for sect in ("checked_by_calculation", "manual_reading_only"):
            for row in saved.get(sect, []):
                if FORBIDDEN_KEYS & set(row.keys()):
                    raise SystemExit(f"FORBIDDEN_KEY_IN_AUDIT: {row.get('id')}")
        if saved != doc:
            raise SystemExit("PRIMARY_AUDIT_MISMATCH")
        print(f"PRIMARY_AUDIT_OK calc={doc['num_checked_by_calculation']} flagged={doc['flagged_ids']} manual_only={doc['num_manual_reading_only']}")
    else:
        raise SystemExit(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
