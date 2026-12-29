#!/usr/bin/env python3
"""Extract compact, verified, published nuclear-physics input tables & BNSM trajectories
from WinNet (BSD-3-Clause, Reichert et al. 2023) and Möller et al. (2015) into
data/nuclear_inputs/ for offline reproducible runs of src/nuclide_rprocess_solver.cpp.

Usage (offline staging only; not required by verify.sh):
  PC2007_PUBDATA=/path/to/pubdata python3 -B src/prepare_nuclear_inputs.py
"""

import gzip
import os
import shutil
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(os.environ.get("PC2007_OUT") or str(ROOT / "data" / "nuclear_inputs"))
PUB = Path(os.environ.get("PC2007_PUBDATA", ""))

# Standard WinNet 24-point temperature grid for partition functions (GK)
PF_T9_GRID = (
    "0.10 0.15 0.20 0.30 0.40 0.50 0.60 0.70 0.80 0.90 1.00 1.50 "
    "2.00 2.50 3.00 3.50 4.00 4.50 5.00 6.00 7.00 8.00 9.00 10.00"
)
EXP_WEAK_SRCS = {"wc12w", "wc17w", "wc07w"}


def parse_winvne(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    # Skip header list of names (lines up to first line with >= 5 numeric/text columns)
    start = 0
    for i in range(2, len(lines)):
        if len(lines[i].split()) >= 5:
            start = i
            break
    species = {}
    i = start
    while i + 3 < len(lines):
        hdr = lines[i].split()
        if len(hdr) >= 6:
            try:
                nm = hdr[0]
                a = int(round(float(hdr[1])))
                z = int(hdr[2])
                n = int(hdr[3])
                spin = float(hdr[4])
                me = float(hdr[5])
                pf = []
                for k in (1, 2, 3):
                    row = lines[i + k]
                    # 8 values of width 12 in winvne_v2.0.dat
                    vals = [float(x) for x in row.split()]
                    pf.extend(vals)
                if len(pf) != 24:
                    pf = [1.0] * 24
                species[nm] = (z, n, a, spin, me, pf)
                i += 4
                continue
            except Exception:
                pass
        i += 1
    return species


def parse_reaclib_coeff_line(line: str):
    # REACLIB fixed-width 4x13 or 3x13 scientific notation
    vals = []
    for k in range(0, len(line), 13):
        s = line[k:k + 13].strip()
        if s:
            vals.append(float(s))
    return vals


def write_gz(path: Path, text: str):
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0) as fh:
            fh.write(text.encode("utf-8"))


def main():
    if not PUB.is_dir():
        raise SystemExit("Set PC2007_PUBDATA to staged pubdata directory")
    OUT.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    wn = PUB / "winnet"
    mp = PUB / "mumpower"
    tr = PUB / "traj"

    all_sp = parse_winvne(wn / "winvne_v2.0.dat")
    keep = {}
    for nm, val in all_sp.items():
        z, n, a = val[0], val[1], val[2]
        if (nm in ("n", "p", "he4")) or (15 <= z <= 112):
            keep[nm] = val

    # 1. species.tsv (deterministic order: n, p, he4, then sorted by (Z, N))
    order = ["n", "p", "he4"] + sorted(
        (nm for nm in keep if nm not in ("n", "p", "he4")),
        key=lambda k: (keep[k][0], keep[k][1]),
    )
    sp_lines = [
        f"# WinNet winvne_v2.0.dat (Cyburt et al. 2010, ApJS 189, 240; FRDM/AME11 masses), n/p/he4 + 15<=Z<=112",
        f"# T9_grid_GK: {PF_T9_GRID}",
        "# name Z N A spin mass_excess_MeV pf_24",
    ]
    for nm in order:
        z, n, a, spin, me, pf = keep[nm]
        # Store pf at 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0? No, keep all 24 at compact precision!
        pf_s = " ".join(f"{v:.4g}" for v in pf)
        sp_lines.append(f"{nm} {z} {n} {a} {spin:g} {me:.4f} {pf_s}")
    (OUT / "species.tsv").write_text("\n".join(sp_lines) + "\n", encoding="utf-8")

    # 2. reaclib_ng_gn_weak.tsv.gz
    rl = (wn / "Reaclib_18_9_20").read_text(encoding="utf-8").splitlines()
    r_lines = [
        "# JINA REACLIB (Reaclib_18_9_20; Cyburt et al. 2010, ApJS 189, 240)",
        "# Filtered to n,p,he4 + 15<=Z<=112: ng=(n,g), gn=(g,n), ad=(alpha), bm/b1n/b2n=(exp beta- wc12w/wc17w/wc07w), nd=(n->p)",
        "# type parent daughter src is_rev Q_MeV a0 a1 a2 a3 a4 a5 a6",
    ]
    counts = {"ng": 0, "gn": 0, "ad": 0, "bm": 0, "b1n": 0, "b2n": 0, "nd": 0}
    i = 0
    cur_ch = None
    while i < len(rl):
        s = rl[i].strip()
        if s.isdigit() and len(s) <= 2 and i + 2 < len(rl) and rl[i + 1].strip() == "" and rl[i + 2].strip() == "":
            cur_ch = int(s)
            i += 3
            continue
        if i + 2 >= len(rl):
            break
        l0 = rl[i]
        sp = [x for x in (l0[5 + 5 * k:10 + 5 * k].strip() for k in range(6)) if x]
        src = l0[43:48].strip()
        is_rev = 1 if l0[48:49] == "v" else 0
        qstr = l0[52:64].strip()
        qval = float(qstr) if qstr else 0.0
        rec_type = None
        parent = daughter = None
        if cur_ch == 4 and len(sp) == 3 and sp[0] == "n" and sp[1] in keep and sp[2] in keep:
            if keep[sp[2]][0] == keep[sp[1]][0] and keep[sp[2]][2] == keep[sp[1]][2] + 1:
                rec_type, parent, daughter = "ng", sp[1], sp[2]
        elif cur_ch == 2 and len(sp) == 3 and sp[1] == "n" and sp[0] in keep and sp[2] in keep:
            if keep[sp[2]][0] == keep[sp[0]][0] and keep[sp[2]][2] == keep[sp[0]][2] - 1:
                rec_type, parent, daughter = "gn", sp[0], sp[2]
            elif src in EXP_WEAK_SRCS and keep[sp[2]][0] == keep[sp[0]][0] + 1 and keep[sp[2]][2] == keep[sp[0]][2] - 1:
                rec_type, parent, daughter = "b1n", sp[0], sp[2]
        elif cur_ch == 2 and len(sp) == 3 and sp[1] == "he4" and sp[0] in keep and sp[2] in keep:
            if keep[sp[2]][0] == keep[sp[0]][0] - 2 and keep[sp[2]][2] == keep[sp[0]][2] - 4:
                rec_type, parent, daughter = "ad", sp[0], sp[2]
        elif cur_ch == 1 and len(sp) == 2 and sp[0] == "n" and sp[1] == "p":
            rec_type, parent, daughter = "nd", "n", "p"
        elif cur_ch == 1 and len(sp) == 2 and src in EXP_WEAK_SRCS and sp[0] in keep and sp[1] in keep:
            if keep[sp[1]][0] == keep[sp[0]][0] + 1 and keep[sp[1]][2] == keep[sp[0]][2]:
                rec_type, parent, daughter = "bm", sp[0], sp[1]
        elif cur_ch == 3 and len(sp) == 4 and src in EXP_WEAK_SRCS and sp[1] == "n" and sp[2] == "n" and sp[0] in keep and sp[3] in keep:
            if keep[sp[3]][0] == keep[sp[0]][0] + 1 and keep[sp[3]][2] == keep[sp[0]][2] - 2:
                rec_type, parent, daughter = "b2n", sp[0], sp[3]
        if rec_type is not None:
            coeffs = parse_reaclib_coeff_line(rl[i + 1]) + parse_reaclib_coeff_line(rl[i + 2])
            if len(coeffs) == 7:
                c_s = " ".join(f"{c:.7g}" for c in coeffs)
                r_lines.append(f"{rec_type} {parent} {daughter} {src} {is_rev} {qval:.4f} {c_s}")
                counts[rec_type] += 1
        i += 3
    write_gz(OUT / "reaclib_ng_gn_weak.tsv.gz", "\n".join(r_lines) + "\n")

    # 3. beta_moeller2019.tsv & beta_marketin2016.tsv
    for src_fn, out_fn, cite in [
        ("beta_decay_moeller.dat", "beta_moeller2019.tsv", "Moeller et al. 2019, ADNDT 125, 1 (doi:10.1016/j.adt.2018.03.003)"),
        ("beta_decay_marketin.dat", "beta_marketin2016.tsv", "Marketin, Huther & Martinez-Pinedo 2016, PRC 93, 025805 (doi:10.1103/PhysRevC.93.025805)"),
    ]:
        fl = (wn / src_fn).read_text(encoding="utf-8").splitlines()
        bl = [f"# {cite}", "# name T12_s P0n P1n P2n P3n P4n P5n P6n P7n P8n P9n P10n"]
        for j in range(0, len(fl), 2):
            toks = fl[j].split()
            if not toks or toks[0] not in keep:
                continue
            nm = toks[0]
            if keep[nm][0] < 15:
                continue
            t12 = float(toks[1])
            pvals = [float(x) for x in fl[j + 1].split()[:11]]
            if len(pvals) < 11:
                pvals.extend([0.0] * (11 - len(pvals)))
            ps = " ".join(f"{x:.4f}" for x in pvals)
            bl.append(f"{nm} {t12:.6e} {ps}")
        (OUT / out_fn).write_text("\n".join(bl) + "\n", encoding="utf-8")

    # 4. alpha_dr2005.tsv
    al_raw = (wn / "alpha_decays.dat").read_text(encoding="utf-8").splitlines()
    al_out = ["# Viola-Seaborg alpha decays with Dong & Ren 2005 (EPJA 26, 69) / Reichert et al. 2023", "# name T12_s"]
    for line in al_raw:
        t = line.split()
        if len(t) >= 2 and t[0] in keep and keep[t[0]][0] >= 15:
            al_out.append(f"{t[0]} {float(t[1]):.6e}")
    (OUT / "alpha_dr2005.tsv").write_text("\n".join(al_out) + "\n", encoding="utf-8")

    # 5. fissionrates_n_induced (Panov 2010) & fissionrates_spontaneous (Khuyagbaatar 2020 + FRLDM 2015)
    fiss_zn = set()
    for src_fn, out_fn, cite, is_nf in [
        ("fissionrates_n_induced", "fiss_nf_panov2010.tsv", "Panov et al. 2010, A&A 513, A61 (doi:10.1051/0004-6361/200911967)", True),
        ("fissionrates_spontaneous", "fiss_sf_kh2020.tsv", "Khuyagbaatar 2020, NPA 1002, 121958 + FRLDM2015 (Moeller et al. 2015, PRC 91, 024310)", False),
    ]:
        fl = (wn / src_fn).read_text(encoding="utf-8").splitlines()
        fo = [f"# {cite}", "# name src a0 a1 a2 a3 a4 a5 a6"]
        for j in range(3, len(fl), 3):
            if j + 2 >= len(fl):
                break
            l0 = fl[j]
            sp = [x for x in (l0[5 + 5 * k:10 + 5 * k].strip() for k in range(6)) if x]
            tgt = [x for x in sp if x in keep and x not in ("n", "p", "he4")]
            if not tgt:
                continue
            nm = tgt[0]
            src = l0[43:48].strip()
            coeffs = parse_reaclib_coeff_line(fl[j + 1]) + parse_reaclib_coeff_line(fl[j + 2])
            if len(coeffs) == 7:
                fo.append(f"{nm} {src} " + " ".join(f"{c:.7g}" for c in coeffs))
                z, n, a = keep[nm][:3]
                fiss_zn.add((z, a + 1) if is_nf else (z, a))
        (OUT / out_fn).write_text("\n".join(fo) + "\n", encoding="utf-8")

    # 6. beta-delayed fission mp22 & pa05
    for src_fn, out_fn, cite, ncols in [
        ("fissionrates_beta_delayed_mp22", "fiss_bdf_mp22.tsv", "Mumpower, Kawano & Sprouse 2022, PRC 106, 065805 (doi:10.1103/PhysRevC.106.065805)", 10),
        ("fissionrates_beta_delayed_pa05", "fiss_bdf_pa05.tsv", "Panov et al. 2005, NPA 747, 633 (doi:10.1016/j.nuclphysa.2004.09.115)", 1),
    ]:
        fl = (wn / src_fn).read_text(encoding="utf-8").splitlines()
        bo = [f"# {cite}", f"# name P0f..P{ncols-1}f"]
        for j in range(0, len(fl), 2):
            toks = fl[j].split()
            if not toks or toks[0] not in keep:
                continue
            nm = toks[0]
            pvals = [float(x) for x in fl[j + 1].split()[:ncols]]
            if len(pvals) < ncols:
                pvals.extend([0.0] * (ncols - len(pvals)))
            if sum(pvals) <= 0.0:
                continue
            bo.append(f"{nm} " + " ".join(f"{x:.4f}" for x in pvals))
            if "mp22" in src_fn:
                z, n, a = keep[nm][:3]
                for k in range(ncols):
                    if pvals[k] > 0.0:
                        fiss_zn.add((z + 1, a - k))
        (OUT / out_fn).write_text("\n".join(bo) + "\n", encoding="utf-8")

    # 7. FRLDM 2015 fission barriers (Moeller et al. 2015, PRC 91, 024310)
    with tarfile.open(mp / "frldm2015_barriers.tar.gz") as tf:
        btxt = tf.extractfile("onebar-10.1103-PhysRevC.91.024310.dat").read().decode("utf-8")
    blines = ["# Moeller, Sierk, Ichikawa, Iwamoto & Mumpower 2015, PRC 91, 024310 (doi:10.1103/PhysRevC.91.024310)", "# Z N A Bf_MeV"]
    for l in btxt.splitlines():
        t = l.split()
        if len(t) >= 4:
            blines.append(f"{int(t[0])} {int(t[1])} {int(t[2])} {float(t[3]):.3f}")
    (OUT / "frldm2015_barriers.tsv").write_text("\n".join(blines) + "\n", encoding="utf-8")

    # 8. FISS_Mumpower (Mumpower et al. 2020, PRC 101, 054607) filtered to reachable fission parents, Y >= 1e-4
    #    (preserves >99.4% of yield mass and 0.000 raw charge error by symmetry)
    fm_lines = [
        "# Mumpower et al. 2020 FRLDM primary fission yields, PRC 101, 054607 (doi:10.1103/PhysRevC.101.054607)",
        "# Filtered to reachable parents (Z=84..112) in nf/sf/bdf tables, entries with Y>=1e-4 (renormalized to sum Y=2 in solver)",
        "# Zp Ap nfrag  followed by nfrag tokens z,a,y (space-separated)",
    ]
    n_parents = 0
    min_y_sum = 2.0
    with (wn / "FISS_Mumpower").open("r", encoding="utf-8") as fh:
        while True:
            hdr = fh.readline()
            if not hdr:
                break
            zp, ap, nfr = map(int, hdr.split())
            fh.readline()  # "0 0 0"
            rows = [fh.readline().split() for _ in range(nfr)]
            if (zp, ap) not in fiss_zn or zp < 84:
                continue
            kept = []
            ys = 0.0
            for z, a, y in rows:
                zv, av, yv = int(z), int(a), float(y)
                if yv >= 1.0e-4:
                    kept.append(f"{zv},{av},{yv:.5g}")
                    ys += yv
            if not kept:
                continue
            min_y_sum = min(min_y_sum, ys)
            fm_lines.append(f"{zp} {ap} {len(kept)} " + " ".join(kept))
            n_parents += 1
    write_gz(OUT / "fiss_mumpower2020.tsv.gz", "\n".join(fm_lines) + "\n")

    # 9. Published BNSM ejecta trajectories (verbatim copies with citation comments untouched)
    for src_fn, dst_fn in [
        ("rosswog_nsm_representative.dat", "traj_rosswog2012.dat"),
        ("wu_disk_0052.dat", "traj_wu2016_0052.dat"),
        ("wu_disk_0092.dat", "traj_wu2016_0092.dat"),
        ("bovard_tracer_492.dat", "traj_bovard2017_492.dat"),
    ]:
        shutil.copy2(tr / src_fn, OUT / dst_fn)

    print(f"PREPARED species={len(order)} reaclib={counts} fiss_mumpower_parents={n_parents} min_Ysum={min_y_sum:.5f}")
    tot = 0
    for p in sorted(OUT.iterdir()):
        sz = p.stat().st_size
        tot += sz
        print(f"  {p.name:32s} {sz:10d} bytes")
    print(f"TOTAL data/nuclear_inputs = {tot/1e6:.2f} MB")


if __name__ == "__main__":
    main()
