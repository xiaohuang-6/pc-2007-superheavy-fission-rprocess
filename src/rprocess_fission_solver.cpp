// Independent zero-dependency ISO C++17 solver for PC-2007:
//   (1) Exact continuous-time 8-state tagged-flow ODE & cycle-resolved lineage decomposition
//       (generalizing legacy 4-reservoir model with paired CRN sweeps & splitting-error audit)
//   (2) Steady-drive asymptotic rational-law verification & parent-depletion paradox
//   (3) Reduced charge-resolved tagged-flow r-process network (Z = 26..118) with exact
//       baryon/charge conservation, fragment doubling (nu_f = 2), prompt neutrons (nu_n),
//       SF / (n,f) / beta-df channels, post-freeze-out beta/alpha/SF decay to 1 Gyr,
//       reaction-network ON/OFF comparison, and full sensitivity matrix.
//
// NOTE: This is a transparent, parameterized benchmark reaction network (NOT a full
// 8,000-nuclide microscopic SkyNet/PRISM/WinNet simulation). All assumptions are explicit.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr int kZmin = 26;
constexpr int kZmax = 118;
constexpr int kNZ = kZmax - kZmin + 1;  // 93 elements
constexpr int kZcut = 104;              // Superheavy threshold (PC-2007, upheld #4956)
constexpr int kZfmin = 88;              // Onset of lower-parent fission pool in benchmark

inline void require_ok(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "ABORT: " << msg << "\n";
        std::exit(1);
    }
}

// =============================================================================
// PART A & B: 4-reservoir continuous 8-state tagged-flow ODE & cycle decomposition
// =============================================================================
struct ResParams {
    double a0;       // 120 * drive
    double gamma;    // promotion factor (0.7 in legacy)
    double tau;      // neutron-capture e-folding timescale (0.08 in legacy)
    double loss;     // lower-parent fission rate l
    double slow;     // freeze-out rate s
    double split;    // upper-parent (Z >= 104) fission rate f
};

struct ResState {
    // 8 states: m[tag][res] with tag in {0:untagged, 1:tagged}, res in {0:S, 1:L, 2:H, 3:R}
    // plus accumulators: high_flux (total H->S), low_flux (total L->S),
    // first_pass (total untagged H->S), repeat_flux (total tagged H->S).
    std::array<double, 12> y{};
};

inline ResState res_rhs(double t, const ResState& s, const ResParams& p) {
    const double a = p.a0 * std::exp(-t / p.tau);
    const double g = p.gamma * a;
    ResState d{};
    for (int tag = 0; tag <= 1; ++tag) {
        const int off = tag * 4;
        const double mS = s.y[off + 0];
        const double mL = s.y[off + 1];
        const double mH = s.y[off + 2];
        d.y[off + 0] += -a * mS + p.loss * mL;
        d.y[off + 1] += a * mS - (p.loss + g + p.slow) * mL;
        d.y[off + 2] += g * mL - (p.split + p.slow) * mH;
        d.y[off + 3] += p.slow * (mL + mH);
        // Upper-parent fission permanently enters tagged seed m[1][0]
        d.y[4 + 0] += p.split * mH;
        d.y[8] += p.split * mH;
        d.y[9] += p.loss * mL;
        if (tag == 0) d.y[10] += p.split * mH;
        else d.y[11] += p.split * mH;
    }
    return d;
}

ResState integrate_res_rk4(const ResParams& p, int steps, double T = 1.0) {
    ResState y{};
    y.y[0] = 1.0;
    const double dt = T / steps;
    for (int i = 0; i < steps; ++i) {
        const double t = i * dt;
        const ResState k1 = res_rhs(t, y, p);
        ResState y2{};
        for (int j = 0; j < 12; ++j) y2.y[j] = y.y[j] + 0.5 * dt * k1.y[j];
        const ResState k2 = res_rhs(t + 0.5 * dt, y2, p);
        ResState y3{};
        for (int j = 0; j < 12; ++j) y3.y[j] = y.y[j] + 0.5 * dt * k2.y[j];
        const ResState k3 = res_rhs(t + 0.5 * dt, y3, p);
        ResState y4{};
        for (int j = 0; j < 12; ++j) y4.y[j] = y.y[j] + dt * k3.y[j];
        const ResState k4 = res_rhs(t + dt, y4, p);
        for (int j = 0; j < 12; ++j) {
            y.y[j] += (dt / 6.0) * (k1.y[j] + 2.0 * k2.y[j] + 2.0 * k3.y[j] + k4.y[j]);
        }
    }
    return y;
}

// Legacy operator-splitting scheme from archived exploratory script (for exact discrepancy audit)
ResState integrate_res_legacy_split(const ResParams& p, int steps, double T = 1.0) {
    double m[2][4] = {{1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}};
    double heavy = 0.0, light = 0.0, first = 0.0, repeat = 0.0;
    const double dt = T / steps;
    for (int j = 1; j <= steps; ++j) {
        const double a = p.a0 * std::exp(-((j - 0.5) / steps) / p.tau);
        const double gain = p.gamma * a;
        double old[2][4];
        for (int t = 0; t < 2; ++t)
            for (int r = 0; r < 4; ++r) old[t][r] = m[t][r];
        for (int tag = 0; tag <= 1; ++tag) {
            const double u = old[tag][0] * (-std::expm1(-dt * a));
            const double gls = p.loss + p.slow + gain;
            const double v = old[tag][1] * (-std::expm1(-dt * gls)) / gls;
            const double ss = p.split + p.slow;
            const double w = old[tag][2] * (-std::expm1(-dt * ss)) / ss;
            m[tag][0] += p.loss * v - u;
            m[tag][1] += u - v * gls;
            m[tag][2] += gain * v - w * ss;
            m[tag][3] += p.slow * (v + w);
            m[1][0] += p.split * w;
            heavy += p.split * w;
            light += p.loss * v;
            if (tag == 0) first += p.split * w;
            else repeat += p.split * w;
        }
    }
    ResState out{};
    for (int t = 0; t < 2; ++t)
        for (int r = 0; r < 4; ++r) out.y[t * 4 + r] = m[t][r];
    out.y[8] = heavy;
    out.y[9] = light;
    out.y[10] = first;
    out.y[11] = repeat;
    return out;
}

// Exact cycle-resolved lineage system m[k][res], k = 0..Kmax (total flux leaving k into k+1)
struct CycleResult {
    std::vector<double> P_ge_k;     // total mass that entered cycle >= k (cumulative)
    std::vector<double> P_exact_k;  // total mass whose final cycle count == k
    double total_flux_from_Pk = 0.0;
    double mass_sum = 0.0;
    double overflow_mass = 0.0;
};

CycleResult integrate_cycles(const ResParams& p, int Kmax, int steps, double T = 1.0) {
    const int nst = (Kmax + 1) * 4 + (Kmax + 1) + 1;  // 4 reservoirs per k, cumulative entry cum[k], overflow
    const int cum_off = (Kmax + 1) * 4;
    const int ovf_idx = cum_off + (Kmax + 1);
    std::vector<double> y(nst, 0.0), k1(nst), k2(nst), k3(nst), k4(nst), tmp(nst);
    y[0] = 1.0;

    auto rhs = [&](double t, const std::vector<double>& s, std::vector<double>& d) {
        std::fill(d.begin(), d.end(), 0.0);
        const double a = p.a0 * std::exp(-t / p.tau);
        const double g = p.gamma * a;
        for (int k = 0; k <= Kmax; ++k) {
            const int o = k * 4;
            const double mS = s[o + 0];
            const double mL = s[o + 1];
            const double mH = s[o + 2];
            d[o + 0] += -a * mS + p.loss * mL;
            d[o + 1] += a * mS - (p.loss + g + p.slow) * mL;
            d[o + 2] += g * mL - (p.split + p.slow) * mH;
            d[o + 3] += p.slow * (mL + mH);
            const double fl = p.split * mH;
            if (k < Kmax) {
                d[(k + 1) * 4 + 0] += fl;
                d[cum_off + (k + 1)] += fl;
            } else {
                d[ovf_idx] += fl;
            }
        }
    };

    const double dt = T / steps;
    for (int i = 0; i < steps; ++i) {
        const double t = i * dt;
        rhs(t, y, k1);
        for (int j = 0; j < nst; ++j) tmp[j] = y[j] + 0.5 * dt * k1[j];
        rhs(t + 0.5 * dt, tmp, k2);
        for (int j = 0; j < nst; ++j) tmp[j] = y[j] + 0.5 * dt * k2[j];
        rhs(t + 0.5 * dt, tmp, k3);
        for (int j = 0; j < nst; ++j) tmp[j] = y[j] + dt * k3[j];
        rhs(t + dt, tmp, k4);
        for (int j = 0; j < nst; ++j) {
            y[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
        }
    }

    CycleResult res;
    res.P_ge_k.assign(Kmax + 1, 0.0);
    res.P_exact_k.assign(Kmax + 1, 0.0);
    res.P_ge_k[0] = 1.0;
    for (int k = 1; k <= Kmax; ++k) res.P_ge_k[k] = y[cum_off + k];
    for (int k = 0; k <= Kmax; ++k) {
        const int o = k * 4;
        const double mk = y[o] + y[o + 1] + y[o + 2] + y[o + 3];
        res.P_exact_k[k] = mk;
        res.mass_sum += mk;
        res.total_flux_from_Pk += k * mk;
    }
    res.overflow_mass = y[ovf_idx];
    res.mass_sum += res.overflow_mass;
    return res;
}

// Steady-drive (constant a) numerical check for f -> inf parent-depletion paradox
ResState integrate_const_drive(double a, double gamma, double loss, double slow, double split,
                               double T, int steps) {
    ResState y{};
    y.y[0] = 1.0;
    const double g = gamma * a;
    auto rhs = [&](const ResState& s) {
        ResState d{};
        for (int tag = 0; tag <= 1; ++tag) {
            const int o = tag * 4;
            const double mS = s.y[o], mL = s.y[o + 1], mH = s.y[o + 2];
            d.y[o] += -a * mS + loss * mL;
            d.y[o + 1] += a * mS - (loss + g + slow) * mL;
            d.y[o + 2] += g * mL - (split + slow) * mH;
            d.y[o + 3] += slow * (mL + mH);
            d.y[4] += split * mH;
            d.y[8] += split * mH;
            d.y[9] += loss * mL;
            if (tag == 0) d.y[10] += split * mH;
            else d.y[11] += split * mH;
        }
        return d;
    };
    const double dt = T / steps;
    for (int i = 0; i < steps; ++i) {
        const ResState k1 = rhs(y);
        ResState y2{};
        for (int j = 0; j < 12; ++j) y2.y[j] = y.y[j] + 0.5 * dt * k1.y[j];
        const ResState k2 = rhs(y2);
        ResState y3{};
        for (int j = 0; j < 12; ++j) y3.y[j] = y.y[j] + 0.5 * dt * k2.y[j];
        const ResState k3 = rhs(y3);
        ResState y4{};
        for (int j = 0; j < 12; ++j) y4.y[j] = y.y[j] + dt * k3.y[j];
        const ResState k4 = rhs(y4);
        for (int j = 0; j < 12; ++j)
            y.y[j] += (dt / 6.0) * (k1.y[j] + 2.0 * k2.y[j] + 2.0 * k3.y[j] + k4.y[j]);
    }
    return y;
}

// =============================================================================
// PART D: Reduced Charge-Resolved Tagged-Flow r-Process Network (Z = 26..118)
// =============================================================================
// Convex neutron-rich r-process path mass curve: exact integer A_Z.
// Strictly satisfies A(Z1+Z2) - A(Z1) - A(Z2) >= 4 for all fissioning Zp >= 88.
inline int path_A(int Z) {
    return static_cast<int>(std::llround(2.58 * Z + 0.0025 * Z * Z + 3.5));
}

// Empirical Bethe-Weizsacker beta-stability line Z_beta(A)
inline int Z_beta_stable(int A) {
    const double denom = 1.98 + 0.0155 * std::pow(static_cast<double>(A), 2.0 / 3.0);
    return static_cast<int>(std::llround(static_cast<double>(A) / denom));
}

enum class YieldModel { Symmetric, AsymmetricShell, BroadSuperAsym };

struct YieldTable {
    // w[p][z1_idx] where p = Zp - kZfmin (supports Zp in [kZfmin, kZmax]), z1 in [kZmin, Zp - kZmin]
    std::vector<std::array<double, kNZ>> w;
};

YieldTable build_yield_table(YieldModel ym) {
    YieldTable yt;
    yt.w.resize(kZmax - kZfmin + 1);
    for (int Zp = kZfmin; Zp <= kZmax; ++Zp) {
        auto& row = yt.w[Zp - kZfmin];
        row.fill(0.0);
        const int z1_lo = kZmin;
        const int z1_hi = Zp - kZmin;
        double sum = 0.0;
        for (int z1 = z1_lo; z1 <= z1_hi; ++z1) {
            const double dz_sym = z1 - 0.5 * Zp;
            double v = 0.0;
            if (ym == YieldModel::Symmetric) {
                v = std::exp(-0.5 * (dz_sym * dz_sym) / (3.5 * 3.5));
            } else if (ym == YieldModel::AsymmetricShell) {
                // Magic heavy shell around Z_H = 52 (Te/I/Xe, N~82-88, A~138-142)
                // Complementary light fragment Z_L = Zp - 52 (e.g. Zp=96..100 -> Ru..Pd..Cd)
                const double zH = 52.0;
                const double zL = Zp - zH;
                const double sig = 2.8;
                const double g1 = std::exp(-0.5 * ((z1 - zH) / sig) * ((z1 - zH) / sig));
                const double g2 = std::exp(-0.5 * ((z1 - zL) / sig) * ((z1 - zL) / sig));
                const double gs = std::exp(-0.5 * (dz_sym / 4.0) * (dz_sym / 4.0));
                v = 0.42 * (g1 + g2) + 0.16 * gs;
            } else {
                // Broad super-asymmetric + symmetric mixture inspired by SPY/TDGCM diversity
                const double zH = 56.0;
                const double zL = Zp - zH;
                const double sig = 4.2;
                const double g1 = std::exp(-0.5 * ((z1 - zH) / sig) * ((z1 - zH) / sig));
                const double g2 = std::exp(-0.5 * ((z1 - zL) / sig) * ((z1 - zL) / sig));
                const double gs = std::exp(-0.5 * (dz_sym / 5.5) * (dz_sym / 5.5));
                v = 0.25 * (g1 + g2) + 0.50 * gs;
            }
            row[z1 - kZmin] = v;
            sum += v;
        }
        require_ok(sum > 0.0, "empty yield table row");
        for (int z1 = z1_lo; z1 <= z1_hi; ++z1) row[z1 - kZmin] /= sum;
        // Enforce exact symmetry w(z1) == w(Zp - z1)
        for (int z1 = z1_lo; z1 <= z1_hi; ++z1) {
            const int z2 = Zp - z1;
            const double avg = 0.5 * (row[z1 - kZmin] + row[z2 - kZmin]);
            row[z1 - kZmin] = avg;
            row[z2 - kZmin] = avg;
        }
    }
    return yt;
}

// Beta-decay rate along the r-process waiting-point path [s^-1]
inline double beta_rate_path(int Z, double c_beta) {
    // Base rate calibrated to give ~0.47 s to N=126 (Z=69), ~0.68 s to Z=104, and ~0.31 s
    // per fission-fragment cycle (Z=52->104), leaving active multi-cycle recycling in 2 s trajectories.
    const double base = 100.0 + 3.0 * (Z - 26);
    const double dip50 = 0.88 * std::exp(-0.5 * std::pow((Z - 28.0) / 1.8, 2));
    const double dip82 = 0.86 * std::exp(-0.5 * std::pow((Z - 48.0) / 1.7, 2));
    const double dip126 = 0.90 * std::exp(-0.5 * std::pow((Z - 69.0) / 1.9, 2));
    const double dip184 = 0.55 * std::exp(-0.5 * std::pow((Z - 98.0) / 2.2, 2));
    const double mod = std::max(0.06, 1.0 - dip50 - dip82 - dip126 - dip184);
    return c_beta * base * mod;
}

// Fission barrier surrogate B_f(Z) [MeV] for neutron-rich r-process path
// Reflects actinide double-humped shelf around Z=90-98 and steep drop above Z=100-104
// with modest island-of-stability modulation around Z=110-114.
inline double barrier_MeV(int Z, double dBf) {
    double b = 7.2;
    if (Z < 92) b = 7.2 + 0.35 * (92 - Z);
    else if (Z <= 100) b = 6.2 - 0.14 * (Z - 92) + 0.45 * std::exp(-0.5 * std::pow((Z - 96.0) / 2.0, 2));
    else if (Z <= 108) b = 5.08 - 0.38 * (Z - 100);
    else b = 2.04 + 0.9 * std::exp(-0.5 * std::pow((Z - 112.0) / 2.5, 2)) - 0.28 * (Z - 108);
    return std::max(0.4, b + dBf);
}

struct NetConfig {
    std::string name;
    double Ye0;             // initial electron fraction
    double tau_exp;         // expansion timescale [s]
    double t_dyn;           // freeze-out dynamical horizon [s]
    double dBf;             // global fission barrier shift [MeV]
    double c_high_fiss;     // extra multiplier on Z >= 104 fission rates
    double c_beta;          // beta-decay rate multiplier
    double p_bdf_max;       // peak beta-delayed fission probability near Z=100-110
    YieldModel yield_model;
    bool shn_fiss_enabled;  // true = normal network; false = comparison mode (block Z>=104 fission in dyn phase)
};

struct NetSummary {
    double phi_low_nf = 0.0, phi_low_sf = 0.0, phi_low_bdf = 0.0;
    double phi_high_nf = 0.0, phi_high_sf = 0.0, phi_high_bdf = 0.0;
    double phi_low_post_sf = 0.0, phi_high_post_sf = 0.0;
    double baryon_err_dyn = 0.0;
    double baryon_err_final = 0.0;
    double charge_err_fiss_step = 0.0;
    double Yn_freeze = 0.0;
    double Y_nuc_init = 0.0, Y_nuc_freeze = 0.0;
    double X_tag0_freeze = 0.0, X_tag1_freeze = 0.0, X_tag2_freeze = 0.0;
    double X_tag0_final = 0.0, X_tag1_final = 0.0, X_tag2_final = 0.0;
    double X_Zge104_freeze = 0.0;
    double X_RuRhPdAg_total = 0.0, X_RuRhPdAg_tag2 = 0.0;
    double X_La_total = 0.0, X_La_tag2 = 0.0;        // Z = 57..71
    double X_EuPt_total = 0.0, X_EuPt_tag2 = 0.0;    // Z = 63..78
    double X_peak2_total = 0.0, X_peak2_tag2 = 0.0;  // A = 124..136
    double X_peak3_total = 0.0, X_peak3_tag2 = 0.0;  // A = 188..202
    double X_act_total = 0.0, X_act_tag2 = 0.0;      // Z = 90, 92 surviving
    double X_PbBi_total = 0.0, X_PbBi_tag2 = 0.0;    // Z = 82, 83
    double X_H_from_n = 0.0;
    double X_He_from_alpha = 0.0;
    // Final elemental mass fractions X(Z) for Z = 1..92 (index 0 unused)
    std::array<std::array<double, 93>, 3> X_elem_final{};
    // Final mass-number fractions X(A) for A = 1..240 (index 0 unused)
    std::array<std::array<double, 241>, 3> X_iso_final{};
    // Exact dynamical flux per Zp (for Zp = 88..118)
    std::vector<double> flux_by_Zp;
};

NetSummary run_network(const NetConfig& cfg, int steps = 1500) {
    const YieldTable yt = build_yield_table(cfg.yield_model);
    std::array<int, kNZ> A{};
    for (int i = 0; i < kNZ; ++i) A[i] = path_A(kZmin + i);

    // State: 3*kNZ abundances Y[tag][i], 1 free neutron Y_n, 8 flux/accounting accumulators
    // acc: 0=low_nf, 1=low_sf, 2=low_bdf, 3=high_nf, 4=high_sf, 5=high_bdf, 6=dY_nuc, 7=beta_e
    constexpr int kBase = 3 * kNZ;
    constexpr int kYn = kBase;
    constexpr int kAcc = kBase + 1;
    constexpr int kNst = kBase + 1 + 8;
    constexpr int kFissZ = kZmax - kZfmin + 1;

    std::vector<double> y(kNst, 0.0);
    // Seed at 78Ni (Z=28, A=78)
    const int iSeed = 28 - kZmin;
    const double Yseed0 = cfg.Ye0 / 28.0;
    const double Yn0 = 1.0 - A[iSeed] * Yseed0;
    require_ok(Yn0 > 0.0, "negative initial Yn");
    y[iSeed] = Yseed0;
    y[kYn] = Yn0;

    std::vector<double> flux_Zp(kFissZ, 0.0);
    const double dt = cfg.t_dyn / steps;

    auto compute_rates = [&](double t, double Yn,
                             std::array<double, kNZ>& r_beta_surv,
                             std::array<double, kNZ>& r_bdf,
                             std::array<double, kNZ>& r_nf,
                             std::array<double, kNZ>& r_sf) {
        const double f_n = Yn / (Yn + 1.0e-3);  // freeze-out onset at Yn ~ Y_seed (~1e-3)
        // Adiabatic density/temperature factor driving neutron-induced fission rate
        const double rho_rel = std::pow(1.0 + t / cfg.tau_exp, -2.5);
        const double n_flux = (Yn / 0.8) * (0.25 + 0.75 * rho_rel);
        const double Teff = 0.65;  // MeV effective fission-barrier sensitivity scale
        for (int i = 0; i < kNZ; ++i) {
            const int Z = kZmin + i;
            const double lb = beta_rate_path(Z, cfg.c_beta);
            double pbdf = 0.0;
            if (Z >= 93 && Z <= 116) {
                // Smooth peak matching Mumpower+ 2018 beta-df region (Z ~ 96-108)
                const double env = std::exp(-0.5 * std::pow((Z - 103.0) / 5.2, 2));
                const double bf_shift = std::exp(-cfg.dBf / (1.8 * Teff));
                pbdf = std::min(0.98, cfg.p_bdf_max * env * bf_shift / (1.0 + cfg.p_bdf_max * env * (bf_shift - 1.0)));
            }
            const bool next_is_shn = (Z + 1 >= kZcut);
            const bool is_shn = (Z >= kZcut);
            const double mult_bdf = (next_is_shn ? (cfg.shn_fiss_enabled ? cfg.c_high_fiss : 0.0) : 1.0);
            const double mult_f = (is_shn ? (cfg.shn_fiss_enabled ? cfg.c_high_fiss : 0.0) : 1.0);

            if (Z >= kZfmin && Z < kZmax) {
                double eff_pbdf = std::min(0.98, pbdf * (next_is_shn && cfg.shn_fiss_enabled ? std::min(1.0, cfg.c_high_fiss) : 1.0));
                if (next_is_shn && !cfg.shn_fiss_enabled) eff_pbdf = 0.0;
                // Wait: if c_high_fiss > 1, scale pbdf odds ratio so p stays < 1
                if (next_is_shn && cfg.shn_fiss_enabled && cfg.c_high_fiss > 1.0 && pbdf > 0.0) {
                    const double odds = (pbdf / (1.0 - pbdf)) * cfg.c_high_fiss;
                    eff_pbdf = odds / (1.0 + odds);
                }
                r_bdf[i] = lb * eff_pbdf * (mult_bdf > 0.0 ? 1.0 : 0.0);
                r_beta_surv[i] = lb * (1.0 - eff_pbdf) * f_n;
            } else {
                r_bdf[i] = 0.0;
                r_beta_surv[i] = (Z < kZmax) ? lb * f_n : 0.0;
            }

            if (Z >= kZfmin) {
                const double Bf = barrier_MeV(Z, cfg.dBf);
                const double lam_nf_raw = 2.5e4 * n_flux * std::exp(-Bf / Teff);
                const double lam_sf_raw = 8.0e3 * std::exp(-Bf / 0.55);
                // Cap at 4000 s^-1 (tau=0.25 ms, >10x faster than beta_rate) to avoid explicit stiffness
                r_nf[i] = std::min(4000.0, mult_f * lam_nf_raw);
                r_sf[i] = std::min(4000.0, mult_f * lam_sf_raw);
            } else {
                r_nf[i] = 0.0;
                r_sf[i] = 0.0;
            }
        }
    };

    auto rhs = [&](double t, const std::vector<double>& s, std::vector<double>& d,
                   std::vector<double>* dflux_Zp) {
        std::fill(d.begin(), d.end(), 0.0);
        if (dflux_Zp) std::fill(dflux_Zp->begin(), dflux_Zp->end(), 0.0);
        const double Yn = std::max(0.0, s[kYn]);
        std::array<double, kNZ> rb{}, rbdf{}, rnf{}, rsf{};
        compute_rates(t, Yn, rb, rbdf, rnf, rsf);

        for (int tag = 0; tag < 3; ++tag) {
            const int o = tag * kNZ;
            for (int i = 0; i < kNZ; ++i) {
                const double yi = s[o + i];
                if (yi == 0.0) continue;
                const int Z = kZmin + i;

                // 1) Surviving beta- decay with instantaneous (n,gamma) equilibrium along path
                if (rb[i] > 0.0 && i + 1 < kNZ) {
                    const double fl = rb[i] * yi;
                    d[o + i] -= fl;
                    d[o + i + 1] += fl;
                    d[kYn] -= (A[i + 1] - A[i]) * fl;
                    d[kAcc + 7] += fl;
                }

                // 2) Spontaneous fission (Z_p = Z) and neutron-induced fission (Z_p = Z)
                const double fl_sf = rsf[i] * yi;
                const double fl_nf = rnf[i] * yi;
                if (fl_sf + fl_nf > 0.0) {
                    const int Zp = Z;
                    const int dtag = (Zp >= kZcut) ? 2 : std::max(tag, 1);
                    const int doff = dtag * kNZ;
                    const double fl = fl_sf + fl_nf;
                    d[o + i] -= fl;
                    const auto& wrow = yt.w[Zp - kZfmin];
                    double nu_avg = 0.0;
                    for (int z1 = kZmin; z1 <= Zp - kZmin; ++z1) {
                        const double wz = wrow[z1 - kZmin];
                        if (wz == 0.0) continue;
                        const int z2 = Zp - z1;
                        const int nu = A[i] - A[z1 - kZmin] - A[z2 - kZmin];
                        require_ok(nu >= 0, "negative prompt neutrons (sf/nf)");
                        d[doff + (z1 - kZmin)] += fl * wz;
                        d[doff + (z2 - kZmin)] += fl * wz;
                        nu_avg += wz * nu;
                    }
                    // SF releases nu_avg neutrons; (n,f) consumes 1 and releases nu_avg + 1 (net +nu_avg)
                    d[kYn] += fl * nu_avg;
                    if (Zp >= kZcut) {
                        d[kAcc + 3] += fl_nf;
                        d[kAcc + 4] += fl_sf;
                    } else {
                        d[kAcc + 0] += fl_nf;
                        d[kAcc + 1] += fl_sf;
                    }
                    d[kAcc + 6] += fl;
                    if (dflux_Zp) (*dflux_Zp)[Zp - kZfmin] += fl;
                }

                // 3) Beta-delayed fission: beta- turns Z -> Zp = Z+1, then fissions from Zp!
                const double fl_bdf = rbdf[i] * yi;
                if (fl_bdf > 0.0) {
                    const int Zp = Z + 1;
                    const int dtag = (Zp >= kZcut) ? 2 : std::max(tag, 1);
                    const int doff = dtag * kNZ;
                    d[o + i] -= fl_bdf;
                    const auto& wrow = yt.w[Zp - kZfmin];
                    double nu_avg = 0.0;
                    for (int z1 = kZmin; z1 <= Zp - kZmin; ++z1) {
                        const double wz = wrow[z1 - kZmin];
                        if (wz == 0.0) continue;
                        const int z2 = Zp - z1;
                        const int nu = A[i] - A[z1 - kZmin] - A[z2 - kZmin];
                        require_ok(nu >= 0, "negative prompt neutrons (bdf)");
                        d[doff + (z1 - kZmin)] += fl_bdf * wz;
                        d[doff + (z2 - kZmin)] += fl_bdf * wz;
                        nu_avg += wz * nu;
                    }
                    d[kYn] += fl_bdf * nu_avg;
                    if (Zp >= kZcut) d[kAcc + 5] += fl_bdf;
                    else d[kAcc + 2] += fl_bdf;
                    d[kAcc + 6] += fl_bdf;
                    d[kAcc + 7] += fl_bdf;
                    if (dflux_Zp) (*dflux_Zp)[Zp - kZfmin] += fl_bdf;
                }
            }
        }
    };

    // Adaptive positivity-safe RK4 integration (sub-step if stiffness/neutron depletion high)
    std::vector<double> k1(kNst), k2(kNst), k3(kNst), k4(kNst), tmp(kNst);
    std::vector<double> df1(kFissZ), df2(kFissZ), df3(kFissZ), df4(kFissZ);

    double max_baryon_err = 0.0;
    for (int step = 0; step < steps; ++step) {
        const double t0 = step * dt;
        // Choose substep count from max rate at t0
        std::array<double, kNZ> rb{}, rbdf{}, rnf{}, rsf{};
        compute_rates(t0, std::max(0.0, y[kYn]), rb, rbdf, rnf, rsf);
        double maxr = 0.0;
        double dYn_rate_num = 0.0;
        for (int i = 0; i < kNZ; ++i) {
            maxr = std::max(maxr, rb[i] + rbdf[i] + rnf[i] + rsf[i]);
            if (i + 1 < kNZ && rb[i] > 0.0) {
                const double ysum = y[i] + y[kNZ + i] + y[2 * kNZ + i];
                dYn_rate_num += (A[i + 1] - A[i]) * rb[i] * ysum;
            }
        }
        const double lam_Yn = dYn_rate_num / std::max(y[kYn], 1.0e-12);
        maxr = std::max(maxr, lam_Yn);
        const int nsub = std::max(1, std::min(256, static_cast<int>(std::ceil(maxr * dt / 0.25))));
        const double h = dt / nsub;
        for (int sub = 0; sub < nsub; ++sub) {
            const double t = t0 + sub * h;
            rhs(t, y, k1, &df1);
            for (int j = 0; j < kNst; ++j) tmp[j] = y[j] + 0.5 * h * k1[j];
            rhs(t + 0.5 * h, tmp, k2, &df2);
            for (int j = 0; j < kNst; ++j) tmp[j] = y[j] + 0.5 * h * k2[j];
            rhs(t + 0.5 * h, tmp, k3, &df3);
            for (int j = 0; j < kNst; ++j) tmp[j] = y[j] + h * k3[j];
            rhs(t + h, tmp, k4, &df4);
            for (int j = 0; j < kNst; ++j) {
                y[j] += (h / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            }
            for (int j = 0; j < kFissZ; ++j) {
                flux_Zp[j] += (h / 6.0) * (df1[j] + 2.0 * df2[j] + 2.0 * df3[j] + df4[j]);
            }
            // Verify positivity (within tiny float tolerance)
            for (int j = 0; j < kBase; ++j) require_ok(y[j] >= -1.0e-12, "negative abundance in network");
            require_ok(y[kYn] >= -1.0e-12, "negative Yn in network");
            double bsum = y[kYn];
            for (int tag = 0; tag < 3; ++tag)
                for (int i = 0; i < kNZ; ++i) bsum += A[i] * y[tag * kNZ + i];
            max_baryon_err = std::max(max_baryon_err, std::abs(bsum - 1.0));
        }
    }

    // Freeze-out summary
    NetSummary sum;
    sum.phi_low_nf = y[kAcc + 0];
    sum.phi_low_sf = y[kAcc + 1];
    sum.phi_low_bdf = y[kAcc + 2];
    sum.phi_high_nf = y[kAcc + 3];
    sum.phi_high_sf = y[kAcc + 4];
    sum.phi_high_bdf = y[kAcc + 5];
    sum.baryon_err_dyn = max_baryon_err;
    sum.Yn_freeze = std::max(0.0, y[kYn]);
    sum.Y_nuc_init = Yseed0;
    sum.flux_by_Zp = flux_Zp;

    double ynuc_f = 0.0;
    for (int tag = 0; tag < 3; ++tag) {
        double Xtag = 0.0;
        for (int i = 0; i < kNZ; ++i) {
            const double val = std::max(0.0, y[tag * kNZ + i]);
            ynuc_f += val;
            Xtag += A[i] * val;
            if (kZmin + i >= kZcut) sum.X_Zge104_freeze += A[i] * val;
        }
        if (tag == 0) sum.X_tag0_freeze = Xtag;
        else if (tag == 1) sum.X_tag1_freeze = Xtag;
        else sum.X_tag2_freeze = Xtag;
    }
    sum.Y_nuc_freeze = ynuc_f;

    // Post-freeze-out decay to 1 Gyr:
    //   - Free neutrons beta-decay to 1H (Z=1, A=1), conserving baryon number exactly.
    //   - Surviving Z >= 104 undergo SF (100%) using yt.w[Z] -> fragments (tagged 2).
    //   - Surviving 96 <= Z <= 103 undergo partial SF (smooth 0.1 -> 0.9, mimicking 254Cf-260Fm)
    //     and remainder alpha-decays down to long-lived Th/U (Z=90,92) or Pb/Bi (Z=82,83).
    //   - Surviving 84 <= Z <= 95 alpha-decay down to Z=92 (238U-like), Z=90 (232Th-like), or Z=82/83.
    //   - Every resulting fragment/daughter undergoes isobaric beta- decay to Z_beta_stable(A).
    double X_H = sum.Yn_freeze;
    double X_He = 0.0;
    std::array<std::array<double, 241>, 3> iso_tmp{};
    // Store direct heavy products (Z, A) as post-SF list, then alpha + beta decay
    auto deposit_stable = [&](int A_nuc) {
        require_ok(A_nuc >= 1 && A_nuc <= 240, "isobar mass out of range [1,240]");
        const int Zs = Z_beta_stable(A_nuc);
        require_ok(Zs >= 1 && Zs <= 92, "stable Z out of range");
        return std::pair<int, int>{Zs, A_nuc};
    };

    // Process highest Z downward so post-freeze-out SF fragments are cleanly decayed
    std::array<std::array<double, kNZ>, 3> pool{};
    for (int tag = 0; tag < 3; ++tag)
        for (int i = 0; i < kNZ; ++i) pool[tag][i] = std::max(0.0, y[tag * kNZ + i]);

    // Step 1: Post-freeze-out SF for Z >= 96 (100% for Z >= 104 only when shn_fiss_enabled; partial for 96..103)
    for (int i = kNZ - 1; i >= 0; --i) {
        const int Z = kZmin + i;
        double f_sf = 0.0;
        if (Z >= kZcut) f_sf = cfg.shn_fiss_enabled ? 1.0 : 0.0;
        else if (Z >= 96) f_sf = 0.10 + 0.11 * (Z - 96);  // 0.10 at Z=96 up to 0.87 at Z=103
        if (f_sf <= 0.0) continue;
        for (int tag = 0; tag < 3; ++tag) {
            const double yf = f_sf * pool[tag][i];
            if (yf == 0.0) continue;
            pool[tag][i] -= yf;
            const int dtag = (Z >= kZcut) ? 2 : std::max(tag, 1);
            if (Z >= kZcut) sum.phi_high_post_sf += yf;
            else sum.phi_low_post_sf += yf;
            const auto& wrow = yt.w[Z - kZfmin];
            for (int z1 = kZmin; z1 <= Z - kZmin; ++z1) {
                const double wz = wrow[z1 - kZmin];
                if (wz == 0.0) continue;
                const int z2 = Z - z1;
                const int nu = A[i] - A[z1 - kZmin] - A[z2 - kZmin];
                pool[dtag][z1 - kZmin] += yf * wz;
                pool[dtag][z2 - kZmin] += yf * wz;
                X_H += yf * wz * nu;  // prompt neutrons decay to 1H on 10-min timescale
            }
        }
    }

    // Step 2: Alpha-decay chains (Z > 83) to long-lived Th (90), U (92), or Pb/Bi (82/83)
    // and isobaric beta- decay to stability
    for (int tag = 0; tag < 3; ++tag) {
        for (int i = 0; i < kNZ; ++i) {
            const double yi = pool[tag][i];
            if (yi == 0.0) continue;
            int Zcur = kZmin + i;
            int Acur = A[i];
            if (Zcur <= 83) {
                // Direct isobaric beta- decay to stability (conserves A exactly)
                const auto p = deposit_stable(Acur);
                sum.X_elem_final[tag][p.first] += yi * p.second;
                sum.X_iso_final[tag][p.second] += yi * p.second;
            } else {
                // Deterministic actinide survival: alpha-step until Acur <= 238, then:
                //   mod(Acur,4)==0 -> 232Th (Z=90, if Acur==232) or 208Pb (Z=82)
                //   mod(Acur,4)==2 -> 238U (Z=92, if Acur==238) or 206Pb (Z=82)
                //   mod(Acur,4)==3 -> 235U (Z=92, if Acur==235) or 207Pb (Z=82)
                //   mod(Acur,4)==1 -> 209Bi (Z=83)
                int Zdest = 82;
                int Adest = 208;
                const int r4 = Acur % 4;
                if (Acur >= 238 && r4 == 2) { Zdest = 92; Adest = 238; }
                else if (Acur >= 235 && r4 == 3) { Zdest = 92; Adest = 235; }
                else if (Acur >= 232 && r4 == 0) { Zdest = 90; Adest = 232; }
                else if (r4 == 0) { Zdest = 82; Adest = 208; }
                else if (r4 == 2) { Zdest = 82; Adest = 206; }
                else if (r4 == 3) { Zdest = 82; Adest = 207; }
                else { Zdest = 83; Adest = 209; }
                const int n_alpha = (Acur - Adest) / 4;
                require_ok(n_alpha >= 0 && Acur == Adest + 4 * n_alpha, "alpha chain baryon mismatch");
                sum.X_elem_final[tag][Zdest] += yi * Adest;
                sum.X_iso_final[tag][Adest] += yi * Adest;
                X_He += yi * (4 * n_alpha);
            }
        }
    }
    (void)iso_tmp;
    sum.X_H_from_n = X_H;
    sum.X_He_from_alpha = X_He;

    double Xtot_all = X_H + X_He;
    for (int tag = 0; tag < 3; ++tag) {
        double Xt = 0.0;
        for (int Z = 1; Z <= 92; ++Z) Xt += sum.X_elem_final[tag][Z];
        Xtot_all += Xt;
        if (tag == 0) sum.X_tag0_final = Xt;
        else if (tag == 1) sum.X_tag1_final = Xt;
        else sum.X_tag2_final = Xt;
        for (int Z = 44; Z <= 47; ++Z) sum.X_RuRhPdAg_total += sum.X_elem_final[tag][Z];
        for (int Z = 57; Z <= 71; ++Z) sum.X_La_total += sum.X_elem_final[tag][Z];
        for (int Z = 63; Z <= 78; ++Z) sum.X_EuPt_total += sum.X_elem_final[tag][Z];
        for (int Z = 82; Z <= 83; ++Z) sum.X_PbBi_total += sum.X_elem_final[tag][Z];
        sum.X_act_total += sum.X_elem_final[tag][90] + sum.X_elem_final[tag][92];
        for (int a = 124; a <= 136; ++a) sum.X_peak2_total += sum.X_iso_final[tag][a];
        for (int a = 188; a <= 202; ++a) sum.X_peak3_total += sum.X_iso_final[tag][a];
    }
    for (int Z = 44; Z <= 47; ++Z) sum.X_RuRhPdAg_tag2 += sum.X_elem_final[2][Z];
    for (int Z = 57; Z <= 71; ++Z) sum.X_La_tag2 += sum.X_elem_final[2][Z];
    for (int Z = 63; Z <= 78; ++Z) sum.X_EuPt_tag2 += sum.X_elem_final[2][Z];
    for (int Z = 82; Z <= 83; ++Z) sum.X_PbBi_tag2 += sum.X_elem_final[2][Z];
    sum.X_act_tag2 = sum.X_elem_final[2][90] + sum.X_elem_final[2][92];
    for (int a = 124; a <= 136; ++a) sum.X_peak2_tag2 += sum.X_iso_final[2][a];
    for (int a = 188; a <= 202; ++a) sum.X_peak3_tag2 += sum.X_iso_final[2][a];
    sum.baryon_err_final = std::abs(Xtot_all - 1.0);
    require_ok(sum.baryon_err_dyn < 1.0e-11, "dyn baryon conservation violated");
    require_ok(sum.baryon_err_final < 1.0e-11, "final baryon conservation violated");
    if (!cfg.shn_fiss_enabled) {
        require_ok(sum.phi_high_nf == 0.0 && sum.phi_high_sf == 0.0 && sum.phi_high_bdf == 0.0,
                   "shn_off violated: nonzero dynamical Z>=104 fission");
        require_ok(sum.phi_high_post_sf == 0.0,
                   "shn_off violated: nonzero post-freeze-out Z>=104 fission");
        require_ok(sum.X_tag2_freeze == 0.0 && sum.X_tag2_final == 0.0,
                   "shn_off violated: nonzero tag=2 mass");
    }

    // Verify exact charge conservation of every fission kernel row
    double max_q_err = 0.0;
    for (int Zp = kZfmin; Zp <= kZmax; ++Zp) {
        const auto& wrow = yt.w[Zp - kZfmin];
        double wsum = 0.0, qsum = 0.0;
        for (int z1 = kZmin; z1 <= Zp - kZmin; ++z1) {
            wsum += wrow[z1 - kZmin];
            qsum += wrow[z1 - kZmin] * (z1 + (Zp - z1));
        }
        max_q_err = std::max(max_q_err, std::abs(wsum - 1.0));
        max_q_err = std::max(max_q_err, std::abs(qsum - Zp));
    }
    sum.charge_err_fiss_step = max_q_err;
    return sum;
}

std::string ym_name(YieldModel ym) {
    if (ym == YieldModel::Symmetric) return "symmetric";
    if (ym == YieldModel::AsymmetricShell) return "asymmetric_shell";
    return "broad_super_asym";
}

void write_array_d(std::ostream& o, const double* a, int n) {
    o << "[";
    for (int i = 0; i < n; ++i) {
        if (i) o << ",";
        o << a[i];
    }
    o << "]";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: rprocess_fission_solver <output.json>\n";
        return 1;
    }
    const std::string out_path = argv[1];
    std::ofstream o(out_path);
    require_ok(static_cast<bool>(o), "cannot open output json");
    o << std::setprecision(15);

    // 1. Representative 4-reservoir test cases (exact matching of legacy seed 2007000000000, etc.)
    const std::vector<ResParams> res_cases = {
        {120.0 * 0.20883297, 0.7, 0.08, 0.80203635, 0.87531413, 0.5},   // legacy shard 0 rep 0
        {120.0 * 0.45271719, 0.7, 0.08, 0.17974398, 0.63218706, 0.5},   // high-drive rep 39
        {120.0 * 0.20883297, 0.7, 0.08, 0.80203635, 0.87531413, 1.5},   // paired f=1.5
        {120.0 * 0.20883297, 0.7, 0.08, 0.80203635, 0.87531413, 4.5},   // paired f=4.5
        {120.0 * 0.20883297, 0.7, 0.08, 0.80203635, 0.87531413, 13.5},  // paired f=13.5
        {120.0 * 0.20883297, 0.7, 0.08, 0.80203635, 0.87531413, 50.0},  // paired f=50.0
        {120.0 * 0.20883297, 0.7, 0.08, 0.80203635, 0.87531413, 200.0}, // paired f=200.0
    };

    o << "{\n  \"schema\": \"pc2007-cpp17/1\",\n";
    o << "  \"reservoir_cases\": [\n";
    for (std::size_t idx = 0; idx < res_cases.size(); ++idx) {
        const auto& p = res_cases[idx];
        const int rk_steps = (p.split > 20.0) ? 20000 : 10000;
        const ResState rk = integrate_res_rk4(p, rk_steps);
        const ResState rk_fine = integrate_res_rk4(p, rk_steps * 2);
        const ResState lg = integrate_res_legacy_split(p, 500);
        const CycleResult cyc = integrate_cycles(p, 16, rk_steps);
        const double tag1_sum = rk.y[4] + rk.y[5] + rk.y[6] + rk.y[7];
        const double tag0_sum = rk.y[0] + rk.y[1] + rk.y[2] + rk.y[3];
        const double mass_err = std::abs(tag0_sum + tag1_sum - 1.0);
        const double rk_conv = std::abs(rk.y[8] - rk_fine.y[8]);
        const double split_err_hf = std::abs(lg.y[8] - rk_fine.y[8]);
        const double split_err_tag = std::abs((lg.y[4] + lg.y[5] + lg.y[6] + lg.y[7]) - tag1_sum);
        double cyc_tail_err = std::abs(cyc.total_flux_from_Pk - rk_fine.y[8]);

        if (idx) o << ",\n";
        o << "    {\"idx\":" << idx << ",\"a0\":" << p.a0 << ",\"loss\":" << p.loss
          << ",\"slow\":" << p.slow << ",\"split\":" << p.split
          << ",\"high_flux\":" << rk_fine.y[8] << ",\"low_flux\":" << rk_fine.y[9]
          << ",\"first_pass\":" << rk_fine.y[10] << ",\"repeat_flux\":" << rk_fine.y[11]
          << ",\"tagged_sum\":" << tag1_sum
          << ",\"mean_k_ge1\":" << (tag1_sum > 0.0 ? rk_fine.y[8] / tag1_sum : 0.0)
          << ",\"mH_end\":" << (rk_fine.y[2] + rk_fine.y[6])
          << ",\"mR_tagged\":" << rk_fine.y[7]
          << ",\"mR_untagged\":" << rk_fine.y[3]
          << ",\"mass_err\":" << mass_err
          << ",\"rk_conv_err\":" << rk_conv
          << ",\"legacy_split500_err_hf\":" << split_err_hf
          << ",\"legacy_split500_err_tag\":" << split_err_tag
          << ",\"cyc_sum_kPk_minus_hf\":" << cyc_tail_err
          << ",\"cyc_overflow\":" << cyc.overflow_mass
          << ",\"P_exact_k\":";
        write_array_d(o, cyc.P_exact_k.data(), 8);
        o << "}";
    }
    o << "\n  ],\n";

    // 2. Steady-drive (constant a) asymptotics & parent-depletion paradox
    const double sc_a = 10.0, sc_gamma = 0.7, sc_loss = 0.5, sc_slow = 0.8;
    const std::vector<double> f_grid = {0.2, 1.0, 5.0, 25.0, 100.0, 500.0};
    o << "  \"steady_drive\": {\"a\":" << sc_a << ",\"gamma\":" << sc_gamma
      << ",\"loss\":" << sc_loss << ",\"slow\":" << sc_slow << ",\"rows\":[\n";
    for (std::size_t i = 0; i < f_grid.size(); ++i) {
        const double f = f_grid[i];
        const double T = 30.0;
        const int steps = static_cast<int>(std::max(10000.0, f * 600.0));
        const ResState r = integrate_const_drive(sc_a, sc_gamma, sc_loss, sc_slow, f, T, steps);
        const double tsum = r.y[4] + r.y[5] + r.y[6] + r.y[7];
        const double g = sc_gamma * sc_a;
        // Exact closed-form absorbing probabilities & fluxes (light fission l cancels identically!)
        const double P_exact = (g * f) / ((g + sc_slow) * (f + sc_slow));
        const double PhiH_exact = (g * f) / (sc_slow * (f + g + sc_slow));
        const double PhiL_exact = sc_loss * (f + sc_slow) / (sc_slow * (f + g + sc_slow));
        if (i) o << ",\n";
        o << "    {\"f\":" << f << ",\"P_tag_num\":" << tsum << ",\"P_tag_exact\":" << P_exact
          << ",\"PhiH_num\":" << r.y[8] << ",\"PhiH_exact\":" << PhiH_exact
          << ",\"PhiL_num\":" << r.y[9] << ",\"PhiL_exact\":" << PhiL_exact
          << ",\"mean_k_ge1\":" << (r.y[8] / tsum)
          << ",\"TH_num\":" << (r.y[8] / f)
          << ",\"TH_exact\":" << (PhiH_exact / f) << "}";
    }
    o << "\n  ]},\n";

    // 3. Reduced charge-resolved tagged-flow r-process network matrix
    std::vector<NetConfig> cfgs;
    // Canonical 3 trajectories x {ON, OFF}
    struct Traj { const char* name; double Ye; double tau; double tdyn; };
    const std::vector<Traj> trajs = {
        {"cold_tidal",    0.03, 0.005, 2.2},
        {"mid_dynamical", 0.07, 0.015, 2.0},
        {"disk_wind",     0.15, 0.040, 2.0},
    };
    for (const auto& tr : trajs) {
        cfgs.push_back({std::string(tr.name) + "_base", tr.Ye, tr.tau, tr.tdyn, 0.0, 1.0, 1.0, 0.35, YieldModel::AsymmetricShell, true});
        cfgs.push_back({std::string(tr.name) + "_shn_off", tr.Ye, tr.tau, tr.tdyn, 0.0, 1.0, 1.0, 0.35, YieldModel::AsymmetricShell, false});
    }
    // Sensitivity matrix on cold_tidal baseline:
    // (a) Fragment yield models
    cfgs.push_back({"cold_tidal_sym", 0.03, 0.005, 2.2, 0.0, 1.0, 1.0, 0.35, YieldModel::Symmetric, true});
    cfgs.push_back({"cold_tidal_broad", 0.03, 0.005, 2.2, 0.0, 1.0, 1.0, 0.35, YieldModel::BroadSuperAsym, true});
    // (b) Global fission barrier shift dBf [MeV]
    for (double dbf : {-1.5, -0.5, 0.5, 1.5}) {
        std::ostringstream nm; nm << "cold_tidal_dBf_" << std::showpos << dbf;
        cfgs.push_back({nm.str(), 0.03, 0.005, 2.2, dbf, 1.0, 1.0, 0.35, YieldModel::AsymmetricShell, true});
    }
    // (c) Separate Z >= 104 fission rate multiplier
    for (double ch : {0.1, 10.0, 100.0}) {
        std::ostringstream nm; nm << "cold_tidal_cH_" << ch;
        cfgs.push_back({nm.str(), 0.03, 0.005, 2.2, 0.0, ch, 1.0, 0.35, YieldModel::AsymmetricShell, true});
    }
    // (d) Beta-decay rate multiplier
    for (double cb : {0.3, 3.0}) {
        std::ostringstream nm; nm << "cold_tidal_cB_" << cb;
        cfgs.push_back({nm.str(), 0.03, 0.005, 2.2, 0.0, 1.0, cb, 0.35, YieldModel::AsymmetricShell, true});
    }
    // (e) Beta-delayed fission probability peak
    for (double pb : {0.0, 0.70, 0.95}) {
        std::ostringstream nm; nm << "cold_tidal_pbdf_" << pb;
        cfgs.push_back({nm.str(), 0.03, 0.005, 2.2, 0.0, 1.0, 1.0, pb, YieldModel::AsymmetricShell, true});
    }
    // (f) Also test mid_dynamical with symmetric yields and dBf=-1.0,+1.0
    cfgs.push_back({"mid_dynamical_sym", 0.07, 0.015, 2.0, 0.0, 1.0, 1.0, 0.35, YieldModel::Symmetric, true});
    cfgs.push_back({"mid_dynamical_dBf_-1.0", 0.07, 0.015, 2.0, -1.0, 1.0, 1.0, 0.35, YieldModel::AsymmetricShell, true});
    cfgs.push_back({"mid_dynamical_dBf_+1.0", 0.07, 0.015, 2.0, +1.0, 1.0, 1.0, 0.35, YieldModel::AsymmetricShell, true});

    o << "  \"path_A\": ";
    std::vector<int> pA(kNZ);
    for (int i = 0; i < kNZ; ++i) pA[i] = path_A(kZmin + i);
    o << "[";
    for (int i = 0; i < kNZ; ++i) o << (i ? "," : "") << pA[i];
    o << "],\n";

    o << "  \"network_runs\": [\n";
    for (std::size_t idx = 0; idx < cfgs.size(); ++idx) {
        const auto& c = cfgs[idx];
        const NetSummary s = run_network(c, 1600);
        const double phi_low = s.phi_low_nf + s.phi_low_sf + s.phi_low_bdf;
        const double phi_high = s.phi_high_nf + s.phi_high_sf + s.phi_high_bdf;
        if (idx) o << ",\n";
        o << "    {\"name\":\"" << c.name << "\",\"Ye0\":" << c.Ye0
          << ",\"tau_exp\":" << c.tau_exp << ",\"t_dyn\":" << c.t_dyn
          << ",\"dBf\":" << c.dBf << ",\"c_high_fiss\":" << c.c_high_fiss
          << ",\"c_beta\":" << c.c_beta << ",\"p_bdf_max\":" << c.p_bdf_max
          << ",\"yield_model\":\"" << ym_name(c.yield_model)
          << "\",\"shn_fiss_enabled\":" << (c.shn_fiss_enabled ? "true" : "false")
          << ",\"phi_low_nf\":" << s.phi_low_nf << ",\"phi_low_sf\":" << s.phi_low_sf
          << ",\"phi_low_bdf\":" << s.phi_low_bdf << ",\"phi_low_total\":" << phi_low
          << ",\"phi_high_nf\":" << s.phi_high_nf << ",\"phi_high_sf\":" << s.phi_high_sf
          << ",\"phi_high_bdf\":" << s.phi_high_bdf << ",\"phi_high_total\":" << phi_high
          << ",\"phi_low_post_sf\":" << s.phi_low_post_sf
          << ",\"phi_high_post_sf\":" << s.phi_high_post_sf
          << ",\"Yn_freeze\":" << s.Yn_freeze
          << ",\"Y_nuc_init\":" << s.Y_nuc_init << ",\"Y_nuc_freeze\":" << s.Y_nuc_freeze
          << ",\"doubling_factor\":" << (s.Y_nuc_freeze / s.Y_nuc_init)
          << ",\"X_Zge104_freeze\":" << s.X_Zge104_freeze
          << ",\"X_tag0_freeze\":" << s.X_tag0_freeze
          << ",\"X_tag1_freeze\":" << s.X_tag1_freeze
          << ",\"X_tag2_freeze\":" << s.X_tag2_freeze
          << ",\"X_tag0_final\":" << s.X_tag0_final
          << ",\"X_tag1_final\":" << s.X_tag1_final
          << ",\"X_tag2_final\":" << s.X_tag2_final
          << ",\"X_H_from_n\":" << s.X_H_from_n
          << ",\"X_He_from_alpha\":" << s.X_He_from_alpha
          << ",\"X_RuRhPdAg_total\":" << s.X_RuRhPdAg_total
          << ",\"X_RuRhPdAg_tag2\":" << s.X_RuRhPdAg_tag2
          << ",\"X_La_total\":" << s.X_La_total << ",\"X_La_tag2\":" << s.X_La_tag2
          << ",\"X_EuPt_total\":" << s.X_EuPt_total << ",\"X_EuPt_tag2\":" << s.X_EuPt_tag2
          << ",\"X_peak2_total\":" << s.X_peak2_total << ",\"X_peak2_tag2\":" << s.X_peak2_tag2
          << ",\"X_peak3_total\":" << s.X_peak3_total << ",\"X_peak3_tag2\":" << s.X_peak3_tag2
          << ",\"X_act_total\":" << s.X_act_total << ",\"X_act_tag2\":" << s.X_act_tag2
          << ",\"X_PbBi_total\":" << s.X_PbBi_total << ",\"X_PbBi_tag2\":" << s.X_PbBi_tag2
          << ",\"baryon_err_dyn\":" << s.baryon_err_dyn
          << ",\"baryon_err_final\":" << s.baryon_err_final
          << ",\"charge_err_fiss_step\":" << s.charge_err_fiss_step
          << ",\"flux_by_Zp\":";
        write_array_d(o, s.flux_by_Zp.data(), static_cast<int>(s.flux_by_Zp.size()));
        if (c.name == "cold_tidal_base" || c.name == "cold_tidal_shn_off" ||
            c.name == "mid_dynamical_base" || c.name == "mid_dynamical_shn_off" ||
            c.name == "disk_wind_base" || c.name == "disk_wind_shn_off" ||
            c.name == "cold_tidal_sym" || c.name == "cold_tidal_broad") {
            o << ",\"X_elem_tag0\":"; write_array_d(o, s.X_elem_final[0].data() + 26, 93 - 26);
            o << ",\"X_elem_tag1\":"; write_array_d(o, s.X_elem_final[1].data() + 26, 93 - 26);
            o << ",\"X_elem_tag2\":"; write_array_d(o, s.X_elem_final[2].data() + 26, 93 - 26);
            o << ",\"X_iso_tag0\":"; write_array_d(o, s.X_iso_final[0].data() + 70, 171);
            o << ",\"X_iso_tag1\":"; write_array_d(o, s.X_iso_final[1].data() + 70, 171);
            o << ",\"X_iso_tag2\":"; write_array_d(o, s.X_iso_final[2].data() + 70, 171);
        }
        o << "}";
    }
    o << "\n  ]\n}\n";
    o.close();
    require_ok(static_cast<bool>(o), "failed flushing output json");
    std::cout << "CPP17_SOLVER_OK cases=" << res_cases.size()
              << " net_runs=" << cfgs.size() << "\n";
    return 0;
}
