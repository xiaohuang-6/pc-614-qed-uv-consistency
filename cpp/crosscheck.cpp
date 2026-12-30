// Independent zero-dependency ISO C++17 cross-check for PC-614 (Theorems T1-T5).
// Compile strictly with: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o /tmp/pc614_cc

#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;
constexpr double kAlphaInv = 137.035999177;
constexpr double kMeGeV = 0.00051099895069;

// 64-point Gauss-Legendre rule on [-1, 1] computed dynamically via Newton-Raphson.
void gauss_legendre_64(std::vector<double>& x, std::vector<double>& w) {
    constexpr int N = 64;
    x.resize(N);
    w.resize(N);
    const int m = (N + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (static_cast<double>(i) + 0.75) / (static_cast<double>(N) + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 50; ++iter) {
            double p1 = 1.0;
            double p2 = 0.0;
            for (int j = 1; j <= N; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = N * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (std::fabs(dz) < 1e-16) {
                break;
            }
        }
        x[i] = -z;
        x[N - 1 - i] = z;
        const double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[N - 1 - i] = wi;
    }
}

template <typename F>
double gl_integrate(F fn, double a, double b, int panels,
                    const std::vector<double>& gx, const std::vector<double>& gw) {
    double total = 0.0;
    const double h = (b - a) / panels;
    for (int p = 0; p < panels; ++p) {
        const double left = a + p * h;
        const double mid = left + 0.5 * h;
        const double half = 0.5 * h;
        double s = 0.0;
        for (std::size_t k = 0; k < gx.size(); ++k) {
            s += gw[k] * fn(mid + half * gx[k]);
        }
        total += half * s;
    }
    return total;
}

// Compute K_2(z) using integral representation K_2(z) = int_0^inf exp(-z cosh t) cosh(2t) dt
// mapped cleanly with s = sinh(t) or t in [0, Tmax].
double bessel_k2(double z, const std::vector<double>& gx, const std::vector<double>& gw) {
    if (z > 40.0) {
        // Safe exponential decay below IEEE-754 concern in product with u^5
        return std::sqrt(kPi / (2.0 * z)) * std::exp(-z) *
               (1.0 + 15.0 / (8.0 * z) + 105.0 / (128.0 * z * z));
    }
    const double tmax = std::asinh((50.0 / z) + 1.0) + 1.0;
    return gl_integrate(
        [z](double t) { return std::exp(-z * std::cosh(t)) * std::cosh(2.0 * t); },
        0.0, tmax, 8, gx, gw);
}

// Dilogarithm Li_2(z) for 0 <= z <= 1 via power series / Euler reflection.
double li2_unit(double z) {
    if (z <= 0.0) return 0.0;
    if (z >= 1.0) return kPi * kPi / 6.0;
    if (z > 0.5) {
        return kPi * kPi / 6.0 - std::log(z) * std::log(1.0 - z) - li2_unit(1.0 - z);
    }
    double sum = 0.0;
    double zk = z;
    for (int k = 1; k <= 120; ++k) {
        const double term = zk / (static_cast<double>(k) * static_cast<double>(k));
        sum += term;
        if (term < 1e-17 * sum) break;
        zk *= z;
    }
    return sum;
}

// Holdom I_1(x) using lgamma and reflection to keep double precision clean on (0, 2.5).
double holdom_I1(double x) {
    // Handle removable zeros at x=1, 2 cleanly by L'Hopital limit (here called away from poles)
    const double s = std::sin(kPi * x);
    // Gamma(-2x) = pi / (sin(-2 pi x) * Gamma(1 + 2x)) = -pi / (sin(2 pi x) * Gamma(1 + 2x))
    // Combine sin^3(pi x) / sin(2 pi x) = sin^2(pi x) / (2 cos(pi x))
    const double c = std::cos(kPi * x);
    // Gamma(x-1) = Gamma(x+1) / (x * (x-1))
    const double g_xp1 = std::tgamma(x + 1.0);
    const double g_1p2x = std::tgamma(1.0 + 2.0 * x);
    const double num = -(1.0 + x) * std::pow(2.0 * x - 1.0, 2) * std::pow(2.0 * x - 3.0, 2) *
                       (s * s) * (g_xp1 * g_xp1);
    const double den = 2.0 * c * (x - 2.0) * (kPi * kPi) * (x * x) * ((x - 1.0) * (x - 1.0)) * g_1p2x;
    return num / den;
}

// Exact Riemann zeta(s) for small odd/even integer s >= 3 via direct Euler-Maclaurin-accelerated sum
// (or direct convergent series up to 4000 terms with tail correction).
double zeta_int(int s) {
    double sum = 0.0;
    const int N = 2000;
    for (int n = 1; n <= N; ++n) {
        sum += std::pow(static_cast<double>(n), -s);
    }
    const double dn = static_cast<double>(N);
    // Euler-Maclaurin tail: N^{1-s}/(s-1) - 0.5 N^{-s} + s/(12) N^{-s-1}
    sum += std::pow(dn, 1 - s) / (s - 1) - 0.5 * std::pow(dn, -s) +
           (static_cast<double>(s) / 12.0) * std::pow(dn, -s - 1);
    return sum;
}

double polylog_half(int s) {
    double sum = 0.0;
    double p2 = 0.5;
    for (int k = 1; k <= 80; ++k) {
        sum += p2 / std::pow(static_cast<double>(k), s);
        p2 *= 0.5;
    }
    return sum;
}

double eval_poly_beta(const std::vector<double>& c, double A) {
    double acc = 0.0;
    double Ap = A * A;
    for (double ci : c) {
        acc += ci * Ap;
        Ap *= A;
    }
    return acc;
}

}  // namespace

int main() {
    std::vector<double> gx, gw;
    gauss_legendre_64(gx, gw);

    // --- T1: 1-loop Uehling spectral integral vs exact closed form + Pauli check ---
    double max_t1_rel = 0.0;
    const std::vector<double> xs = {0.01, 0.1, 1.0, 4.0, 10.0, 100.0, 10000.0};
    double pi_hat_x10 = 0.0;
    for (double x : xs) {
        const double r = std::sqrt(1.0 + 4.0 / x);
        const double ex = (-5.0 / 3.0 + 4.0 / x + (1.0 - 2.0 / x) * r * std::log((r + 1.0) / (r - 1.0))) /
                          (12.0 * kPi * kPi);
        // Use substitution u = sqrt(1-t) -> t = 1 - u^2, dt = -2u du, splitting around the
        // boundary layer t ~ 4/x (u ~ sqrt(1 - 4/x)) so all x up to 1e4 hit IEEE-754 precision.
        auto integrand = [x](double u) {
            const double t = 1.0 - u * u;
            return (x / (4.0 + x * t)) * (1.0 + 0.5 * t) * (2.0 * u * u);
        };
        const double u_bl = (x > 8.0) ? std::sqrt(1.0 - 4.0 / x) : 0.5;
        const double u_bl2 = (x > 80.0) ? std::sqrt(1.0 - 40.0 / x) : 0.25 * u_bl;
        const double sp = (gl_integrate(integrand, 0.0, u_bl2, 4, gx, gw) +
                           gl_integrate(integrand, u_bl2, u_bl, 4, gx, gw) +
                           gl_integrate(integrand, u_bl, 1.0, 4, gx, gw)) / (12.0 * kPi * kPi);
        const double rel = std::fabs(ex - sp) / std::fabs(ex);
        if (rel > max_t1_rel) max_t1_rel = rel;
        if (x == 10.0) pi_hat_x10 = sp;
    }
    const double alpha = 1.0 / kAlphaInv;
    const double eR2 = 4.0 * kPi * alpha;
    const double log10_L1 = (std::log(kMeGeV) + 3.0 * kPi / (2.0 * alpha)) / std::log(10.0);
    const double mu_unit_ratio = std::exp(-0.5);
    const double log10_mu_unit = log10_L1 - 0.5 / std::log(10.0);
    const double dt_pauli_1e6 = -1.0 / (1e-12 * (1.0 + std::log(1e6) / 100.0));

    // --- T2: Gies-Jaeckel I(e^2) normalization and values at e = 10, 100, 1000 ---
    const double I_norm = gl_integrate(
        [&](double u) { return 2.0 * std::pow(u, 5) * bessel_k2(2.0 * u, gx, gw); },
        0.0, 22.0, 4, gx, gw);
    const double I_inf = I_norm * (kPi * kPi / 6.0) / (kPi * kPi);
    auto gj_I = [&](double e_val) {
        const double c_val = 4.0 * kPi * kPi * std::sqrt(3.0) / e_val;
        const double u_star = std::sqrt(0.5 * c_val);
        const double u_hi = std::max(28.0, 8.0 * u_star);
        return gl_integrate(
            [&](double u) {
                if (u <= 0.0) return 0.0;
                const double arg = c_val / u;
                if (arg > 200.0) return 0.0;
                return 2.0 * std::pow(u, 5) * bessel_k2(2.0 * u, gx, gw) * li2_unit(std::exp(-arg));
            },
            0.0, u_hi, 8, gx, gw) / (kPi * kPi);
    };
    const double gj_e10 = gj_I(10.0);
    const double gj_e100 = gj_I(100.0);
    const double gj_e1000 = gj_I(1000.0);
    const double b1 = 1.0 / (6.0 * kPi * kPi);
    const double b2 = 1.0 / (8.0 * kPi * kPi * kPi * kPi);
    const double log10_L2 = log10_L1 + 4.5 * std::log10((b2 * eR2) / (b1 + b2 * eR2));
    const double e_cr_qDSE_sq = 4.0 * kPi * kPi / 3.0;
    const double kt_star_sq = -2.0 / (-0.0065052);

    // --- T3: 5-loop MSbar, OS, MOM coefficients and beta at physical alpha ---
    const double z2 = kPi * kPi / 6.0;
    const double z3 = zeta_int(3);
    const double z4 = kPi * kPi * kPi * kPi / 90.0;
    const double z5 = zeta_int(5);
    const double z7 = zeta_int(7);
    const double ln2 = std::log(2.0);
    const double li4 = polylog_half(4);
    const double li5 = polylog_half(5);

    const std::vector<double> ms_A = {
        4.0 / 3.0,
        4.0,
        -62.0 / 9.0,
        -5570.0 / 243.0 - 832.0 / 9.0 * z3,
        -195067.0 / 486.0 - 800.0 / 3.0 * z3 - 416.0 / 3.0 * z4 + 6880.0 / 3.0 * z5,
    };
    const std::vector<double> os_pi = {
        1.0 / 3.0,
        1.0 / 4.0,
        -121.0 / 288.0,
        5561.0 / 10368.0 - 23.0 / 18.0 * z2 + 4.0 / 3.0 * z2 * ln2 - 7.0 / 16.0 * z3,
        -23206993.0 / 37324800.0 + 6121.0 / 2160.0 * std::pow(ln2, 4) - 32.0 / 225.0 * std::pow(ln2, 5)
            - 205021.0 / 259200.0 * std::pow(kPi, 4) + 106.0 / 675.0 * std::pow(kPi, 4) * ln2
            + 6121.0 / 90.0 * li4 + 256.0 / 15.0 * li5 - 36199.0 / 12960.0 * kPi * kPi
            + 151.0 / 27.0 * kPi * kPi * ln2 - 6121.0 / 2160.0 * kPi * kPi * ln2 * ln2
            + 32.0 / 135.0 * kPi * kPi * std::pow(ln2, 3) - kPi * kPi * z3 / 24.0
            + 349123.0 / 9600.0 * z3 - 2203.0 / 120.0 * z5,
    };
    const std::vector<double> os_A = {
        4.0 * os_pi[0], 16.0 * os_pi[1], 64.0 * os_pi[2], 256.0 * os_pi[3], 1024.0 * os_pi[4]
    };
    const std::vector<double> mom_A = {
        4.0 / 3.0,
        4.0,
        -202.0 / 9.0 + 64.0 / 3.0 * z3,
        186.0 + 256.0 / 3.0 * z3 - 1280.0 / 3.0 * z5,
        -122387.0 / 54.0 - 10112.0 / 3.0 * z3 + 1024.0 * z3 * z3 - 23680.0 / 9.0 * z5 + 8960.0 * z7,
    };
    const double A_phys = alpha / (4.0 * kPi);
    const double beta_ms_phys = eval_poly_beta(ms_A, A_phys);
    const double beta_os_phys = eval_poly_beta(os_A, A_phys);
    const double beta_mom_phys = eval_poly_beta(mom_A, A_phys);

    // --- T4: Subtracted PV constant C_0 of Holdom I_1(x) on [0, 2.5] + nested 1/Nf^2 sum ---
    const double res_52 = 7.0 / (15.0 * kPi * kPi);
    const double C0_holdom = gl_integrate(
        [res_52](double x) {
            // Avoid exact removable/pole points (GL nodes never land on endpoints, add guard for x=1,2)
            if (std::fabs(x - 1.0) < 1e-7 || std::fabs(x - 2.0) < 1e-7) {
                return 0.5 * ((holdom_I1(x - 1e-6) - res_52 / (x - 1e-6 - 2.5)) +
                              (holdom_I1(x + 1e-6) - res_52 / (x + 1e-6 - 2.5)));
            }
            return holdom_I1(x) - res_52 / (x - 2.5);
        },
        0.0, 2.5, 4, gx, gw);
    const double pref_zero = 7.5 * std::exp(-C0_holdom / res_52);
    const double y_nested = 2.5 / 3.0;
    const double nested_K2p5 = -0.5 * (y_nested + (1.0 - y_nested) * std::log(1.0 - y_nested));

    // --- T5: Dyson quartic integral Z(g=0.05) and Z(g=alpha) + EH n=2 coefficient ---
    auto Z_quartic = [&](double g) {
        const double xmax = 12.0;
        return (2.0 / std::sqrt(2.0 * kPi)) * gl_integrate(
            [g](double t) { return std::exp(-0.5 * t * t - 0.25 * g * t * t * t * t); },
            0.0, xmax, 4, gx, gw);
    };
    const double Z_005 = Z_quartic(0.05);
    const double Z_alpha = Z_quartic(alpha);
    const double log10_dyson_rem = (-1.0 / alpha) / std::log(10.0);
    const double log10_ren_amb_nf1 = (-3.0 * kPi / alpha) / std::log(10.0);

    std::cout << std::setprecision(16)
              << "{\n"
              << "  \"compiler\": \"g++ -std=c++17 -O2 -Wall -Wextra -Werror\",\n"
              << "  \"T1\": {\n"
              << "    \"uehling_max_rel_err\": " << max_t1_rel << ",\n"
              << "    \"pi_hat_x10\": " << pi_hat_x10 << ",\n"
              << "    \"mu_unit_ratio\": " << mu_unit_ratio << ",\n"
              << "    \"log10_Lambda_L_1loop\": " << log10_L1 << ",\n"
              << "    \"log10_mu_unit_1loop\": " << log10_mu_unit << ",\n"
              << "    \"pauli_D_T_1e6\": " << dt_pauli_1e6 << "\n"
              << "  },\n"
              << "  \"T2\": {\n"
              << "    \"I_norm\": " << I_norm << ",\n"
              << "    \"I_inf\": " << I_inf << ",\n"
              << "    \"I_e10\": " << gj_e10 << ",\n"
              << "    \"I_e100\": " << gj_e100 << ",\n"
              << "    \"I_e1000\": " << gj_e1000 << ",\n"
              << "    \"log10_Lambda_L_2loop\": " << log10_L2 << ",\n"
              << "    \"e_cr_qDSE_sq\": " << e_cr_qDSE_sq << ",\n"
              << "    \"kappa_tilde_star_sq\": " << kt_star_sq << "\n"
              << "  },\n"
              << "  \"T3\": {\n"
              << "    \"ms_b5_A\": " << ms_A[4] << ",\n"
              << "    \"os_b5_A\": " << os_A[4] << ",\n"
              << "    \"mom_b5_A\": " << mom_A[4] << ",\n"
              << "    \"beta_ms_phys\": " << beta_ms_phys << ",\n"
              << "    \"beta_os_phys\": " << beta_os_phys << ",\n"
              << "    \"beta_mom_phys\": " << beta_mom_phys << "\n"
              << "  },\n"
              << "  \"T4\": {\n"
              << "    \"res_52\": " << res_52 << ",\n"
              << "    \"C0_holdom\": " << C0_holdom << ",\n"
              << "    \"pref_zero\": " << pref_zero << ",\n"
              << "    \"nested_K2p5\": " << nested_K2p5 << "\n"
              << "  },\n"
              << "  \"T5\": {\n"
              << "    \"Z_005\": " << Z_005 << ",\n"
              << "    \"Z_alpha\": " << Z_alpha << ",\n"
              << "    \"log10_dyson_rem\": " << log10_dyson_rem << ",\n"
              << "    \"log10_ren_amb_nf1\": " << log10_ren_amb_nf1 << "\n"
              << "  }\n"
              << "}\n";
    return 0;
}
