// Standalone ISO C++17 cross-checker for PC-2305:
// Generic algebraic billiard first dynamical degree, odd p | d extension,
// and independent audit of accepted #9506 (DTitovAI).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -Wpedantic verify.cpp -o verify_cpp

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <complex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using i64 = std::int64_t;
using i128 = __int128_t;
using ld = long double;
using Mat4 = std::array<std::array<i128, 4>, 4>;
using Vec4 = std::array<i128, 4>;

std::string i128_to_str(i128 v) {
    if (v == 0) return "0";
    bool neg = false;
    if (v < 0) {
        neg = true;
        v = -v;
    }
    std::string s;
    while (v > 0) {
        int digit = static_cast<int>(v % 10);
        s.push_back(static_cast<char>('0' + digit));
        v /= 10;
    }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

Mat4 make_Bd(int d) {
    const i128 m = d - 1;
    const i128 dd = d;
    return {{
        {m, 2, 1, 0},
        {dd * m * m, (2 * dd + 1) * m, dd * m, 1},
        {0, -2 * dd, -1, 0},
        {-2 * dd * m * m, -4 * dd * m, -2 * dd * m, -1}
    }};
}

Vec4 matvec(const Mat4& A, const Vec4& x) {
    Vec4 y{0, 0, 0, 0};
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            y[static_cast<std::size_t>(i)] += A[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] * x[static_cast<std::size_t>(j)];
        }
    }
    return y;
}

i128 det4(std::array<std::array<i128, 4>, 4> A) {
    std::array<int, 4> perm{0, 1, 2, 3};
    i128 total = 0;
    do {
        int inv = 0;
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                if (perm[static_cast<std::size_t>(i)] > perm[static_cast<std::size_t>(j)]) ++inv;
            }
        }
        i128 prod = (inv % 2 == 0) ? 1 : -1;
        for (int i = 0; i < 4; ++i) {
            prod *= A[static_cast<std::size_t>(i)][static_cast<std::size_t>(perm[static_cast<std::size_t>(i)])];
        }
        total += prod;
    } while (std::next_permutation(perm.begin(), perm.end()));
    return total;
}

i128 det_zI_minus_B(const Mat4& B, i128 z) {
    Mat4 M{};
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            M[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                ((i == j) ? z : i128{0}) - B[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
        }
    }
    return det4(M);
}

i128 phi_eval_int(int d, i128 z) {
    const i128 dd = d;
    const i128 a = 2 * dd * dd - dd - 3;
    const i128 b = 2 * dd * dd - 4 * dd + 3;
    const i128 m = dd - 1;
    return ((z - a) * z + b) * z - m;
}

// Evaluate Phi_d(z) and Phi_d'(z) in long double (complex).
std::complex<ld> phi_eval(int d, std::complex<ld> z) {
    const ld dd = static_cast<ld>(d);
    const ld a = 2.0L * dd * dd - dd - 3.0L;
    const ld b = 2.0L * dd * dd - 4.0L * dd + 3.0L;
    const ld m = dd - 1.0L;
    return ((z - a) * z + b) * z - m;
}

std::complex<ld> phi_deriv(int d, std::complex<ld> z) {
    const ld dd = static_cast<ld>(d);
    const ld a = 2.0L * dd * dd - dd - 3.0L;
    const ld b = 2.0L * dd * dd - 4.0L * dd + 3.0L;
    return (3.0L * z - 2.0L * a) * z + b;
}

std::array<std::complex<ld>, 3> solve_phi_roots(int d) {
    if (d == 2) {
        return {std::complex<ld>(1.0L, 0.0L), std::complex<ld>(1.0L, 0.0L), std::complex<ld>(1.0L, 0.0L)};
    }
    const ld dd = static_cast<ld>(d);
    const ld rho_guess = 2.0L * dd * dd - dd - 4.0L + 1.5L / dd;
    std::array<std::complex<ld>, 3> r{
        std::complex<ld>(rho_guess, 0.0L),
        std::complex<ld>(0.35L, 0.17L),
        std::complex<ld>(0.65L, -0.17L)
    };
    // Durand-Kerner followed by Newton polish on each root.
    for (int it = 0; it < 200; ++it) {
        ld max_step = 0.0L;
        for (int i = 0; i < 3; ++i) {
            std::complex<ld> denom(1.0L, 0.0L);
            for (int j = 0; j < 3; ++j) {
                if (i != j) denom *= (r[static_cast<std::size_t>(i)] - r[static_cast<std::size_t>(j)]);
            }
            if (std::abs(denom) < 1e-30L) continue;
            std::complex<ld> step = phi_eval(d, r[static_cast<std::size_t>(i)]) / denom;
            r[static_cast<std::size_t>(i)] -= step;
            max_step = std::max(max_step, std::abs(step));
        }
        if (max_step < 1e-18L) break;
    }
    for (int i = 0; i < 3; ++i) {
        for (int it = 0; it < 16; ++it) {
            auto fp = phi_deriv(d, r[static_cast<std::size_t>(i)]);
            if (std::abs(fp) < 1e-30L) break;
            auto step = phi_eval(d, r[static_cast<std::size_t>(i)]) / fp;
            r[static_cast<std::size_t>(i)] -= step;
            if (std::abs(step) < 1e-18L) break;
        }
    }
    std::sort(r.begin(), r.end(), [](const std::complex<ld>& u, const std::complex<ld>& v) {
        return std::abs(u) > std::abs(v);
    });
    return r;
}

// ---------- Finite field F_{p^2} = F_p[a] / (a^2 - nr) ----------
struct Fp2Ctx {
    i64 p;
    i64 nr; // non-residue mod p (so x^2 - nr is irreducible over F_p)
};

struct Fp2 {
    i64 a;
    i64 b;
};

i64 mod_p(i64 x, i64 p) {
    i64 r = x % p;
    return (r < 0) ? r + p : r;
}

i64 pow_mod(i64 base, i64 exp, i64 p) {
    i64 r = 1;
    i64 b = mod_p(base, p);
    while (exp > 0) {
        if (exp & 1) r = (static_cast<i128>(r) * b) % p;
        b = (static_cast<i128>(b) * b) % p;
        exp >>= 1;
    }
    return r;
}

i64 find_non_residue(i64 p) {
    for (i64 x = 2; x < p; ++x) {
        if (pow_mod(x, (p - 1) / 2, p) == p - 1) return x;
    }
    throw std::runtime_error("no quadratic non-residue found");
}

bool fp2_is_zero(Fp2 u) { return u.a == 0 && u.b == 0; }
bool fp2_eq(Fp2 u, Fp2 v) { return u.a == v.a && u.b == v.b; }

Fp2 fp2_add(const Fp2Ctx& ctx, Fp2 u, Fp2 v) {
    return {mod_p(u.a + v.a, ctx.p), mod_p(u.b + v.b, ctx.p)};
}

Fp2 fp2_sub(const Fp2Ctx& ctx, Fp2 u, Fp2 v) {
    return {mod_p(u.a - v.a, ctx.p), mod_p(u.b - v.b, ctx.p)};
}

Fp2 fp2_mul(const Fp2Ctx& ctx, Fp2 u, Fp2 v) {
    i128 c0 = static_cast<i128>(u.a) * v.a + static_cast<i128>(ctx.nr) * u.b * v.b;
    i128 c1 = static_cast<i128>(u.a) * v.b + static_cast<i128>(u.b) * v.a;
    return {mod_p(static_cast<i64>(c0 % ctx.p), ctx.p), mod_p(static_cast<i64>(c1 % ctx.p), ctx.p)};
}

Fp2 fp2_inv(const Fp2Ctx& ctx, Fp2 u) {
    i128 norm = static_cast<i128>(u.a) * u.a - static_cast<i128>(ctx.nr) * u.b * u.b;
    i64 norm_p = mod_p(static_cast<i64>(norm % ctx.p), ctx.p);
    if (norm_p == 0) throw std::runtime_error("division by zero in Fp2");
    i64 inv_n = pow_mod(norm_p, ctx.p - 2, ctx.p);
    return {mod_p(static_cast<i64>((static_cast<i128>(u.a) * inv_n) % ctx.p), ctx.p),
            mod_p(static_cast<i64>((static_cast<i128>(-u.b) * inv_n) % ctx.p), ctx.p)};
}

Fp2 fp2_pow(const Fp2Ctx& ctx, Fp2 u, i64 e) {
    Fp2 r{1, 0};
    Fp2 b = u;
    while (e > 0) {
        if (e & 1) r = fp2_mul(ctx, r, b);
        b = fp2_mul(ctx, b, b);
        e >>= 1;
    }
    return r;
}

using Poly = std::vector<Fp2>;

void poly_trim(Poly& f) {
    while (!f.empty() && fp2_is_zero(f.back())) f.pop_back();
}

Poly poly_add(const Fp2Ctx& ctx, const Poly& a, const Poly& b) {
    Poly r(std::max(a.size(), b.size()), Fp2{0, 0});
    for (std::size_t i = 0; i < r.size(); ++i) {
        Fp2 u = (i < a.size()) ? a[i] : Fp2{0, 0};
        Fp2 v = (i < b.size()) ? b[i] : Fp2{0, 0};
        r[i] = fp2_add(ctx, u, v);
    }
    poly_trim(r);
    return r;
}

Poly poly_mul(const Fp2Ctx& ctx, const Poly& a, const Poly& b) {
    if (a.empty() || b.empty()) return {};
    Poly r(a.size() + b.size() - 1, Fp2{0, 0});
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (fp2_is_zero(a[i])) continue;
        for (std::size_t j = 0; j < b.size(); ++j) {
            if (fp2_is_zero(b[j])) continue;
            r[i + j] = fp2_add(ctx, r[i + j], fp2_mul(ctx, a[i], b[j]));
        }
    }
    poly_trim(r);
    return r;
}

Poly poly_pow(const Fp2Ctx& ctx, const Poly& base, i64 e) {
    Poly r{Fp2{1, 0}};
    Poly b = base;
    while (e > 0) {
        if (e & 1) r = poly_mul(ctx, r, b);
        b = poly_mul(ctx, b, b);
        e >>= 1;
    }
    return r;
}

Poly poly_diff(const Fp2Ctx& ctx, const Poly& a) {
    if (a.size() <= 1) return {};
    Poly r(a.size() - 1, Fp2{0, 0});
    for (std::size_t i = 1; i < a.size(); ++i) {
        Fp2 k{static_cast<i64>(i % static_cast<std::size_t>(ctx.p)), 0};
        r[i - 1] = fp2_mul(ctx, k, a[i]);
    }
    poly_trim(r);
    return r;
}

Poly poly_mod(const Fp2Ctx& ctx, Poly a, const Poly& b) {
    poly_trim(a);
    if (b.empty()) throw std::runtime_error("poly_mod by zero");
    Fp2 inv_lb = fp2_inv(ctx, b.back());
    while (a.size() >= b.size()) {
        Fp2 c = fp2_mul(ctx, a.back(), inv_lb);
        std::size_t shift = a.size() - b.size();
        for (std::size_t i = 0; i < b.size(); ++i) {
            a[shift + i] = fp2_sub(ctx, a[shift + i], fp2_mul(ctx, c, b[i]));
        }
        poly_trim(a);
    }
    return a;
}

int poly_gcd_deg(const Fp2Ctx& ctx, Poly a, Poly b) {
    poly_trim(a);
    poly_trim(b);
    while (!b.empty()) {
        Poly r = poly_mod(ctx, std::move(a), b);
        a = std::move(b);
        b = std::move(r);
    }
    return static_cast<int>(a.size()) - 1;
}

// Exact rational struct for valuation margin checks
struct Rat {
    i64 num;
    i64 den;
};

bool rat_lt(Rat a, Rat b) {
    return static_cast<i128>(a.num) * b.den < static_cast<i128>(b.num) * a.den;
}

Rat rat_add(Rat a, Rat b) {
    return {a.num * b.den + b.num * a.den, a.den * b.den};
}

Rat rat_mul(Rat a, i64 k) {
    return {a.num * k, a.den};
}

std::string fmt_ld(ld x, int prec = 19) {
    std::ostringstream oss;
    oss << std::setprecision(prec) << std::scientific << x;
    return oss.str();
}

} // namespace

int main(int argc, char** argv) {
    std::string out_path = "results_cpp.json";
    if (argc >= 2) out_path = argv[1];

    std::ofstream out(out_path);
    if (!out) {
        std::cerr << "Failed to open output file: " << out_path << "\n";
        return 1;
    }

    out << "{\n";
    out << "  \"compiler\": \"ISO C++17\",\n";

    // 1. Exact determinant identity det(zI - B_d) == (z - (d-1)) * Phi_d(z) for d = 2..64
    bool det_all_ok = true;
    int det_count = 0;
    const std::array<int, 7> z_pts{-3, -1, 0, 1, 2, 5, 11};
    for (int d = 2; d <= 64; ++d) {
        Mat4 B = make_Bd(d);
        i128 m = d - 1;
        for (int z : z_pts) {
            i128 lhs = det_zI_minus_B(B, z);
            i128 rhs = (static_cast<i128>(z) - m) * phi_eval_int(d, z);
            if (lhs != rhs) det_all_ok = false;
            ++det_count;
        }
    }
    out << "  \"det_identity_ok\": " << (det_all_ok ? "true" : "false") << ",\n";
    out << "  \"det_checks\": " << det_count << ",\n";

    // 2. Exact intersection sequence I_d(n) = (1,1,0,0) B_d^n (1,1,0,0)^T vs 4-term recurrence
    bool seq_all_ok = true;
    out << "  \"intersection_sequences\": {\n";
    for (int d = 2; d <= 12; ++d) {
        Mat4 B = make_Bd(d);
        Vec4 v{1, 1, 0, 0};
        const i128 m = d - 1;
        const i128 dd = d;
        const i128 a = 2 * dd * dd - dd - 3;
        const i128 b = 2 * dd * dd - 4 * dd + 3;
        // (z - m)(z^3 - a z^2 + b z - m) = z^4 - (a+m) z^3 + (b+a*m) z^2 - (m+b*m) z + m^2
        const i128 c3 = a + m;
        const i128 c2 = b + a * m;
        const i128 c1 = m + b * m;
        const i128 c0 = m * m;
        std::vector<i128> seq;
        const int nmax = (d == 2) ? 25 : 10;
        for (int n = 0; n <= nmax; ++n) {
            seq.push_back(v[0] + v[1]);
            v = matvec(B, v);
        }
        for (int n = 4; n <= nmax; ++n) {
            i128 rec = c3 * seq[static_cast<std::size_t>(n - 1)]
                     - c2 * seq[static_cast<std::size_t>(n - 2)]
                     + c1 * seq[static_cast<std::size_t>(n - 3)]
                     - c0 * seq[static_cast<std::size_t>(n - 4)];
            if (rec != seq[static_cast<std::size_t>(n)]) seq_all_ok = false;
        }
        if (d == 2) {
            for (int n = 0; n <= nmax; ++n) {
                if (seq[static_cast<std::size_t>(n)] != 8 * static_cast<i128>(n) * n + 2) {
                    seq_all_ok = false;
                }
            }
        }
        out << "    \"" << d << "\": [";
        for (std::size_t i = 0; i < seq.size(); ++i) {
            if (i > 0) out << ", ";
            out << "\"" << i128_to_str(seq[i]) << "\"";
        }
        out << "]" << (d < 12 ? "," : "") << "\n";
    }
    out << "  },\n";
    out << "  \"seq_recurrence_and_d2_ok\": " << (seq_all_ok ? "true" : "false") << ",\n";

    // 3. Long-double root solver for Phi_d, W2 gap, and asymptotic expansion residual
    std::vector<int> degrees;
    for (int d = 2; d <= 30; ++d) degrees.push_back(d);
    for (int d : {50, 100, 250, 500, 1000}) degrees.push_back(d);

    out << "  \"spectral\": {\n";
    for (std::size_t idx = 0; idx < degrees.size(); ++idx) {
        int d = degrees[idx];
        auto roots = solve_phi_roots(d);
        ld rho = std::abs(roots[0]);
        ld conj_max = std::max(std::abs(roots[1]), std::abs(roots[2]));
        ld dd = static_cast<ld>(d);
        ld w2_term = 2.0L * dd * dd - 3.0L * dd;
        ld lam_w2 = 0.5L * (w2_term + std::sqrt(w2_term * w2_term - 4.0L * (dd - 1.0L)));
        ld gap = rho - lam_w2;
        ld ent_gap = std::log(rho) - std::log(lam_w2);
        ld asym = 2.0L * dd * dd - dd - 4.0L
                + 1.5L / dd
                - 2.75L / (dd * dd)
                + (21.0L / 8.0L) / (dd * dd * dd)
                - (109.0L / 16.0L) / (dd * dd * dd * dd)
                + (247.0L / 32.0L) / (dd * dd * dd * dd * dd);
        ld resid_d6 = (rho - asym) * std::pow(dd, 6.0L);
        out << "    \"" << d << "\": {"
            << "\"rho\": \"" << fmt_ld(rho) << "\", "
            << "\"conj_max\": \"" << fmt_ld(conj_max) << "\", "
            << "\"lam_w2\": \"" << fmt_ld(lam_w2) << "\", "
            << "\"gap\": \"" << fmt_ld(gap) << "\", "
            << "\"entropy_gap\": \"" << fmt_ld(ent_gap) << "\", "
            << "\"asym_resid_d6\": \"" << fmt_ld(resid_d6, 12) << "\""
            << "}" << (idx + 1 < degrees.size() ? "," : "") << "\n";
    }
    out << "  },\n";

    // 4. Normalized ratio convergence I_d(n+1)/I_d(n) and I_d(n)^(1/n) for d = 3, 4, 5, 10
    out << "  \"convergence\": {\n";
    const std::array<int, 4> conv_ds{3, 4, 5, 10};
    const std::array<int, 5> conv_ns{10, 20, 40, 80, 160};
    for (std::size_t ci = 0; ci < conv_ds.size(); ++ci) {
        int d = conv_ds[ci];
        ld m = static_cast<ld>(d - 1);
        ld dd = static_cast<ld>(d);
        std::array<std::array<ld, 4>, 4> B{{
            {m, 2.0L, 1.0L, 0.0L},
            {dd * m * m, (2.0L * dd + 1.0L) * m, dd * m, 1.0L},
            {0.0L, -2.0L * dd, -1.0L, 0.0L},
            {-2.0L * dd * m * m, -4.0L * dd * m, -2.0L * dd * m, -1.0L}
        }};
        std::array<ld, 4> v{1.0L, 1.0L, 0.0L, 0.0L};
        ld log_scale = 0.0L;
        ld prev_val = v[0] + v[1];
        ld prev_log = std::log(prev_val);
        out << "    \"" << d << "\": {";
        bool first_n = true;
        for (int n = 1; n <= 160; ++n) {
            std::array<ld, 4> w{0.0L, 0.0L, 0.0L, 0.0L};
            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j < 4; ++j) {
                    w[static_cast<std::size_t>(i)] += B[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] * v[static_cast<std::size_t>(j)];
                }
            }
            ld mx = 0.0L;
            for (ld x : w) mx = std::max(mx, std::abs(x));
            for (ld& x : w) x /= mx;
            ld cur_log = log_scale + std::log(mx) + std::log(w[0] + w[1]);
            if (std::find(conv_ns.begin(), conv_ns.end(), n) != conv_ns.end()) {
                ld ratio = std::exp(cur_log - prev_log);
                ld root_n = std::exp(cur_log / static_cast<ld>(n));
                if (!first_n) out << ", ";
                first_n = false;
                out << "\"" << n << "\": {\"ratio\": \"" << fmt_ld(ratio) << "\", \"nth_root\": \"" << fmt_ld(root_n) << "\"}";
            }
            log_scale += std::log(mx);
            prev_log = cur_log;
            v = w;
        }
        out << "}" << (ci + 1 < conv_ds.size() ? "," : "") << "\n";
    }
    out << "  },\n";

    // 5. Finite-field F_p / F_{p^2} checks of F_d(X,Y,Z) for odd p | d
    const std::vector<std::pair<int, int>> dp_pairs{
        {3, 3}, {5, 5}, {6, 3}, {7, 7}, {9, 3}, {10, 5}, {11, 11},
        {12, 3}, {13, 13}, {14, 7}, {15, 3}, {15, 5}, {21, 3}, {21, 7}
    };
    bool ff_all_ok = true;
    out << "  \"odd_p_div_d_checks\": [\n";
    for (std::size_t idx = 0; idx < dp_pairs.size(); ++idx) {
        int d = dp_pairs[idx].first;
        int p = dp_pairs[idx].second;
        Fp2Ctx ctx{p, find_non_residue(p)};
        // f(x) = x^d + x^(d-1) + 1
        Poly f(static_cast<std::size_t>(d) + 1, Fp2{0, 0});
        f[0] = {1, 0};
        f[static_cast<std::size_t>(d - 1)] = {1, 0};
        f[static_cast<std::size_t>(d)] = {1, 0};
        Poly df = poly_diff(ctx, f);
        int g2_gcd = poly_gcd_deg(ctx, f, df);
        bool f0_nz = !fp2_is_zero(f[0]);
        // F_X(x,1,0) = -x^(d-2), F_Y(x,1,0) = x^(d-1)
        Poly fx_inf(static_cast<std::size_t>(d - 1), Fp2{0, 0});
        fx_inf[static_cast<std::size_t>(d - 2)] = {p - 1, 0};
        Poly fy_inf(static_cast<std::size_t>(d), Fp2{0, 0});
        fy_inf[static_cast<std::size_t>(d - 1)] = {1, 0};
        int g3_gcd_x = poly_gcd_deg(ctx, f, fx_inf);
        int g3_gcd_y = poly_gcd_deg(ctx, f, fy_inf);
        // Check Fermat partials mod p vanish identically: d % p == 0
        bool fermat_singular = (d % p == 0);

        // Search for s in F_p first, then F_{p^2}, with s != 0, -1 and 1+s+s^d != 0
        Fp2 s_chosen{0, 0};
        bool found_s = false;
        for (i64 b = 0; b < p && !found_s; ++b) {
            for (i64 a = 0; a < p && !found_s; ++a) {
                Fp2 s{a, b};
                if (fp2_is_zero(s)) continue;
                if (fp2_is_zero(fp2_add(ctx, s, {1, 0}))) continue;
                Fp2 val = fp2_add(ctx, fp2_add(ctx, {1, 0}, s), fp2_pow(ctx, s, d));
                if (fp2_is_zero(val)) continue;
                s_chosen = s;
                found_s = true;
            }
        }
        // Build G_s(x) = x^D * (x^d + y^d + x^(d-1)*y - x - y), y = (s*x^(d-1)-(1+s))/x^(d-2), D = d*(d-2)
        int D = d * (d - 2);
        Fp2 one{1, 0};
        Fp2 neg1{p - 1, 0};
        Fp2 sp1 = fp2_add(ctx, s_chosen, one);
        Poly num_y(static_cast<std::size_t>(d), Fp2{0, 0});
        num_y[0] = fp2_mul(ctx, neg1, sp1);
        num_y[static_cast<std::size_t>(d - 1)] = s_chosen;

        Poly G(static_cast<std::size_t>(D + d + 1), Fp2{0, 0});
        G[static_cast<std::size_t>(D + d)] = one;
        G = poly_add(ctx, G, poly_pow(ctx, num_y, d));

        Poly t3(static_cast<std::size_t>(D + 1 + num_y.size()), Fp2{0, 0});
        for (std::size_t i = 0; i < num_y.size(); ++i) t3[static_cast<std::size_t>(D + 1) + i] = num_y[i];
        poly_trim(t3);
        G = poly_add(ctx, G, t3);

        Poly t4(static_cast<std::size_t>(D + 2), Fp2{0, 0});
        t4[static_cast<std::size_t>(D + 1)] = neg1;
        G = poly_add(ctx, G, t4);

        int shift5 = D - (d - 2);
        Poly t5(static_cast<std::size_t>(shift5) + num_y.size(), Fp2{0, 0});
        for (std::size_t i = 0; i < num_y.size(); ++i) {
            t5[static_cast<std::size_t>(shift5) + i] = fp2_mul(ctx, neg1, num_y[i]);
        }
        poly_trim(t5);
        G = poly_add(ctx, G, t5);

        Poly dG = poly_diff(ctx, G);
        // Check closed-form derivative: 2*(1+s)*x^(d^2-3d+1)*(1 - x^(d-1))
        int exp_lead = d * d - 3 * d + 1;
        Fp2 coef = fp2_mul(ctx, {2 % p, 0}, sp1);
        Poly dG_expected(static_cast<std::size_t>(exp_lead + d), Fp2{0, 0});
        dG_expected[static_cast<std::size_t>(exp_lead)] = coef;
        dG_expected[static_cast<std::size_t>(exp_lead + d - 1)] = fp2_mul(ctx, neg1, coef);
        poly_trim(dG_expected);
        bool deriv_match = (dG.size() == dG_expected.size());
        if (deriv_match) {
            for (std::size_t i = 0; i < dG.size(); ++i) {
                if (!fp2_eq(dG[i], dG_expected[i])) deriv_match = false;
            }
        }
        int gs_deg = static_cast<int>(G.size()) - 1;
        int gs_gcd = poly_gcd_deg(ctx, G, dG);
        bool gs_c0_nz = !G.empty() && !fp2_is_zero(G[0]);
        bool row_ok = found_s && (g2_gcd == 0) && f0_nz && (g3_gcd_x == 0) && (g3_gcd_y == 0)
                      && fermat_singular && (gs_deg == d * (d - 1)) && gs_c0_nz && deriv_match && (gs_gcd == 0);
        if (!row_ok) ff_all_ok = false;

        out << "    {\"d\": " << d << ", \"p\": " << p
            << ", \"s\": [" << s_chosen.a << ", " << s_chosen.b << "]"
            << ", \"nr\": " << ctx.nr
            << ", \"g2_gcd_deg\": " << g2_gcd
            << ", \"g3_gcd_x\": " << g3_gcd_x
            << ", \"g3_gcd_y\": " << g3_gcd_y
            << ", \"fermat_singular\": " << (fermat_singular ? "true" : "false")
            << ", \"gs_deg\": " << gs_deg
            << ", \"gs_c0_nz\": " << (gs_c0_nz ? "true" : "false")
            << ", \"deriv_identity_ok\": " << (deriv_match ? "true" : "false")
            << ", \"gs_gcd_deg\": " << gs_gcd
            << ", \"ok\": " << (row_ok ? "true" : "false")
            << "}" << (idx + 1 < dp_pairs.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"ff_all_ok\": " << (ff_all_ok ? "true" : "false") << ",\n";

    // 6. Exact rational valuation-margin checks for d = 3..20 (steps j = 1..12)
    bool val_ok = true;
    int val_checks = 0;
    for (int d = 3; d <= 20; ++d) {
        i64 m = d - 1;
        i64 denom = 1;
        for (int j = 1; j <= 12; ++j) {
            // Avoid overflow for d=20, m=19: 19^12 ~ 2.2e15 < 9e18 (int64 max!)
            if (denom > (std::numeric_limits<i64>::max() / m)) break;
            denom *= m;
            Rat s{1, denom};
            // Transverse derivative: s < m*s and s < 2
            if (!rat_lt(s, rat_mul(s, m))) val_ok = false;
            if (!rat_lt(s, Rat{2, 1})) val_ok = false;
            // New variable (p | d, F_0 unperturbed):
            if (!rat_lt(rat_mul(s, d), rat_mul(s, d * m))) val_ok = false;
            if (j >= 2) {
                if (!rat_lt(rat_mul(s, d), Rat{2 + 0, 1})) val_ok = false;
                if (!rat_lt(rat_mul(s, d), Rat{1, 1})) val_ok = false; // ds < 1 <= d - k'
            }
            // New variable (p | (d-1), F perturbed with t^{2d} y^2 and sum c_i = 0):
            if (j % 2 == 1 && j > 1) {
                if (!rat_lt(rat_mul(s, m), Rat{1, 1})) val_ok = false;
                if (!rat_lt(rat_mul(s, d * m), rat_add(Rat{2 * d, 1}, rat_mul(s, 2)))) val_ok = false;
            }
            if (j % 2 == 0) {
                if (!rat_lt(rat_mul(s, d * m), rat_add(Rat{2, 1}, rat_mul(s, d - 2)))) val_ok = false;
                if (!rat_lt(rat_mul(s, d * m), rat_add(Rat{2, 1}, rat_mul(s, m)))) val_ok = false;
            }
            ++val_checks;
        }
    }
    out << "  \"valuation_margins_ok\": " << (val_ok ? "true" : "false") << ",\n";
    out << "  \"valuation_checks\": " << val_checks << "\n";
    out << "}\n";
    out.close();

    if (!det_all_ok || !seq_all_ok || !ff_all_ok || !val_ok) {
        std::cerr << "CPP verification failed: det=" << det_all_ok
                  << " seq=" << seq_all_ok << " ff=" << ff_all_ok << " val=" << val_ok << "\n";
        return 1;
    }
    std::cout << "verify_cpp PASSED: det_checks=" << det_count
              << " ff_pairs=" << dp_pairs.size()
              << " val_checks=" << val_checks << "\n";
    return 0;
}
