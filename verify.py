#!/usr/bin/env python3
"""Independent multi-engine verification for PC-2305.

Covers:
  T1: Full (2d^2+2)x(2d^2+2) matrix conjugacy [W1 Prop 7.4-7.6, Lemma 7.7],
      4x4 quotient B_d, exact characteristic polynomial & intersection recurrence,
      and exact degree-2 closed form I_2(n) = 8n^2 + 2.
  T2: Certified 80-dps python-flint Arb root enclosures for Phi_d(z), Pisot
      property, discriminant sign, Q-irreducibility, O(d^-5) asymptotics,
      gap to [W2 Thm 1.2] Fermat lower bound, and I_d(n)^(1/n) convergence.
  T3: Odd characteristic p | d (d >= 3): exact F_p / F_{p^2} verification of
      F_d(X,Y,Z) = X^d + Y^d + X^(d-1)Y - XZ^(d-1) - YZ^(d-1) for (G1)-(G3),
      Gauss-map separability of degree d(d-1), exact derivative identity, and
      Fermat singularity failure when p | d.
  T4: Actual witness-polynomial Newton-polygon, exact lowest-valuation-term
      branch tracking, and Sylvester resultant certificates for both p | d
      (unperturbed F_0) and accepted #9506's p | (d-1) (perturbed F), plus
      explicit adversarial failure demonstrations (eta=0 and sum c_i != 0).
  T5: Dynamic cross-check against literature claims [W1, W2] and #9506.
  T6: Cross-check against compiled zero-warning ISO C++17 binary output.

Refuses Python optimization flags (-O / PYTHONOPTIMIZE) with exit code 2.
Zero hardcoded booleans in checked_by_calculation audit output.
"""

import os
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

import argparse
import hashlib
import json
from fractions import Fraction
import re
from pathlib import Path

import flint
import sympy as sp


# ---------- Helpers for T1: Matrices & Recurrences ----------

def build_full_matrices(d: int):
    """Build full (2d^2+2)x(2d^2+2) matrices M_s, M_r, M_b = M_r*M_s, Psi, Pi from [W1]."""
    assert d >= 2
    m = d - 1
    n_inf = 2 * d
    n_iso = 2 * d * m
    dim = 2 + n_inf + n_iso

    # M_r from [W1 Prop 7.5]
    Mr = sp.zeros(dim, dim)
    Mr[0, 0] = 1
    Mr[1, 0] = d * m
    Mr[1, 1] = 1
    for j in range(n_inf):
        Mr[2 + j, 2 + j] = 1
    for j in range(n_iso):
        ridx = 2 + n_inf + j
        Mr[1, ridx] = 1
        Mr[ridx, 0] = -1
        Mr[ridx, ridx] = -1

    # M_s deduced from [W1 Prop 7.4] and M_b = M_r * M_s in [W1 Prop 7.6]
    # s_*(C0) = m C0, s_*(D0) = 2 C0 + m D0 - sum E_inf - 2 sum E_iso?
    # Let's build M_s directly from [W1 Prop 7.4]:
    # s_*(E_j^inf) = C0 - E_j^inf
    # s_*(E_j^{+-i}) = E_j^{+-i}
    # Using J_P symmetry: J_P * M_s = M_s^T * J_P (self-adjointness of s):
    # (M_s)_{k, 0} = - (M_s)_{1, k} for k >= 2, and (M_s)_{k, 1} = - (M_s)_{0, k} for k >= 2.
    Ms = sp.zeros(dim, dim)
    Ms[0, 0] = m
    Ms[0, 1] = 2
    Ms[1, 1] = m
    for j in range(n_inf):
        idx = 2 + j
        Ms[0, idx] = 1
        Ms[idx, idx] = -1
        Ms[idx, 1] = -1
    for j in range(n_iso):
        idx = 2 + n_inf + j
        Ms[idx, idx] = 1

    Mb_prod = Mr * Ms

    # Explicit M_b from [W1 Prop 7.6 eq. (38)]
    Mb_eq38 = sp.zeros(dim, dim)
    Mb_eq38[0, 0] = m
    Mb_eq38[0, 1] = 2
    Mb_eq38[1, 0] = d * m * m
    Mb_eq38[1, 1] = (2 * d + 1) * m
    for j in range(n_inf):
        idx = 2 + j
        Mb_eq38[0, idx] = 1
        Mb_eq38[1, idx] = d * m
        Mb_eq38[idx, 1] = -1
        Mb_eq38[idx, idx] = -1
    for j in range(n_iso):
        idx = 2 + n_inf + j
        Mb_eq38[1, idx] = 1
        Mb_eq38[idx, 0] = -m
        Mb_eq38[idx, 1] = -2
        for k in range(n_inf):
            Mb_eq38[idx, 2 + k] = -1
        Mb_eq38[idx, idx] = -1

    # Conjugating matrices Psi and Pi from [W1 Lemma 7.7]
    Psi = sp.eye(dim)
    for j in range(n_inf):
        Psi[2, 2 + j] = 1
    for j in range(1, n_inf):
        Psi[2 + j, 2 + j] = -1
    iso0 = 2 + n_inf
    for j in range(n_iso):
        Psi[iso0, iso0 + j] = 1
    for j in range(1, n_iso):
        Psi[iso0 + j, iso0 + j] = -1

    # Permutation putting indices [0, 1, 2, iso0] first, keeping rest in order
    perm = [0, 1, 2, iso0] + [i for i in range(3, iso0)] + [i for i in range(iso0 + 1, dim)]
    return Mr, Ms, Mb_prod, Mb_eq38, Psi, perm


def build_Bd(d: int) -> sp.Matrix:
    m = d - 1
    return sp.Matrix([
        [m, 2, 1, 0],
        [d * m * m, (2 * d + 1) * m, d * m, 1],
        [0, -2 * d, -1, 0],
        [-2 * d * m * m, -4 * d * m, -2 * d * m, -1],
    ])


def phi_coeffs(d: int):
    """Return [c0, c1, c2, c3] for Phi_d(z) = z^3 - (2d^2-d-3)z^2 + (2d^2-4d+3)z - (d-1)."""
    return [-(d - 1), 2 * d * d - 4 * d + 3, -(2 * d * d - d - 3), 1]


def verify_phi_polynomial(d: int, B: sp.Matrix, coeffs_override=None) -> bool:
    z = sp.Symbol("z")
    coeffs = phi_coeffs(d) if coeffs_override is None else coeffs_override
    phi = sum(c * z**i for i, c in enumerate(coeffs))
    expected = sp.expand((z - (d - 1)) * phi)
    actual = sp.expand(B.charpoly(z).as_expr())
    return sp.simplify(actual - expected) == 0


def run_t1(check_d_full=range(2, 11), check_d_quot=range(2, 65)):
    z = sp.Symbol("z")
    u, v = sp.symbols("u v")
    full_ok = True
    full_details = []
    for d in check_d_full:
        Mr, Ms, Mb_prod, Mb_eq38, Psi, perm = build_full_matrices(d)
        eq_match = (Mb_prod == Mb_eq38)
        dim = Mb_eq38.rows
        # Check Psi is involutive: Psi*Psi == I
        psi_inv_ok = (Psi * Psi == sp.eye(dim))
        # Conjugated matrix M_conj = Pi * Psi * Mb * Psi * Pi^T
        M_tmp = Psi * Mb_eq38 * Psi
        M_conj = M_tmp.extract(perm, perm)
        B_expected = build_Bd(d)
        top_left_ok = (M_conj[:4, :4] == B_expected)
        top_right_ok = (M_conj[:4, 4:] == sp.zeros(4, dim - 4))
        bot_right_ok = (M_conj[4:, 4:] == -sp.eye(dim - 4))
        # Intersection-sequence agreement on symbolic (u, v) for d <= 8, n = 0..6
        sym_seq_ok = True
        if d <= 8:
            vec_full = sp.Matrix([u, v] + [0] * (dim - 2))
            vec_red = sp.Matrix([u, v, 0, 0])
            dual_full = sp.Matrix([v, u] + [0] * (dim - 2)).T
            dual_red = sp.Matrix([v, u, 0, 0]).T
            for _ in range(7):
                if sp.expand((dual_full * vec_full)[0] - (dual_red * vec_red)[0]) != 0:
                    sym_seq_ok = False
                vec_full = Mb_eq38 * vec_full
                vec_red = B_expected * vec_red
        # Verify J_P self-adjointness of M_s and M_r
        JP = sp.zeros(dim, dim)
        JP[0, 1] = 1
        JP[1, 0] = 1
        for k in range(2, dim):
            JP[k, k] = -1
        ms_sym_ok = (JP * Ms == Ms.T * JP)
        mr_inv_ok = (Mr * Mr == sp.eye(dim))
        ok = all([eq_match, psi_inv_ok, top_left_ok, top_right_ok, bot_right_ok, sym_seq_ok, ms_sym_ok, mr_inv_ok])
        if not ok:
            full_ok = False
        full_details.append({
            "d": d,
            "dim": dim,
            "mb_prod_eq_38": eq_match,
            "psi_involutive": psi_inv_ok,
            "mr_involutive": mr_inv_ok,
            "ms_self_adjoint": ms_sym_ok,
            "block_conjugacy_ok": top_left_ok and top_right_ok and bot_right_ok,
            "symbolic_seq_ok": sym_seq_ok,
        })

    # Quotient & irreducibility checks for d = 2..64
    quot_ok = True
    irred_ok = True
    seqs = {}
    for d in check_d_quot:
        B = build_Bd(d)
        if not verify_phi_polynomial(d, B):
            quot_ok = False
        if d >= 3:
            c = phi_coeffs(d)
            phi = sum(c[i] * z**i for i in range(4))
            fl = sp.factor_list(phi, domain=sp.QQ)
            if len(fl[1]) != 1 or fl[1][0][1] != 1:
                irred_ok = False
        if d <= 12:
            vec = sp.Matrix([1, 1, 0, 0])
            nmax = 25 if d == 2 else 10
            seq = []
            for _ in range(nmax + 1):
                seq.append(int((vec[0] + vec[1])))
                vec = B * vec
            seqs[str(d)] = [str(x) for x in seq]
            # Check degree-4 recurrence
            m = d - 1
            a = 2 * d * d - d - 3
            b = 2 * d * d - 4 * d + 3
            for n in range(4, nmax + 1):
                rec = (a + m) * seq[n - 1] - (b + a * m) * seq[n - 2] + (m + b * m) * seq[n - 3] - m * m * seq[n - 4]
                if rec != seq[n]:
                    quot_ok = False

    # Check d = 2 exact closed form I_2(n) = 8 n^2 + 2 and Jordan block
    B2 = build_Bd(2)
    _, J2 = B2.jordan_form()
    d2_seq = [int(x) for x in seqs["2"]]
    d2_closed_ok = all(d2_seq[n] == 8 * n * n + 2 for n in range(len(d2_seq)))
    # Check Jordan structure of B2: one 3x3 block at 1 and one 1x1 block at 1
    d2_jordan_ok = (J2.trace() == 4 and (B2 - sp.eye(4)).rank() == 2 and (B2 - sp.eye(4))**2 != sp.zeros(4, 4) and (B2 - sp.eye(4))**3 == sp.zeros(4, 4))

    return {
        "full_ok": full_ok,
        "full_details": full_details,
        "quot_d2_64_ok": quot_ok,
        "irred_d3_64_ok": irred_ok,
        "d2_closed_form_ok": d2_closed_ok,
        "d2_jordan_ok": d2_jordan_ok,
        "intersection_sequences": seqs,
    }


# ---------- Helpers for T2: 80-dps python-flint Arb ----------

def arb_eval_phi(coeffs, x: flint.arb) -> flint.arb:
    return ((coeffs[3] * x + coeffs[2]) * x + coeffs[1]) * x + coeffs[0]


def arb_eval_dphi(coeffs, x: flint.arb) -> flint.arb:
    return (3 * coeffs[3] * x + 2 * coeffs[2]) * x + coeffs[1]


def acb_eval_phi(coeffs, x: flint.acb) -> flint.acb:
    return ((coeffs[3] * x + coeffs[2]) * x + coeffs[1]) * x + coeffs[0]


def acb_eval_dphi(coeffs, x: flint.acb) -> flint.acb:
    return (3 * coeffs[3] * x + 2 * coeffs[2]) * x + coeffs[1]


def certified_real_root(coeffs, lo: flint.arb, hi: flint.arb) -> flint.arb:
    """Bisect + certified interval Newton on a simple real root inside [lo, hi]."""
    assert arb_eval_phi(coeffs, lo) * arb_eval_phi(coeffs, hi) < 0
    a, b = lo, hi
    for _ in range(30):
        mid = (a + b) / 2
        if arb_eval_phi(coeffs, a) * arb_eval_phi(coeffs, mid) < 0:
            b = mid
        else:
            a = mid
    # Interval Newton contraction starting from a bracket of width <= 2^-30*(hi-lo)
    x = a.union(b)
    for _ in range(10):
        mid = flint.arb(x.mid())
        f_mid = arb_eval_phi(coeffs, mid)
        df_x = arb_eval_dphi(coeffs, x)
        assert not df_x.contains(0)
        cand = mid - f_mid / df_x
        inter = x.intersection(cand)
        if inter is not None:
            x = inter
    # Certify unique simple root via Brouwer / interval Newton contraction:
    # if N(pad) is strictly contained in pad and f'(pad) excludes 0, a unique simple root lies in N(pad).
    pad = flint.arb(x.mid(), flint.arb("1e-72"))
    df_pad = arb_eval_dphi(coeffs, pad)
    assert not df_pad.contains(0)
    nc = flint.arb(pad.mid()) - arb_eval_phi(coeffs, flint.arb(pad.mid())) / df_pad
    assert nc in pad
    assert nc.rad() < flint.arb("1e-75")
    assert arb_eval_phi(coeffs, nc).contains(0)
    return nc


def certified_cubic_roots_arb(d: int, coeffs_override=None):
    """Return (rho_ball, conj_max_ball, disc_int, is_pisot, all_real, roots_list)."""
    prev_dps = flint.ctx.dps
    if prev_dps < 100:
        flint.ctx.dps = 100
    c = phi_coeffs(d) if coeffs_override is None else coeffs_override
    c0, c1, c2, c3 = c
    assert c3 == 1
    # Exact cubic discriminant: b^2 c^2 - 4 a c^3 - 4 b^3 d - 27 a^2 d^2 + 18 abcd
    # For z^3 + c2 z^2 + c1 z + c0:
    disc = c2 * c2 * c1 * c1 - 4 * c1**3 - 4 * c2**3 * c0 - 27 * c0**2 + 18 * c2 * c1 * c0

    if d == 2 and coeffs_override is None:
        one = flint.arb(1)
        return one, one, disc, False, True, [one, one, one]

    if disc > 0:
        # 3 distinct real roots. For Phi_d (d >= 4): in (0, 1/2), (1/2, 1), and (2d^2-d-5, 2d^2-d-3)
        r1 = certified_real_root(c, flint.arb(0), flint.arb(1) / 2)
        r2 = certified_real_root(c, flint.arb(1) / 2, flint.arb(1))
        r3 = certified_real_root(c, flint.arb(2 * d * d - d - 5), flint.arb(2 * d * d - d - 3))
        roots = [r3, r2, r1]
        conj_max = max(abs(r1), abs(r2), key=lambda z: z.upper())
        is_pisot = bool((abs(r1) < 1) and (abs(r2) < 1) and (r3 > 1))
        return r3, conj_max, disc, is_pisot, True, roots
    else:
        # 1 real root (in (2d^2-d-5, 2d^2-d-3)) + 1 complex conjugate pair.
        r_real = certified_real_root(c, flint.arb(2 * d * d - d - 5), flint.arb(2 * d * d - d - 3))
        # By Vieta: r_real * |z_+|^2 = -c0 = d - 1  => |z_+| = sqrt(-c0 / r_real)
        mod_sq = flint.arb(-c0) / r_real
        assert mod_sq > 0
        conj_mod = mod_sq.sqrt()
        # Real part of z_pm: (-c2 - r_real) / 2
        re_z = (flint.arb(-c2) - r_real) / 2
        im_sq = mod_sq - re_z * re_z
        assert im_sq > 0
        im_z = im_sq.sqrt()
        zp = flint.acb(re_z, im_z)
        # Verify residual contains 0
        assert acb_eval_phi(c, zp).contains(0)
        is_pisot = bool((conj_mod < 1) and (r_real > 1))
        return r_real, conj_mod, disc, is_pisot, False, [r_real, zp, zp.conjugate()]


def derive_asymptotic_coeffs(order: int = 6):
    """Symbolically derive rho_d = 2d^2 - d - 4 + sum_{k=1..order} c_k / d^k."""
    u = sp.Symbol("u")
    cs = [sp.Symbol(f"c{k}") for k in range(1, order + 1)]
    z = 2 / u**2 - 1 / u - 4 + sum(cs[k - 1] * u**k for k in range(1, order + 1))
    phi = z**3 - (2 / u**2 - 1 / u - 3) * z**2 + (2 / u**2 - 4 / u + 3) * z - (1 / u - 1)
    ser = sp.series(sp.expand(phi * u**4), u, 0, order + 1).removeO()
    poly_u = sp.Poly(sp.expand(ser), u)
    sol = {}
    for k in range(1, order + 1):
        eq = sp.expand(poly_u.coeff_monomial(u**k).subs(sol))
        val = sp.solve(eq, cs[k - 1])[0]
        sol[cs[k - 1]] = sp.Rational(val)
    return [sol[c] for c in cs]


def _parse_arb_float(s: str) -> float:
    m = re.search(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", s)
    assert m is not None, f"cannot parse arb string: {s!r}"
    return float(m.group(0))


def run_t2():
    flint.ctx.dps = 100
    asym_fracs = derive_asymptotic_coeffs(6)
    expected_c1_c5 = [sp.Rational(3, 2), sp.Rational(-11, 4), sp.Rational(21, 8), sp.Rational(-109, 16), sp.Rational(247, 32)]
    asym_match_ok = (asym_fracs[:5] == expected_c1_c5)
    c6_exact = asym_fracs[5]

    degrees = list(range(2, 31)) + [50, 100, 250, 500, 1000]
    spectral = {}
    all_pisot_ok = True
    all_bounds_ok = True
    all_disc_sign_ok = True
    all_gap_pos_ok = True
    max_width = flint.arb(0)

    for d in degrees:
        rho, conj_max, disc, is_pisot, all_real, _ = certified_cubic_roots_arb(d)
        if d >= 3:
            if not is_pisot:
                all_pisot_ok = False
            if not (rho > 2 * d * d - d - 5 and rho < 2 * d * d - d - 3):
                all_bounds_ok = False
            if d == 3 and not (disc < 0 and not all_real):
                all_disc_sign_ok = False
            if d >= 4 and not (disc > 0 and all_real):
                all_disc_sign_ok = False
            if rho.rad() > max_width:
                max_width = rho.rad()

        dd = flint.arb(d)
        w2_t = 2 * dd * dd - 3 * dd
        lam_w2 = (w2_t + (w2_t * w2_t - 4 * (dd - 1)).sqrt()) / 2
        gap = rho - lam_w2
        ent_gap = rho.log() - lam_w2.log()
        if d >= 3 and not (gap > 0 and ent_gap > 0):
            all_gap_pos_ok = False
        if d == 2 and not (abs(gap) < flint.arb("1e-70")):
            all_gap_pos_ok = False

        asym = 2 * dd * dd - dd - 4
        for k in range(1, 6):
            ck = flint.arb(int(asym_fracs[k - 1].p)) / flint.arb(int(asym_fracs[k - 1].q))
            asym = asym + ck / (dd**k)
        resid_d6 = (rho - asym) * (dd**6)

        spectral[str(d)] = {
            "rho_mid": rho.str(25, more=False, radius=False),
            "rho_rad": float(rho.rad()),
            "conj_max_mid": conj_max.str(22, more=False, radius=False),
            "lam_w2_mid": lam_w2.str(25, more=False, radius=False),
            "gap_mid": gap.str(20, more=False, radius=False),
            "entropy_gap_mid": ent_gap.str(20, more=False, radius=False),
            "disc": str(disc),
            "is_pisot": is_pisot,
            "all_real": all_real,
            "asym_resid_d6": resid_d6.str(16, more=False, radius=False),
        }

    # Check convergence of resid_d6 -> c6_exact as d -> 1000
    c6_flt = float(c6_exact)
    r50 = _parse_arb_float(spectral["50"]["asym_resid_d6"])
    r100 = _parse_arb_float(spectral["100"]["asym_resid_d6"])
    r250 = _parse_arb_float(spectral["250"]["asym_resid_d6"])
    r500 = _parse_arb_float(spectral["500"]["asym_resid_d6"])
    r1000 = _parse_arb_float(spectral["1000"]["asym_resid_d6"])
    asym_conv_ok = (abs(r1000 - c6_flt) < abs(r500 - c6_flt) < abs(r250 - c6_flt) < abs(r100 - c6_flt) < abs(r50 - c6_flt))
    asym_conv_ok = asym_conv_ok and (abs(r1000 - c6_flt) < 0.05)

    # Check convergence of I_d(n+1)/I_d(n) and I_d(n)^(1/n) to rho_d in 250-dps Arb
    conv = {}
    conv_ok = True
    for d in (3, 4, 5, 10):
        flint.ctx.dps = 250
        rho, _, _, _, _, _ = certified_cubic_roots_arb(d)
        m = d - 1
        B = flint.arb_mat([
            [m, 2, 1, 0],
            [d * m * m, (2 * d + 1) * m, d * m, 1],
            [0, -2 * d, -1, 0],
            [-2 * d * m * m, -4 * d * m, -2 * d * m, -1],
        ])
        v = flint.arb_mat([[1], [1], [0], [0]])
        prev_val = v[0, 0] + v[1, 0]
        conv[str(d)] = {}
        prev_err_ratio = None
        for n in range(1, 161):
            v = B * v
            cur_val = v[0, 0] + v[1, 0]
            if n in (10, 20, 40, 80, 160):
                ratio = cur_val / prev_val
                nth_root = cur_val**(flint.arb(1) / n)
                err_ratio = abs(ratio - rho)
                err_root = abs(nth_root - rho)
                if prev_err_ratio is not None and (prev_err_ratio > flint.arb("1e-70")):
                    if not (err_ratio < prev_err_ratio):
                        conv_ok = False
                if n == 160 and not (err_ratio < flint.arb("1e-50")):
                    conv_ok = False
                prev_err_ratio = err_ratio
                conv[str(d)][str(n)] = {
                    "ratio": ratio.str(25, more=False, radius=False),
                    "nth_root": nth_root.str(25, more=False, radius=False),
                    "abs_err_ratio": float(err_ratio.upper()),
                    "abs_err_root": float(err_root.upper()),
                }
            prev_val = cur_val
    flint.ctx.dps = 100

    return {
        "asym_coeffs": [str(x) for x in asym_fracs],
        "asym_match_ok": asym_match_ok,
        "asym_conv_ok": asym_conv_ok,
        "all_pisot_ok": all_pisot_ok,
        "all_bounds_ok": all_bounds_ok,
        "all_disc_sign_ok": all_disc_sign_ok,
        "all_gap_pos_ok": all_gap_pos_ok,
        "max_rho_rad": float(max_width),
        "conv_ok": conv_ok,
        "spectral": spectral,
        "convergence": conv,
    }


# ---------- Helpers for T3: Odd p | d explicit curve F_d over F_p / F_{p^2} ----------

def find_non_residue(p: int) -> int:
    for x in range(2, p):
        if pow(x, (p - 1) // 2, p) == p - 1:
            return x
    raise ValueError(f"No quadratic non-residue mod {p}")


class Fp2:
    def __init__(self, p: int):
        self.p = p
        self.nr = find_non_residue(p)
        self.ZERO = (0, 0)
        self.ONE = (1, 0)

    def add(self, u, v):
        return ((u[0] + v[0]) % self.p, (u[1] + v[1]) % self.p)

    def sub(self, u, v):
        return ((u[0] - v[0]) % self.p, (u[1] - v[1]) % self.p)

    def mul(self, u, v):
        return ((u[0] * v[0] + self.nr * u[1] * v[1]) % self.p,
                (u[0] * v[1] + u[1] * v[0]) % self.p)

    def inv(self, u):
        norm = (u[0] * u[0] - self.nr * u[1] * u[1]) % self.p
        if norm == 0:
            raise ZeroDivisionError("inv(0) in Fp2")
        inorm = pow(norm, self.p - 2, self.p)
        return ((u[0] * inorm) % self.p, (-u[1] * inorm) % self.p)

    def pow(self, u, e: int):
        r = self.ONE
        b = u
        while e > 0:
            if e & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r

    def ptrim(self, a):
        a = list(a)
        while a and a[-1] == self.ZERO:
            a.pop()
        return a

    def padd(self, a, b):
        n = max(len(a), len(b))
        return self.ptrim([self.add(a[i] if i < len(a) else self.ZERO, b[i] if i < len(b) else self.ZERO) for i in range(n)])

    def pmul(self, a, b):
        if not a or not b:
            return []
        r = [self.ZERO] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x == self.ZERO:
                continue
            for j, y in enumerate(b):
                if y == self.ZERO:
                    continue
                r[i + j] = self.add(r[i + j], self.mul(x, y))
        return self.ptrim(r)

    def ppow(self, a, e: int):
        r = [self.ONE]
        b = a
        while e > 0:
            if e & 1:
                r = self.pmul(r, b)
            b = self.pmul(b, b)
            e >>= 1
        return r

    def pdiff(self, a):
        return self.ptrim([self.mul((i % self.p, 0), a[i]) for i in range(1, len(a))])

    def pmod(self, a, b):
        a = self.ptrim(a)
        b = self.ptrim(b)
        inv_lb = self.inv(b[-1])
        while len(a) >= len(b):
            c = self.mul(a[-1], inv_lb)
            sh = len(a) - len(b)
            for i, bv in enumerate(b):
                a[sh + i] = self.sub(a[sh + i], self.mul(c, bv))
            a = self.ptrim(a)
        return a

    def pgcd(self, a, b):
        a, b = self.ptrim(a), self.ptrim(b)
        while b:
            a, b = b, self.pmod(a, b)
        return a


def check_Fd_odd_p_div_d(d: int, p: int, coeff_y_z: int = -1, coeff_x_z: int = -1):
    """Verify F_d(X,Y,Z) = X^d + Y^d + X^(d-1)Y + coeff_x_z*XZ^(d-1) + coeff_y_z*YZ^(d-1) mod p."""
    assert p >= 3 and p % 2 == 1 and d >= 3 and d % p == 0
    X, Y, Z = sp.symbols("X Y Z")
    F = X**d + Y**d + X**(d - 1) * Y + coeff_x_z * X * Z**(d - 1) + coeff_y_z * Y * Z**(d - 1)
    Fx = sp.diff(F, X)
    Fy = sp.diff(F, Y)
    Fz = sp.diff(F, Z)

    # (G1) Smoothness at Z = 1 and Z = 0 via exact Groebner basis over GF(p)
    gb_aff = list(sp.groebner(
        [F.subs(Z, 1), Fx.subs(Z, 1), Fy.subs(Z, 1), Fz.subs(Z, 1)],
        X, Y, modulus=p,
    ))
    gb_inf_y1 = list(sp.groebner(
        [F.subs({Z: 0, Y: 1}), Fx.subs({Z: 0, Y: 1}), Fy.subs({Z: 0, Y: 1}), Fz.subs({Z: 0, Y: 1})],
        X, modulus=p,
    ))
    inf_100_off = (int(F.subs({X: 1, Y: 0, Z: 0})) % p) != 0
    g1_smooth = (gb_aff == [1]) and (gb_inf_y1 == [1]) and inf_100_off

    # Verify Fermat curve X^d + Y^d + Z^d fails (G1) mod p
    F_ferm = X**d + Y**d + Z**d
    ferm_partials_zero = all(
        sp.Poly(sp.diff(F_ferm, v), X, Y, Z, modulus=p).is_zero for v in (X, Y, Z)
    )

    # (G2) & (G3) & Gauss separability over F_{p^2}
    K = Fp2(p)
    f = [K.ZERO] * (d + 1)
    f[0] = (int(F.subs({X: 0, Y: 1, Z: 0})) % p, 0)
    f[d - 1] = (1, 0)
    f[d] = (1, 0)
    f = K.ptrim(f)
    df = K.pdiff(f)
    g2_gcd_deg = len(K.pgcd(f, df)) - 1
    g2_ok = (len(f) - 1 == d) and (f[0] != K.ZERO) and (g2_gcd_deg == 0)

    # F_X(x,1,0) = -x^(d-2), F_Y(x,1,0) = x^(d-1)
    fx_inf = [K.ZERO] * (d - 2) + [(p - 1, 0)]
    fy_inf = [K.ZERO] * (d - 1) + [(1, 0)]
    g3_gcd_x = len(K.pgcd(f, fx_inf)) - 1
    g3_gcd_y = len(K.pgcd(f, fy_inf)) - 1
    g3_ok = (g3_gcd_x == 0) and (g3_gcd_y == 0)

    # Choose s in F_p (else F_{p^2}) with s != 0, -1, 1+s+s^d != 0
    s_chosen = None
    for b in range(p):
        for a in range(p):
            s = (a, b)
            if s == K.ZERO or K.add(s, K.ONE) == K.ZERO:
                continue
            if K.add(K.add(K.ONE, s), K.pow(s, d)) == K.ZERO:
                continue
            s_chosen = s
            break
        if s_chosen is not None:
            break
    assert s_chosen is not None

    # Build G_s(x) only for standard (-1, -1) F_d curve
    D = d * (d - 2)
    neg1 = (p - 1, 0)
    sp1 = K.add(s_chosen, K.ONE)
    num_y = [K.mul(neg1, sp1)] + [K.ZERO] * (d - 2) + [s_chosen]
    G = [K.ZERO] * (D + d) + [K.ONE]
    G = K.padd(G, K.ppow(num_y, d))
    G = K.padd(G, [K.ZERO] * (D + 1) + num_y)
    t4 = [K.ZERO] * (D + 2)
    t4[D + 1] = neg1
    G = K.padd(G, t4)
    t5 = [K.ZERO] * (D - (d - 2)) + [K.mul(neg1, c) for c in num_y]
    G = K.padd(G, t5)
    dG = K.pdiff(G)
    exp_lead = d * d - 3 * d + 1
    coef = K.mul((2 % p, 0), sp1)
    dG_exp = [K.ZERO] * exp_lead + [coef] + [K.ZERO] * (d - 2) + [K.mul(neg1, coef)]
    deriv_id_ok = (dG == K.ptrim(dG_exp))
    gs_deg = len(G) - 1
    gs_c0_nz = (len(G) > 0 and G[0] != K.ZERO)
    gs_gcd_deg = len(K.pgcd(G, dG)) - 1

    # Check exact value G_s(x) = (-1)^d at any x with x^(d-1)=1 (here x=1)
    val_at_1 = K.ZERO
    for c in G:
        val_at_1 = K.add(val_at_1, c)
    at_1_expected = (1, 0) if (d % 2 == 0) else (p - 1, 0)
    at_1_ok = (val_at_1 == at_1_expected)

    ok = all([
        g1_smooth, ferm_partials_zero, g2_ok, g3_ok,
        gs_deg == d * (d - 1), gs_c0_nz, deriv_id_ok, gs_gcd_deg == 0, at_1_ok,
    ])
    return {
        "d": d, "p": p, "s": list(s_chosen), "nr": K.nr,
        "g1_smooth": g1_smooth, "fermat_singular": ferm_partials_zero,
        "g2_gcd_deg": g2_gcd_deg, "g3_gcd_x": g3_gcd_x, "g3_gcd_y": g3_gcd_y,
        "gs_deg": gs_deg, "gs_c0_nz": gs_c0_nz, "deriv_identity_ok": deriv_id_ok,
        "gs_gcd_deg": gs_gcd_deg, "gs_at_1_ok": at_1_ok, "ok": ok,
    }


def run_t3():
    pairs = [
        (3, 3), (5, 5), (6, 3), (7, 7), (9, 3), (10, 5), (11, 11),
        (12, 3), (13, 13), (14, 7), (15, 3), (15, 5), (21, 3), (21, 7),
    ]
    rows = [check_Fd_odd_p_div_d(d, p) for d, p in pairs]
    return {"all_ok": all(r["ok"] for r in rows), "rows": rows}


# ---------- Helpers for T4: Actual witness polynomials, Newton polygons, branches & resultants ----------

def newton_polygon_single_slope(val_map: dict, deg: int):
    """Given {j: valuation_Fraction} for a monic poly of degree deg (coeff of U^deg has val 0),
    return (is_single_segment, slope_Fraction, min_margin_Fraction)."""
    assert deg in val_map and val_map[deg] == Fraction(0)
    assert 0 in val_map and val_map[0] is not None
    r = val_map[0]
    slope = Fraction(r, deg)  # valuation of every root is r/deg
    min_margin = None
    for j in range(1, deg):
        if j not in val_map or val_map[j] is None:
            continue
        expected_line = Fraction(deg - j, deg) * r
        margin = val_map[j] - expected_line
        if min_margin is None or margin < min_margin:
            min_margin = margin
    if min_margin is None:
        return True, slope, Fraction(999, 1)
    return (min_margin > 0), slope, min_margin


def verify_witness_branches(d: int, p: int, depth: int, perturbed: bool, c_list_mod_p):
    """Verify exact Newton polygon & unique lowest-valuation derivative term on the ACTUAL
    polynomial F(x,y) = P_0(x) + y^d - x*y - t^2*y + (t^{2d} y^2 if perturbed) in F_p[t][x,y]."""
    m = d - 1
    assert len(c_list_mod_p) == d - 2
    assert len(set(c_list_mod_p)) == d - 2
    assert all(c % p != 0 for c in c_list_mod_p)

    # Exact expansion of P_0(x) = x^2 * prod (x - t c_i) in F_p[t][x]
    # coeff_P0[k] = (c_mod_p, t_power) since P_0 is homogeneous of degree d in (x, t)!
    poly = [0, 0, 1]  # x^2
    for ci in c_list_mod_p:
        # multiply by (x - ci*t): track coefficients of x^k (t-power is d-k after all mults)
        nxt = [0] * (len(poly) + 1)
        for k, ak in enumerate(poly):
            nxt[k + 1] = (nxt[k + 1] + ak) % p
            nxt[k] = (nxt[k] - ak * ci) % p
        poly = nxt
    assert len(poly) == d + 1 and poly[d] == 1
    p0_coeffs = {k: (poly[k], d - k) for k in range(d + 1) if poly[k] != 0}
    p0_deriv_coeffs = {k - 1: ((k * poly[k]) % p, d - k) for k in range(1, d + 1) if (k * poly[k]) % p != 0}
    # x*P0'(x) - P0(x)
    xp0p_minus_p0 = {k: (((k - 1) * poly[k]) % p, d - k) for k in range(d + 1) if ((k - 1) * poly[k]) % p != 0}

    def eval_series_val(coeffs_dict, v_var: Fraction):
        """Return (min_val_or_None, count_at_min, second_minus_first_or_None)."""
        vals = sorted((tp + k * v_var) for k, (c, tp) in coeffs_dict.items() if c % p != 0)
        if not vals:
            return None, 0, None
        vmin = vals[0]
        cnt = sum(1 for v in vals if v == vmin)
        gap = (vals[1] - vmin) if len(vals) >= 2 else Fraction(999, 1)
        return vmin, cnt, gap

    def check_poly_terms(terms):
        """terms: list of (label, coeff_nz_bool, valuation_Fraction)."""
        active = [(lbl, val) for lbl, nz, val in terms if nz and val is not None]
        if not active:
            return False, None, Fraction(-1)
        active.sort(key=lambda pair: pair[1])
        vmin = active[0][1]
        if len(active) == 1:
            return True, active[0][0], Fraction(999, 1)
        gap = active[1][1] - vmin
        return (gap > 0), active[0][0], gap

    # Check step 0 -> step 1: (x_1, 0) for each ci
    step1_ok = True
    for ci in c_list_mod_p:
        # F_x(t*ci, 0) = P0'(t*ci) = t^(d-1) * ci^2 * prod_{j!=i} (ci - cj)
        prod_diff = 1
        for cj in c_list_mod_p:
            if cj != ci:
                prod_diff = (prod_diff * (ci - cj)) % p
        fx_lead = (ci * ci * prod_diff) % p
        if fx_lead == 0:
            step1_ok = False
        # F_y(t*ci, 0) = -t*ci - t^2 (unique lowest term -t*ci of val 1)
        if (-ci) % p == 0:
            step1_ok = False

    # Induction check across depths 1..depth.
    # Notice by symmetry of valuations, EVERY branch at step j has identical (v(x), v(y))!
    # At j=1 (first y step): held w=x (r=1, P0(x)=0 exact), replaced u=y (v=inf).
    # For odd j >= 3 (y step): held w=x (v=r), replaced u=y (v=m*r).
    # For even j >= 2 (x step): held w=y (v=r), replaced u=x (v=m*r).
    v_w = Fraction(1, 1)
    v_u = None  # +inf
    min_np_margin = None
    min_deriv_margin = None
    all_steps_ok = step1_ok
    branch_count_total = 0

    for j in range(1, depth + 1):
        branches_j = (d - 2) * (m ** j)
        branch_count_total += branches_j
        is_y_step = (j % 2 == 1)

        # Build lower-bound valuation map for residual polynomial (H(U')-H(u))/(U'-u) - w - delta
        val_map = {m: Fraction(0)}
        if is_y_step:
            # H(Y) = Y^d + (t^{2d} Y^2 if perturbed), delta = t^2
            h_terms = [(d, 0)]
            if perturbed:
                h_terms.append((2, 2 * d))
            delta_val = Fraction(2, 1)
        else:
            # H(X) = P_0(X), delta = 0
            h_terms = [(k, tp) for k, (c, tp) in p0_coeffs.items() if c % p != 0]
            delta_val = None

        for idx_j in range(0, m):
            cand_vals = []
            for k, tp in h_terms:
                if k - 1 >= idx_j:
                    pow_u = k - 1 - idx_j
                    if pow_u == 0:
                        cand_vals.append(Fraction(tp, 1))
                    elif v_u is not None:
                        cand_vals.append(Fraction(tp, 1) + pow_u * v_u)
            if idx_j == 0:
                cand_vals.append(v_w)  # -w
                if delta_val is not None:
                    cand_vals.append(delta_val)
            if cand_vals:
                val_map[idx_j] = min(cand_vals)
        # Constant term must strictly equal v_w (not collide with anything else!)
        c0_others = []
        for k, tp in h_terms:
            if k - 1 == 0:
                c0_others.append(Fraction(tp, 1))
            elif k - 1 > 0 and v_u is not None:
                c0_others.append(Fraction(tp, 1) + (k - 1) * v_u)
        if delta_val is not None:
            c0_others.append(delta_val)
        c0_unique = (not c0_others) or (v_w < min(c0_others))

        np_ok, s, np_margin = newton_polygon_single_slope(val_map, m)
        if not (np_ok and c0_unique and s == v_w / m):
            all_steps_ok = False
        if min_np_margin is None or np_margin < min_np_margin:
            min_np_margin = np_margin

        # Check derivative wrt held variable w and new variable u'
        if is_y_step:
            vx, vy = v_w, s
            # F_x = P0'(x) - y
            fx_p0_v, _, _ = eval_series_val(p0_deriv_coeffs, vx)
            fx_ok, fx_win, fx_gap = check_poly_terms([
                ("P0p", fx_p0_v is not None, fx_p0_v),
                ("-y", True, vy),
            ])
            # y*F_y = m*y^d - P0(x) + (t^{2d}*y^2 if perturbed)
            p0_v = None if j == 1 else eval_series_val(p0_coeffs, vx)[0]
            fy_ok, fy_win, fy_gap = check_poly_terms([
                ("m*y^d", (m % p) != 0, d * vy),
                ("-P0(x)", p0_v is not None, p0_v),
                ("t2d*y^2", perturbed, Fraction(2 * d, 1) + 2 * vy),
            ])
        else:
            vx, vy = s, v_w
            # F_y = d*y^(d-1) - x - t^2 + (2*t^{2d}*y if perturbed)
            fy_ok, fy_win, fy_gap = check_poly_terms([
                ("d*y^m", (d % p) != 0, m * vy),
                ("-x", True, vx),
                ("-t^2", True, Fraction(2, 1)),
                ("2*t2d*y", perturbed and ((2 % p) != 0), Fraction(2 * d, 1) + vy),
            ])
            # x*F_x = (x*P0'(x) - P0(x)) - y^d + t^2*y - (t^{2d}*y^2 if perturbed)
            # Check inner uniqueness of x*P0'(x) - P0(x) when it wins
            xp_v, xp_cnt, xp_gap = eval_series_val(xp0p_minus_p0, vx)
            fx_ok, fx_win, fx_gap = check_poly_terms([
                ("xP0p-P0", xp_v is not None, xp_v),
                ("-y^d", True, d * vy),
                ("t^2*y", True, Fraction(2, 1) + vy),
                ("-t2d*y^2", perturbed, Fraction(2 * d, 1) + 2 * vy),
            ])
            if fx_win == "xP0p-P0" and (xp_cnt != 1 or xp_gap <= 0):
                fx_ok = False
            if fx_win == "xP0p-P0" and xp_gap < fx_gap:
                fx_gap = xp_gap

        if not (fx_ok and fy_ok):
            all_steps_ok = False
        cur_dgap = min(fx_gap, fy_gap)
        if min_deriv_margin is None or cur_dgap < min_deriv_margin:
            min_deriv_margin = cur_dgap

        # Advance state: held becomes new (val s), replaced becomes old held (val v_w = m*s)
        v_u = v_w
        v_w = s

    return {
        "d": d, "p": p, "depth": depth, "perturbed": perturbed,
        "c_list": c_list_mod_p,
        "sum_c_mod_p": sum(c_list_mod_p) % p,
        "branches_checked": branch_count_total,
        "min_np_margin": str(min_np_margin),
        "min_deriv_margin": str(min_deriv_margin),
        "ok": all_steps_ok,
    }


def run_t4():
    # Exact polynomial checks across both regimes
    # 1. Odd p | d (unperturbed F_0)
    odd_cases = [
        verify_witness_branches(3, 3, 6, False, [1]),
        verify_witness_branches(5, 5, 3, False, [1, 2, 3]),
        verify_witness_branches(6, 3, 3, False, [1, 2, 4, 5][:4] if False else [1, 2, 1, 2][:0] or [1, 2, 4, 5]),  # handled via F_9 below!
    ][:2]

    # For d=6, p=3 we need 4 distinct nonzero elements in F_9 (done directly via exact SymPy check below).
    # For (d=4,p=3), (d=6,p=5) we stay inside F_p!
    p_div_m_cases = [
        verify_witness_branches(4, 3, 4, True, [1, 2]),         # #9506 perturbed, sum=0 mod 3
        verify_witness_branches(6, 5, 3, True, [1, 2, 3, 4]),   # #9506 perturbed, sum=0 mod 5
    ]

    # Adversarial check 1: (d=4, p=3), eta=0 MUST fail at depth 1 (inseparable fiber g_2'(Y) == 0)
    adv_eta0 = verify_witness_branches(4, 3, 2, False, [1, 2])
    # Also verify exact Sylvester resultant Res_y(g_2, y*F_y) mod 3 for (d=4, p=3) with eta=0 vs eta=t^8!
    y, t, x = sp.symbols("y t x")
    g2_eta0 = sp.Poly(y**3 - (t + t**2), y, domain=sp.GF(3)[t])
    yfy_eta0 = sp.Poly(3 * y**4 - 0, y, domain=sp.GF(3)[t])
    dg2_eta0 = g2_eta0.diff(y)
    g2_eta1 = sp.Poly(y**3 + t**8 * y - (t + t**2), y, domain=sp.GF(3)[t])
    dg2_eta1 = g2_eta1.diff(y)
    yfy_eta1 = sp.Poly(t**8 * y**2, y, domain=sp.GF(3)[t])
    # Also build exact odd p|d witness resultant certificate in GF(3)
    res_eta0 = sp.resultant(g2_eta0.as_expr(), yfy_eta0.as_expr(), y)
    res_eta0_mod3 = sp.Poly(res_eta0, t, modulus=3).is_zero
    res_eta1 = sp.resultant(g2_eta1.as_expr(), yfy_eta1.as_expr(), y)
    res_eta1_poly = sp.Poly(res_eta1, t, modulus=3)
    dg2_eta0_zero = dg2_eta0.is_zero
    dg2_eta1_nz = (not dg2_eta1.is_zero)

    # Exact resultant certificate for odd p | d witness (d=3, p=3, c_1=1):
    res_33_s1 = sp.Poly(sp.resultant(y**2 - (t + t**2), -y**3, y), t, modulus=3)
    y1 = sp.Symbol("y1")
    P0_33 = x**3 - t * x**2
    F0_33 = P0_33 + y**3 - x * y - t**2 * y
    g3_33 = sp.quo(sp.Poly(F0_33.subs(y, y1) - F0_33.subs({x: t, y: y1}), x), sp.Poly(x - t, x))
    xfx_33 = sp.expand(x * sp.diff(P0_33, x) - P0_33 - y1**3 + t**2 * y1)
    res_33_s2_raw = sp.resultant(g3_33.as_expr(), xfx_33, x)
    res_33_s2_red = sp.rem(sp.Poly(res_33_s2_raw, y1), sp.Poly(y1**2 - (t + t**2), y1))
    res_33_s2_mod3 = sp.Poly(res_33_s2_red.as_expr(), t, y1, modulus=3)

    # Adversarial check 2: d=7, p=3 with sum c_i != 0 collision in x*P0'(x) - P0(x) - y^7
    # In F_3, (d-1) = 6 == 0, (d-2) = 5 == 2 == -1 (mod 3).
    # a_{d-1} = -t * S where S = sum c_j.
    # (d-2)*a_{d-1}*x^(d-1) = (-1)*(-t*S)*x^6 = +t*S*x^6 (mod 3).
    # And x^6 = y_1 + O(higher val), while -y_1^7 = -y_1 * y_1^6 = -y_1 * (t*c_i + O(t^2)) = -t*c_i*y_1.
    # Therefore leading term at val 7/6 is t*(S - c_i)*y_1, which CANCELS when sum_{j!=i} c_j == 0!
    S, ci_sym, x2_sym, y1_sym = sp.symbols("S ci x2 y1")
    coll_coeff = sp.expand(((7 - 2) * (-t * S) - t * ci_sym))
    coll_mod3 = sp.Poly(coll_coeff, t, S, ci_sym, modulus=3)
    coll_vanishes_when_sum_other_zero = (
        sp.Poly(coll_coeff.subs(S, ci_sym), t, ci_sym, modulus=3).is_zero
    )
    # Whereas setting S = 0 leaves -t*ci*y_1 != 0!
    s0_nonzero = (not sp.Poly(coll_coeff.subs(S, 0), t, ci_sym, modulus=3).is_zero)

    # Check d=6, p=3 (odd p|d) and d=7, p=3 (p|(d-1)) over F_{3^2} (8 nonzero elements).
    d6_p3_check = verify_witness_branches_fp2(6, 3, 3, False, [(1, 0), (2, 0), (0, 1), (0, 2)])
    # Five distinct nonzero elements of F_9 summing to (0,0):
    # (1,0)+(1,1)+(1,2)=(0,0), (0,1)+(0,2)=(0,0).
    d7_p3_sum0 = verify_witness_branches_fp2(7, 3, 3, True, [(1, 0), (1, 1), (1, 2), (0, 1), (0, 2)])

    return {
        "odd_p_div_d_cases": odd_cases + [d6_p3_check],
        "p_div_m_cases": p_div_m_cases + [d7_p3_sum0],
        "adv_d4_p3_eta0_failed": (not adv_eta0["ok"]),
        "adv_d4_p3_dg2_eta0_zero": dg2_eta0_zero,
        "adv_d4_p3_dg2_eta1_nonzero": dg2_eta1_nz,
        "adv_d4_p3_res_eta0_zero": res_eta0_mod3,
        "adv_d4_p3_res_eta1_nonzero": (not res_eta1_poly.is_zero),
        "adv_d4_p3_res_eta1_str": str(res_eta1_poly.as_expr()),
        "d3_p3_res_s1_nonzero": (not res_33_s1.is_zero),
        "d3_p3_res_s1_str": str(res_33_s1.as_expr()),
        "d3_p3_res_s2_nonzero": (not res_33_s2_mod3.is_zero),
        "d3_p3_res_s2_str": str(res_33_s2_mod3.as_expr()),
        "adv_d7_p3_coll_expr_mod3": str(coll_mod3.as_expr()),
        "adv_d7_p3_coll_vanishes_if_rest_sum0": coll_vanishes_when_sum_other_zero,
        "adv_d7_p3_sum0_nonzero": s0_nonzero,
        "all_ok": (
            all(c["ok"] for c in odd_cases)
            and d6_p3_check["ok"]
            and all(c["ok"] for c in p_div_m_cases)
            and d7_p3_sum0["ok"]
            and (not adv_eta0["ok"])
            and dg2_eta0_zero
            and dg2_eta1_nz
            and res_eta0_mod3
            and (not res_eta1_poly.is_zero)
            and (not res_33_s1.is_zero)
            and (not res_33_s2_mod3.is_zero)
            and coll_vanishes_when_sum_other_zero
            and s0_nonzero
        ),
    }


def verify_witness_branches_fp2(d: int, p: int, depth: int, perturbed: bool, c_list):
    """Exact witness-polynomial Newton-polygon and derivative check with c_i in F_{p^2}."""
    K = Fp2(p)
    m = d - 1
    assert len(c_list) == d - 2
    assert len(set(c_list)) == d - 2
    assert all(c != K.ZERO for c in c_list)
    sum_c = K.ZERO
    for c in c_list:
        sum_c = K.add(sum_c, c)

    poly = [K.ZERO, K.ZERO, K.ONE]
    for ci in c_list:
        nxt = [K.ZERO] * (len(poly) + 1)
        neg_ci = K.sub(K.ZERO, ci)
        for k, ak in enumerate(poly):
            nxt[k + 1] = K.add(nxt[k + 1], ak)
            nxt[k] = K.add(nxt[k], K.mul(ak, neg_ci))
        poly = nxt
    assert poly[d] == K.ONE
    p0_coeffs = {k: (poly[k], d - k) for k in range(d + 1) if poly[k] != K.ZERO}
    p0_deriv = {k - 1: (K.mul((k % p, 0), poly[k]), d - k) for k in range(1, d + 1) if K.mul((k % p, 0), poly[k]) != K.ZERO}
    xp0p_m_p0 = {k: (K.mul(((k - 1) % p, 0), poly[k]), d - k) for k in range(d + 1) if K.mul(((k - 1) % p, 0), poly[k]) != K.ZERO}

    def eval_sval(cd, v):
        vals = sorted(tp + k * v for k, (c, tp) in cd.items() if c != K.ZERO)
        if not vals:
            return None, 0, None
        vmin = vals[0]
        cnt = sum(1 for val in vals if val == vmin)
        gap = (vals[1] - vmin) if len(vals) >= 2 else Fraction(999, 1)
        return vmin, cnt, gap

    def check_terms(terms):
        active = [(lbl, val) for lbl, nz, val in terms if nz and val is not None]
        if not active:
            return False, None, Fraction(-1)
        active.sort(key=lambda pair: pair[1])
        if len(active) == 1:
            return True, active[0][0], Fraction(999, 1)
        gap = active[1][1] - active[0][1]
        return (gap > 0), active[0][0], gap

    step1_ok = True
    for ci in c_list:
        pd = K.ONE
        for cj in c_list:
            if cj != ci:
                pd = K.mul(pd, K.sub(ci, cj))
        if K.mul(K.mul(ci, ci), pd) == K.ZERO:
            step1_ok = False

    v_w = Fraction(1, 1)
    v_u = None
    all_ok = step1_ok
    min_np_margin = None
    min_deriv_margin = None
    branch_count_total = 0

    for j in range(1, depth + 1):
        branch_count_total += (d - 2) * (m ** j)
        is_y_step = (j % 2 == 1)
        if is_y_step:
            h_terms = [(d, 0)] + ([(2, 2 * d)] if perturbed else [])
            delta_val = Fraction(2, 1)
        else:
            h_terms = [(k, tp) for k, (c, tp) in p0_coeffs.items() if c != K.ZERO]
            delta_val = None
        val_map = {m: Fraction(0)}
        for idx_j in range(0, m):
            cands = []
            for k, tp in h_terms:
                if k - 1 >= idx_j:
                    pu = k - 1 - idx_j
                    if pu == 0:
                        cands.append(Fraction(tp, 1))
                    elif v_u is not None:
                        cands.append(Fraction(tp, 1) + pu * v_u)
            if idx_j == 0:
                cands.append(v_w)
                if delta_val is not None:
                    cands.append(delta_val)
            if cands:
                val_map[idx_j] = min(cands)
        c0_others = []
        for k, tp in h_terms:
            if k - 1 == 0:
                c0_others.append(Fraction(tp, 1))
            elif k - 1 > 0 and v_u is not None:
                c0_others.append(Fraction(tp, 1) + (k - 1) * v_u)
        if delta_val is not None:
            c0_others.append(delta_val)
        c0_unique = (not c0_others) or (v_w < min(c0_others))
        np_ok, s, np_margin = newton_polygon_single_slope(val_map, m)
        if not (np_ok and c0_unique and s == v_w / m):
            all_ok = False
        min_np_margin = np_margin if min_np_margin is None else min(min_np_margin, np_margin)

        if is_y_step:
            vx, vy = v_w, s
            fx_p0_v, _, _ = eval_sval(p0_deriv, vx)
            fx_ok, _, fx_gap = check_terms([("P0p", fx_p0_v is not None, fx_p0_v), ("-y", True, vy)])
            p0_v = None if j == 1 else eval_sval(p0_coeffs, vx)[0]
            fy_ok, _, fy_gap = check_terms([
                ("m*y^d", (m % p) != 0, d * vy),
                ("-P0(x)", p0_v is not None, p0_v),
                ("t2d*y^2", perturbed, Fraction(2 * d, 1) + 2 * vy),
            ])
        else:
            vx, vy = s, v_w
            fy_ok, _, fy_gap = check_terms([
                ("d*y^m", (d % p) != 0, m * vy),
                ("-x", True, vx),
                ("-t^2", True, Fraction(2, 1)),
                ("2*t2d*y", perturbed and ((2 % p) != 0), Fraction(2 * d, 1) + vy),
            ])
            xp_v, xp_cnt, xp_gap = eval_sval(xp0p_m_p0, vx)
            fx_ok, fx_win, fx_gap = check_terms([
                ("xP0p-P0", xp_v is not None, xp_v),
                ("-y^d", True, d * vy),
                ("t^2*y", True, Fraction(2, 1) + vy),
                ("-t2d*y^2", perturbed, Fraction(2 * d, 1) + 2 * vy),
            ])
            if fx_win == "xP0p-P0" and (xp_cnt != 1 or xp_gap <= 0):
                fx_ok = False
            if fx_win == "xP0p-P0" and xp_gap < fx_gap:
                fx_gap = xp_gap
        if not (fx_ok and fy_ok):
            all_ok = False
        cg = min(fx_gap, fy_gap)
        min_deriv_margin = cg if min_deriv_margin is None else min(min_deriv_margin, cg)
        v_u, v_w = v_w, s

    return {
        "d": d, "p": p, "field": f"F_{p}^2", "depth": depth, "perturbed": perturbed,
        "c_list": [list(c) for c in c_list], "sum_c": list(sum_c),
        "branches_checked": branch_count_total,
        "min_np_margin": str(min_np_margin),
        "min_deriv_margin": str(min_deriv_margin),
        "ok": all_ok,
    }


# ---------- Helpers for T5: Literature & #9506 comparison ----------

def run_t5(t1, t2, t3, t4):
    # Verify exact match of cubic coefficients against [W1 Lemma 7.7], [W2 Conj 1.3], and #9506
    # Check d = 3, 4, 5, 6 explicit polynomials
    lit_cubics = {
        3: [-2, 9, -12, 1],
        4: [-3, 19, -25, 1],
        5: [-4, 33, -42, 1],
        6: [-5, 51, -63, 1],
    }
    lit_match = all(phi_coeffs(d) == lit_cubics[d] for d in lit_cubics)
    # Check W2 Thm 1.2 bound >= 2d^2 - 3d - 1 for d = 2..1000
    w2_ineq_ok = True
    for d_s, rec in t2["spectral"].items():
        d = int(d_s)
        lam_w2 = _parse_arb_float(rec["lam_w2_mid"])
        if lam_w2 < 2 * d * d - 3 * d - 1 - 1e-12:
            w2_ineq_ok = False
    # Scope matrix: check coverage across (d, char k)
    scope = {
        "d=2_char_ne_2": "proved by [W1 Cor 7.11]; rho_2 = 1, I_2(n) = 8n^2 + 2",
        "d>=3_char_0_or_gcd_char_2d_1": "claimed by accepted #9506 (DTitovAI, AI-checked, awaiting expert review); audited here",
        "d>=3_odd_p_div_d": "omitted by [W2 Thm 1.2] and #9506; proved by Theorems 1-3 in this work",
        "char_eq_2": "excluded / undefined (direction conic q0^2 + q1^2 = 1 is non-reduced)",
        "non_generic_smooth_curves": "open / special cases (e.g., Fermat hyperbola achieves lambda_1 < rho_d by [W2 Thm 6.5])",
    }
    return {
        "lit_cubics_match": lit_match,
        "w2_lower_bound_ineq_ok": w2_ineq_ok,
        "odd_p_div_d_verified_count": len(t3["rows"]),
        "witness_regimes_ok": t4["all_ok"],
        "scope_matrix": scope,
        "ok": lit_match and w2_ineq_ok and t3["all_ok"] and t4["all_ok"] and t1["full_ok"],
    }


# ---------- Helpers for T6: C++17 cross-check ----------

def cross_check_cpp(py_results: dict, cpp_json: dict):
    seq_match = True
    for d_s, py_seq in py_results["t1"]["intersection_sequences"].items():
        if cpp_json["intersection_sequences"].get(d_s) != py_seq:
            seq_match = False

    max_rho_rel = 0.0
    max_w2_rel = 0.0
    max_gap_rel = 0.0
    for d_s, py_sp in py_results["t2"]["spectral"].items():
        c_sp = cpp_json["spectral"][d_s]
        p_rho = _parse_arb_float(py_sp["rho_mid"])
        c_rho = float(c_sp["rho"])
        p_w2 = _parse_arb_float(py_sp["lam_w2_mid"])
        c_w2 = float(c_sp["lam_w2"])
        p_gap = _parse_arb_float(py_sp["gap_mid"])
        c_gap = float(c_sp["gap"])
        max_rho_rel = max(max_rho_rel, abs(p_rho - c_rho) / max(1.0, abs(p_rho)))
        max_w2_rel = max(max_w2_rel, abs(p_w2 - c_w2) / max(1.0, abs(p_w2)))
        if abs(p_gap) > 1e-12:
            max_gap_rel = max(max_gap_rel, abs(p_gap - c_gap) / abs(p_gap))

    ff_match = (len(cpp_json["odd_p_div_d_checks"]) == len(py_results["t3"]["rows"]))
    for pr, cr in zip(py_results["t3"]["rows"], cpp_json["odd_p_div_d_checks"]):
        for key in ("d", "p", "g2_gcd_deg", "g3_gcd_x", "g3_gcd_y", "fermat_singular", "gs_deg", "gs_c0_nz", "deriv_identity_ok", "gs_gcd_deg", "ok"):
            if pr[key] != cr[key]:
                ff_match = False

    conv_rel_max = 0.0
    for d_s, nd in py_results["t2"]["convergence"].items():
        for n_s, pr in nd.items():
            cr = cpp_json["convergence"][d_s][n_s]
            p_rat = _parse_arb_float(pr["ratio"])
            c_rat = float(cr["ratio"])
            conv_rel_max = max(conv_rel_max, abs(p_rat - c_rat) / abs(p_rat))

    return {
        "det_identity_ok": bool(cpp_json["det_identity_ok"]),
        "seq_recurrence_and_d2_ok": bool(cpp_json["seq_recurrence_and_d2_ok"]),
        "seq_byte_exact_match": seq_match,
        "max_rho_rel_err": max_rho_rel,
        "max_w2_rel_err": max_w2_rel,
        "max_gap_rel_err": max_gap_rel,
        "max_conv_ratio_rel_err": conv_rel_max,
        "ff_exact_match": ff_match,
        "valuation_margins_ok": bool(cpp_json["valuation_margins_ok"]),
        "ok": (
            bool(cpp_json["det_identity_ok"])
            and bool(cpp_json["seq_recurrence_and_d2_ok"])
            and seq_match
            and max_rho_rel < 1e-14
            and max_w2_rel < 1e-14
            and max_gap_rel < 1e-12
            and conv_rel_max < 1e-14
            and ff_match
            and bool(cpp_json["valuation_margins_ok"])
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="results.json")
    parser.add_argument("--cpp-json", default="results_cpp.json")
    parser.add_argument("--audit-out", default="audit_summary.json")
    args = parser.parse_args()

    t1 = run_t1()
    t2 = run_t2()
    t3 = run_t3()
    t4 = run_t4()
    t5 = run_t5(t1, t2, t3, t4)

    results = {
        "problem": "PC-2305",
        "claim_scope": "partial result (extends accepted #9506 to odd characteristic p | d, d >= 3; audits #9506)",
        "t1": t1,
        "t2": t2,
        "t3": t3,
        "t4": t4,
        "t5": t5,
    }

    cpp_path = Path(args.cpp_json)
    cpp_json = json.loads(cpp_path.read_text(encoding="utf-8"))
    t6 = cross_check_cpp(results, cpp_json)
    results["t6_cpp_crosscheck"] = t6

    # Dynamic checked_by_calculation audit: zero hardcoded booleans.
    checks = {
        "t1_full_matrix_conjugacy_d2_10": t1["full_ok"],
        "t1_quotient_charpoly_d2_64": t1["quot_d2_64_ok"],
        "t1_phi_irreducible_Q_d3_64": t1["irred_d3_64_ok"],
        "t1_d2_closed_form_8n2_plus_2": t1["d2_closed_form_ok"],
        "t1_d2_jordan_block_3_and_1": t1["d2_jordan_ok"],
        "t2_asymptotics_exact_c1_c5": t2["asym_match_ok"],
        "t2_asymptotics_convergence_d1000": t2["asym_conv_ok"],
        "t2_arb_pisot_d3_1000": t2["all_pisot_ok"],
        "t2_arb_bounds_d3_1000": t2["all_bounds_ok"],
        "t2_arb_disc_signs_d3_1000": t2["all_disc_sign_ok"],
        "t2_arb_gap_to_w2_positive": t2["all_gap_pos_ok"],
        "t2_intersection_ratio_convergence": t2["conv_ok"],
        "t3_odd_p_div_d_14_pairs_G1_G2_G3_Gauss": t3["all_ok"],
        "t4_witness_polynomials_and_resultants": t4["all_ok"],
        "t5_literature_and_9506_consistency": t5["ok"],
        "t6_cpp17_crosscheck": t6["ok"],
    }
    all_passed = all(checks.values())
    audit = {
        "problem": "PC-2305",
        "checked_by_calculation": checks,
        "passed_count": sum(1 for v in checks.values() if v),
        "total_checks": len(checks),
        "all_passed": all_passed,
    }

    Path(args.out).write_text(json.dumps(results, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    Path(args.audit_out).write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print(f"PC-2305 verify.py: {audit['passed_count']}/{audit['total_checks']} checks passed")
    if not all_passed:
        failed = [k for k, v in checks.items() if not v]
        sys.stderr.write(f"FAILED checks: {failed}\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
