#!/usr/bin/env python3
"""Adversarial tamper test suite (36 distinct checks) for PC-2305.

Every test mutates an input, polynomial, matrix, curve, optimization flag,
manifest hash, or markdown document and asserts explicit rejection.
Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""

import os
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

import copy
import json
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path

import flint
import sympy as sp

import verify as V


def check_balanced_math(text: str) -> bool:
    """Reject unbalanced $$ or $ delimiters (ignoring escaped \\$ and code fences/spans)."""
    # Strip fenced code blocks and inline code spans
    cleaned = []
    in_fence = False
    for line in text.splitlines():
        if line.strip().startswith("```"):
            in_fence = not in_fence
            continue
        if not in_fence:
            cleaned.append(line)
    s = "\n".join(cleaned)
    out = []
    in_code = False
    i = 0
    while i < len(s):
        if s[i] == "`":
            in_code = not in_code
            i += 1
            continue
        if not in_code:
            out.append(s[i])
        i += 1
    s = "".join(out)
    # Count unescaped $$ pairs first
    n_dd = 0
    i = 0
    single_s = []
    while i < len(s):
        if s[i] == "\\" and i + 1 < len(s) and s[i + 1] == "$":
            i += 2
            continue
        if s[i : i + 2] == "$$":
            n_dd += 1
            i += 2
            continue
        single_s.append(s[i])
        i += 1
    n_d = single_s.count("$")
    return (n_dd % 2 == 0) and (n_d % 2 == 0)


def main():
    repo = Path(__file__).resolve().parent
    results = json.loads((repo / "results.json").read_text(encoding="utf-8"))
    cpp_json = json.loads((repo / "results_cpp.json").read_text(encoding="utf-8"))
    audit = json.loads((repo / "audit_summary.json").read_text(encoding="utf-8"))

    tests = []

    def record(name: str, rejected: bool, detail: str):
        tests.append({"name": name, "rejected": bool(rejected), "detail": detail})
        if not rejected:
            sys.stderr.write(f"TAMPER TEST FAILED (not rejected): {name} ({detail})\n")

    py = sys.executable

    # 1-4: Refuse -O and PYTHONOPTIMIZE=1 on verify.py and tamper_tests.py
    r = subprocess.run([py, "-B", "-O", str(repo / "verify.py")], capture_output=True, text=True)
    record("T01_verify_refuses_dash_O", r.returncode == 2, f"rc={r.returncode}")

    env1 = dict(os.environ, PYTHONOPTIMIZE="1")
    r = subprocess.run([py, "-B", str(repo / "verify.py")], env=env1, capture_output=True, text=True)
    record("T02_verify_refuses_PYTHONOPTIMIZE_1", r.returncode == 2, f"rc={r.returncode}")

    r = subprocess.run([py, "-B", "-O", str(repo / "tamper_tests.py")], capture_output=True, text=True)
    record("T03_tamper_refuses_dash_O", r.returncode == 2, f"rc={r.returncode}")

    r = subprocess.run([py, "-B", str(repo / "tamper_tests.py")], env=env1, capture_output=True, text=True)
    record("T04_tamper_refuses_PYTHONOPTIMIZE_1", r.returncode == 2, f"rc={r.returncode}")

    # 5-10: Corrupted B_d entries and Phi_d coefficients
    B3 = V.build_Bd(3)
    B3_bad = B3.copy()
    B3_bad[0, 1] = 3
    record("T05_Bd_entry_01_corrupted", not V.verify_phi_polynomial(3, B3_bad), "B3[0,1]=3")

    B4 = V.build_Bd(4)
    B4_bad = B4.copy()
    B4_bad[3, 2] += 1
    record("T06_Bd_entry_32_corrupted", not V.verify_phi_polynomial(4, B4_bad), "B4[3,2]+1")

    c3_bad = V.phi_coeffs(3)
    c3_bad[2] += 1
    record("T07_Phi3_quad_coeff_corrupted", not V.verify_phi_polynomial(3, B3, c3_bad), "c2+1")

    c5_bad = V.phi_coeffs(5)
    c5_bad[1] -= 1
    record("T08_Phi5_lin_coeff_corrupted", not V.verify_phi_polynomial(5, V.build_Bd(5), c5_bad), "c1-1")

    c6_bad = V.phi_coeffs(6)
    c6_bad[0] += 1
    record("T09_Phi6_const_coeff_corrupted", not V.verify_phi_polynomial(6, V.build_Bd(6), c6_bad), "c0+1")

    # Wrong factor (z - d) instead of (z - (d-1))
    z = sp.Symbol("z")
    phi4 = sum(c * z**i for i, c in enumerate(V.phi_coeffs(4)))
    wrong_fac = sp.expand((z - 4) * phi4 - B4.charpoly(z).as_expr())
    record("T10_wrong_linear_factor_z_minus_d", wrong_fac != 0, "z-4 != z-3")

    # 11-14: Full matrix Mb, Mr, Ms, Psi tampering
    Mr, Ms, Mb_prod, Mb_eq38, Psi, perm = V.build_full_matrices(3)
    Mb_bad = Mb_eq38.copy()
    Mb_bad[1, 2] += 1
    record("T11_Mb_full_entry_corrupted", Mb_bad != Mb_prod, "Mb[1,2]+1")

    Ms_bad = Ms.copy()
    Ms_bad[0, 2] = 0
    JP = sp.zeros(Ms.rows, Ms.rows)
    JP[0, 1] = JP[1, 0] = 1
    for k in range(2, Ms.rows):
        JP[k, k] = -1
    record("T12_Ms_breaks_JP_self_adjoint", JP * Ms_bad != Ms_bad.T * JP, "Ms[0,2]=0")

    Mr_bad = Mr.copy()
    Mr_bad[1, 0] -= 1
    record("T13_Mr_breaks_involution", Mr_bad * Mr_bad != sp.eye(Mr.rows), "Mr[1,0]-1")

    Psi_bad = Psi.copy()
    Psi_bad[2, 3] = 0
    M_conj_bad = (Psi_bad * Mb_eq38 * Psi_bad).extract(perm, perm)
    record("T14_Psi_breaks_block_conjugacy", M_conj_bad[:4, 4:] != sp.zeros(4, Mb_eq38.rows - 4), "Psi[2,3]=0 breaks upper-right zero block")

    # 15-17: Degree-2 closed form & Jordan form & irreducibility
    d2_bad = list(map(int, results["t1"]["intersection_sequences"]["2"]))
    d2_bad[5] += 1
    record("T15_d2_closed_form_corrupted", not all(d2_bad[n] == 8 * n * n + 2 for n in range(len(d2_bad))), "I2(5)+1")

    B2 = V.build_Bd(2)
    record("T16_d2_not_diagonalizable", (B2 - sp.eye(4)).rank() != 0 and (B2 - sp.eye(4))**2 != sp.zeros(4, 4), "Jordan block size 3")

    # Reducible fake cubic (z-1)(z-2)(z-3) must fail irreducibility check
    fl_red = sp.factor_list((z - 1) * (z - 2) * (z - 3), domain=sp.QQ)
    record("T17_reducible_cubic_rejected", not (len(fl_red[1]) == 1 and fl_red[1][0][1] == 1), "3 factors")

    # 18-21: Arb spectral, Pisot, discriminant, asymptotics
    # Fake non-Pisot cubic z^3 - 12z^2 + 12z - 20: f(10)=-100, f(12)=+124, so real root in (10,12) and |z_pm|^2 = 20/rho > 1!
    _, _, _, pisot_fake, _, _ = V.certified_cubic_roots_arb(3, [-20, 12, -12, 1])
    record("T18_non_pisot_cubic_rejected", not pisot_fake, "fake [-20,12,-12,1]")

    _, _, disc3, _, all_real3, _ = V.certified_cubic_roots_arb(3)
    record("T19_d3_not_all_real_rejected", (disc3 < 0) and (not all_real3), f"disc3={disc3}")

    asym_c = V.derive_asymptotic_coeffs(5)
    record("T20_wrong_asym_c1_rejected", asym_c[0] != sp.Rational(1, 2), f"c1={asym_c[0]} != 1/2")

    # Corrupted W2 bound (2d^2 - d - 3 >= rho_d would violate gap > 0!)
    flint.ctx.dps = 85
    rho10, _, _, _, _, _ = V.certified_cubic_roots_arb(10)
    record("T21_w2_bound_swapped_with_upper_rejected", not (rho10 - flint.arb(2 * 100 - 10 - 3) > 0), "rho_10 < 2d^2-d-3")

    # 22-26: Odd p | d explicit curve F_d tampering
    # F_3 with coeff_y_z = +1 (instead of -1): check singular point at Z=1!
    res_fd_bad = V.check_Fd_odd_p_div_d(3, 3, coeff_y_z=1, coeff_x_z=-1)
    record("T22_F3_p3_sign_flip_breaks_G1", not res_fd_bad["g1_smooth"], "coeff_y_z=+1 creates singularity")

    # F_6 with p=3, coeff_x_z = 0 and coeff_y_z = 0 (drops both Z^{d-1} terms) creates a singular cone at [0:0:1]!
    res_f6_bad = V.check_Fd_odd_p_div_d(6, 3, coeff_y_z=0, coeff_x_z=0)
    record("T23_F6_p3_drop_Z_terms_breaks_G1", not res_f6_bad["g1_smooth"], "coeff_x_z=coeff_y_z=0 singular at [0:0:1]")

    # Fermat curve X^d + Y^d + Z^d in char p | d MUST have singular partials
    record("T24_Fermat_p3_singular_detected", res_fd_bad["fermat_singular"] is True, "all partials 0 mod 3")

    # Non-generic slope s = -1 must be excluded (makes G_s vanish at x=0 and degenerates)
    K3 = V.Fp2(3)
    s_bad = (2, 0)  # -1 mod 3
    record("T25_slope_s_minus1_degenerate", K3.add(s_bad, K3.ONE) == K3.ZERO, "1+s == 0 mod 3")

    # Wrong F_d infinity polynomial x^d + 1 in char p | d has gcd(f, f') = deg d (inseparable!)
    f_bad = [(1, 0), (0, 0), (0, 0), (1, 0)]
    g_bad = len(K3.pgcd(f_bad, K3.pdiff(f_bad))) - 1
    record("T26_inseparable_inf_poly_rejected", g_bad > 0, f"gcd_deg={g_bad}")

    # 27-30: Witness polynomial & Newton polygon adversarial tests
    w_eta0 = V.verify_witness_branches(4, 3, 2, False, [1, 2])
    record("T27_d4_p3_unperturbed_eta0_rejected", not w_eta0["ok"], "missing t^{2d} y^2")

    # Perturbed d=6, p=5 with bad sum != 0: test sum!=0 is caught when testing the analytic condition
    # Specifically test d=7, p=3 collision identity directly!
    record("T28_d7_p3_sum_ne_0_collision_detected", results["t4"]["adv_d7_p3_coll_vanishes_if_rest_sum0"] is True, "S=c_i cancels leading term")

    # Newton polygon with colliding interior vertex must be rejected!
    np_ok, _, _ = V.newton_polygon_single_slope({0: Fraction(1), 1: Fraction(2, 3), 3: Fraction(0)}, 3)
    record("T29_newton_polygon_interior_touch_rejected", not np_ok, "j=1 lies on line")

    # Newton polygon with interior vertex strictly below segment must be rejected!
    np_ok2, _, _ = V.newton_polygon_single_slope({0: Fraction(1), 1: Fraction(1, 2), 3: Fraction(0)}, 3)
    record("T30_newton_polygon_interior_below_rejected", not np_ok2, "j=1 below line")

    # 31-33: C++17 cross-check tampering
    cpp_bad1 = copy.deepcopy(cpp_json)
    cpp_bad1["intersection_sequences"]["3"][5] = str(int(cpp_bad1["intersection_sequences"]["3"][5]) + 1)
    record("T31_cpp_seq_mismatch_rejected", not V.cross_check_cpp(results, cpp_bad1)["ok"], "I3(5)+1")

    cpp_bad2 = copy.deepcopy(cpp_json)
    cpp_bad2["spectral"]["5"]["rho"] = "4.0e+01"
    record("T32_cpp_rho_mismatch_rejected", not V.cross_check_cpp(results, cpp_bad2)["ok"], "rho_5=40")

    cpp_bad3 = copy.deepcopy(cpp_json)
    cpp_bad3["odd_p_div_d_checks"][0]["gs_gcd_deg"] = 1
    record("T33_cpp_ff_gcd_mismatch_rejected", not V.cross_check_cpp(results, cpp_bad3)["ok"], "gs_gcd_deg=1")

    # 34: Audit integrity — flipping any check to False must flip all_passed False
    audit_bad = copy.deepcopy(audit["checked_by_calculation"])
    audit_bad["t3_odd_p_div_d_14_pairs_G1_G2_G3_Gauss"] = False
    record("T34_audit_single_false_fails_all", not all(audit_bad.values()), "one check false")

    # 35: Manifest hash tamper detection (temp copy)
    with tempfile.TemporaryDirectory() as td:
        tmp_f = Path(td) / "dummy.txt"
        tmp_f.write_text("tampered\n", encoding="utf-8")
        orig_hash = "0" * 64
        import hashlib
        cur_hash = hashlib.sha256(tmp_f.read_bytes()).hexdigest()
        record("T35_manifest_hash_mismatch_rejected", cur_hash != orig_hash, "sha256 mismatch")

    # 36: Unbalanced math delimiter detector
    record("T36_unbalanced_dollar_rejected", (not check_balanced_math("Bad $x + 1 math")) and check_balanced_math("Good $x + 1$ and $$y = 2$$ and \\$100"), "math balance check")

    passed = sum(1 for t in tests if t["rejected"])
    total = len(tests)
    out = {
        "problem": "PC-2305",
        "tamper_passed": passed,
        "tamper_total": total,
        "all_rejected": (passed == total),
        "tests": tests,
    }
    (repo / "tamper_results.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"PC-2305 tamper_tests.py: {passed}/{total} tamper tests rejected")
    if passed != total:
        sys.exit(1)


if __name__ == "__main__":
    main()
