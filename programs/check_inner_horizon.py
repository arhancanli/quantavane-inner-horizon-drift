"""Checks for the paper "The slow drift of the inner horizon of a charged black hole".
Units G = c = 1.  e = hbar N/(12 pi).  R = r^2, sg = ln(Omega^2), ds^2 = -Omega^2 du dv + r^2 (unit sphere); u, v grow to the future.
Equations of the s-wave model:   sg_uv = [R_u R_v/(2R) + Omega^2 (1-2Q^2/R)/2]/(R-e),   R_uv = -Omega^2 (1-Q^2/R-La R)/2 - e sg_uv,
constraint  R_vv - R_v sg_v - R_v^2/(2R) = -a(v) - e (sg_vv - sg_v^2/2),  and the same in u.
Part A: algebra of the comparison (first-order response at the inner horizon).
Part B: static holes in the thermal state (Theorem 4), ordinary differential equations, own Runge-Kutta method, no library.
Part C: a hole formed by a collapsing shell, vacuum before the shell, partial differential equations, fourth order in both directions (Theorem 1).
Each part contains controls: wrong variants that have to be rejected.  The program tests formulas and numbers, not the estimates."""
import math
import sys
import numpy as np

FAIL = []


def check(name, ok, text=""):
    print(("ok      " if ok else "FAILED  ") + name + ("   " + text if text else ""), flush=True)
    if not ok:
        FAIL.append(name)


def hole(rm, La, rp=1.0):
    """M, Q^2 and the surface gravities (outer, inner) from f(r-) = f(r+) = 0"""
    a1, b1, c1 = -2 / rp, 1 / rp**2, -1 + La * rp**2 / 3
    a2, b2, c2 = -2 / rm, 1 / rm**2, -1 + La * rm**2 / 3
    d = a1 * b2 - a2 * b1
    M, Q2 = (c1 * b2 - c2 * b1) / d, (a1 * c2 - a2 * c1) / d
    fp = lambda r: 2 * M / r**2 - 2 * Q2 / r**3 - 2 * La * r / 3
    return M, Q2, fp(rp) / 2, -fp(rm) / 2


# ---------------------------------------------------------------- Part A
def part_a():
    print("Part A: first-order response at the inner horizon")
    worst = 0.0
    for rm, La in ((0.5, 0.0), (0.75, 0.0), (0.6, 0.3), (0.5, -1.0)):
        M, Q2, kp, km = hole(rm, La)
        worst = max(worst, abs((1 + 2 * km * rm) - (Q2 / rm**2 + La * rm**2)))
    check("A1 1 + 2 kappa r = Q^2/r^2 + La r^2 at the inner horizon", worst < 1e-12, f"largest error {worst:.1e}")
    M, Q2, kp, km = hole(0.5, 0.0)
    check("A1 control: without the charge term it is false", abs((1 + 2 * km * 0.5)) > 0.1)
    # exact change of the charged hole m -> m(v): the electric part of T_vv is (Q^2/(8 pi r^4)) F, so that T^r_v = 0 for it
    r, dm = 0.5, 1e-7
    F = 1 - 2 * (M + dm) / r + Q2 / r**2
    el = Q2 / r**4 * F                            # 8 pi T_vv(electric)
    flux = F * (-Q2 / r**4) + el                  # 8 pi T^r_v = F * 8 pi T_rv + 8 pi T_vv
    held = F * (-Q2 / r**4)                       # the same with the electric T_vv held at its old value 0
    gam = (1 + 2 * km * r) / r
    check("A2 electric field: no radial energy flux", abs(flux) < 1e-20)
    check("A2 T_vv held fixed: radial flux of the electric field = gamma dm/(4 pi r^2)", abs(4 * math.pi * r**2 * held / (8 * math.pi) / (gam * dm) - 1) < 1e-6,
          f"gamma = {gam:.4f} = Q^2/r^3 = {Q2/r**3:.4f}")


# ---------------------------------------------------------------- Part B
def rhs(y, e, Q2, La):
    R, P, g, W = y
    E = math.exp(g) if g > -700 else 0.0
    A = (P * P / (2 * R) + 2 * E * (1 - 2 * Q2 / R)) / (R - e)
    return P, -2 * E * (1 - Q2 / R - La * R) - e * A, W, A


def static(rm, La, e, grow, sgn=1.0, h0=0.01):
    M, Q2, kp, km = hole(rm, La)
    e = e * sgn
    y0 = 1e-7                                       # y = exp(2 kappa_+ s), series at the event horizon
    d1 = (1 - 2 * Q2) / (2 * kp * kp * (1 - e))
    c = -(1 - Q2 - La) / (2 * kp * kp) - e * d1
    y = (1 + c * y0, 2 * kp * c * y0, math.log(y0) + d1 * y0, 2 * kp * (1 + d1 * y0))
    s, h, b, tau, jmax = 0.0, h0 / km, None, 0.0, 0.0
    for n in range(400000):
        k1 = rhs(y, e, Q2, La)
        k2 = rhs([p + h / 2 * q for p, q in zip(y, k1)], e, Q2, La)
        k3 = rhs([p + h / 2 * q for p, q in zip(y, k2)], e, Q2, La)
        k4 = rhs([p + h * q for p, q in zip(y, k3)], e, Q2, La)
        z = [p + h / 6 * (q + 2 * t + 2 * v + w) for p, q, t, v, w in zip(y, k1, k2, k3, k4)]
        if b is None and y[1] < 0 <= z[1]:
            t = -y[1] / (z[1] - y[1])
            b = (y[0] + t * (z[0] - y[0]), math.exp(y[2] + t * (z[2] - y[2])))
            tau = (1 - t) * h * math.exp(z[2] / 2)
        elif b is not None and z[2] > -1300:
            tau += h * (math.exp(y[2] / 2) + 4 * math.exp((y[2] + z[2]) / 4) + math.exp(z[2] / 2)) / 6
        y = z
        s += h
        if not y[0] > 1.2 * abs(e):
            return None
        E = math.exp(y[2]) if y[2] > -700 else 0.0
        J = e / 2 * y[3]**2 + y[1] * y[3] + y[1]**2 / (2 * y[0]) + 2 * E * (1 - Q2 / y[0] - La * y[0]) - 2 * e * kp * kp
        jmax = max(jmax, abs(J) / (abs(e) * kp * kp))
        if b and y[0] > grow * b[0]:
            break
        if b and E == 0:
            h = min(h * 1.01, 2 / km)
    if b is None:
        return None
    lam = -y[3] / 2
    k = e / 2 * (km**2 - kp**2)
    return dict(rmin2=b[0] - rm * rm, om=b[1] / (k / (km * rm)), tau=tau / math.sqrt(k / (km**3 * rm)), abstau=tau / math.sqrt(e),
                slope=y[1] / (e * (lam**2 - kp**2) / lam), lam=lam / km, J=jmax)


def part_b():
    print("Part B: static holes, thermal state")
    for rm, La in ((0.5, 0.0), (0.2, 0.0), (0.9, 0.0), (0.6, 0.3), (0.5, -1.0)):
        for e, grow, tol in ((1e-3 * rm * rm, 4.0, 0.01), (1e-5 * rm * rm, 1.02, 0.001)):
            q = static(rm, La, e, grow)
            name = f"B1 r-={rm} La={La} e={e:.1e}"
            if q is None:
                check(name, False, "no minimum of r")
                continue
            ok = abs(q["om"] - 1) < tol and abs(q["tau"] - 1) < tol and abs(q["slope"] - 1) < 1e-3 and q["J"] < 0.02
            check(name, ok, f"Omega^2/pred {q['om']:.5f}  tau/pred {q['tau']:.5f}  slope/pred {q['slope']:.5f}  first integral {q['J']:.1e}")
            if La == 0:
                x = rm
                check(f"B2 r-={rm} e={e:.1e} proper time (e x(1+x)(1+x^2))^(1/2), below 2 e^(1/2)",
                      abs(q["abstau"] / math.sqrt(x * (1 + x) * (1 + x * x)) - 1) < tol and q["abstau"] < 2, f"{q['abstau']:.4f} e^(1/2)")
    check("B3 control: with the opposite sign of the quantum term r has no minimum", static(0.5, 0.0, 1e-3, 4.0, sgn=-1.0) is None)
    q = static(0.5, 0.0, 2.5e-6, 1.02)
    M, Q2, kp, km = hole(0.5, 0.0)
    wrong = q["om"] * (km**2 - kp**2) / km**2
    check("B4 control: prediction with kappa_-^2 in place of kappa_-^2 - kappa_+^2 is rejected", abs(wrong - 1) > 0.05, f"ratio {wrong:.4f}")


# ---------------------------------------------------------------- Part C
def cumint(g, h):
    """cumulative integral on a uniform grid, fourth order"""
    out = np.empty_like(g)
    out[0] = 0.0
    seg = np.empty(len(g) - 1)
    seg[1:-1] = h / 24 * (-g[:-3] + 13 * g[1:-2] + 13 * g[2:-1] - g[3:])
    seg[0] = h / 24 * (9 * g[0] + 19 * g[1] - 5 * g[2] + g[3])
    seg[-1] = h / 24 * (9 * g[-1] + 19 * g[-2] - 5 * g[-3] + g[-4])
    out[1:] = np.cumsum(seg)
    return out


def shell(rm, e, vend, n, dv, back=0.03, store=1.0, w=3e-6, out0=1.0):
    """Hole M, Q (r+ = 1, r- = rm) behind a shell at v = 0; flat space before it: at v = 0 r = -u/2, Omega^2 = 1.
    Rays u that cross the shell at r_f = 1 - w sinh(z): from r_f = 1 + out0 (far outside) to r_f = rm - back.  The grid in z is
    uniform; it resolves the rays close to the event horizon.  On the first ray Omega^2 is that of the classical hole, and R
    follows from the constraint with a = 0 (no incoming radiation)."""
    M, Q2, kp, km = hole(rm, 0.0)
    f = lambda r: 1 - 2 * M / r + Q2 / r**2
    fp = lambda r: 2 * M / r**2 - 2 * Q2 / r**3
    fpp = lambda r: -4 * M / r**3 + 6 * Q2 / r**4
    z = np.linspace(-math.asinh(out0 / w), math.asinh((1 - rm + back) / w), n)
    dz = z[1] - z[0]
    rf = 1 - w * np.sinh(z)
    du = 2 * w * np.cosh(z)                          # du/dz, u = -2 r_f
    m = int(np.argmin(abs(rf - rm - 0.1)))           # a ray on which the constraint is tested
    r0 = rf[0]
    R, sg, P, A = rf**2, np.zeros(n), -rf.copy(), np.zeros(n)      # R, sg, R_u, sg_u
    rt, W0 = r0, r0 * f(r0)                          # classical radius and R_v on the first ray

    def deriv(R, sg, P, A, rt, W0):
        ft = f(rt)
        S0, S0v = fp(rt) / 2, fpp(rt) * ft / 4
        C = np.exp(sg)
        den = 1 / (R - e)
        src = 0.5 * C * (1 - 2 * Q2 / R) * den
        al = P * den / (2 * R)
        beta = -0.5 * C * (1 - Q2 / R) - e * src
        ex = np.exp(cumint(-e * al * du, dz))
        W = ex * (W0 + cumint(beta * du / ex, dz))
        suv = al * W + src
        S = S0 + cumint(suv * du, dz)
        Ruv = -0.5 * C * (1 - Q2 / R) - e * suv
        W0v = S0 * W0 + W0**2 / (2 * R[0]) - e * (S0v - S0**2 / 2)
        return W, S, Ruv, suv, ft / 2, W0v

    def zero(W, z, R, i):
        """z and R at the zero of W between i and i+1, as cubic functions of W"""
        j = slice(i - 1, i + 3)
        q, lag = W[j], []
        for l in range(4):
            lag.append(np.prod([-q[k] / (q[l] - q[k]) for k in range(4) if k != l]))
        return float(np.dot(lag, z[j])), float(np.dot(lag, R[j]))

    out, v, nst = [], 0.0, int(round(vend / dv))
    every = int(round(store / dv))
    for k in range(nst + 1):
        X = (R, sg, P, A, rt, W0)
        k1 = deriv(*X)
        if k % every == 0:
            W = k1[0]
            i = np.nonzero((W[:-1] < 0) & (W[1:] >= 0))[0]
            o = np.nonzero((W[:-1] >= 0) & (W[1:] < 0))[0]
            rec = dict(v=v, n=len(i), no=len(o), anti=bool(np.any((W > 0) & (P > 0))), W=W[-1])
            if len(i) == 1:
                za, rec["Ra"] = zero(W, z, R, i[0])
                rec["x0"] = 1 - w * math.sinh(za) - rm
            if len(o) == 1:
                rec["Rout"] = zero(W, z, R, o[0])[1]
            out.append(rec)
        k2 = deriv(*[p + dv / 2 * q for p, q in zip(X, k1)])
        k3 = deriv(*[p + dv / 2 * q for p, q in zip(X, k2)])
        k4 = deriv(*[p + dv * q for p, q in zip(X, k3)])
        R, sg, P, A, rt, W0 = [p + dv / 6 * (a + 2 * b + 2 * c + g) for p, a, b, c, g in zip(X, k1, k2, k3, k4)]
        v = (k + 1) * dv
        if k % every == 0:                           # constraint in v on one ray, centred differences over one step
            Wn, Sn = deriv(R, sg, P, A, rt, W0)[:2]
            Wv, Sv = (Wn[m] - k1[0][m]) / dv, (Sn[m] - k1[1][m]) / dv
            Wm, Sm, Rm = (Wn[m] + k1[0][m]) / 2, (Sn[m] + k1[1][m]) / 2, (R[m] + X[0][m]) / 2
            out[-1]["con"] = abs(Wv - Wm * Sm - Wm**2 / (2 * Rm) + e * (Sv - Sm**2 / 2))
        if not (np.all(np.isfinite(sg)) and R.min() > 2 * abs(e)):
            break
    return out


def fit(rows, a, b, key="Ra"):
    p = [(q["v"], q[key]) for q in rows if key in q and a - 1e-9 <= q["v"] <= b + 1e-9]
    t, w = np.array(p).T
    return np.polyfit(t, w, 1)[0], len(p)


def part_c():
    print("Part C: hole formed by a shell, vacuum before it (r+ = 1)")
    data = {}
    for rm, e, vend, w1, w2 in ((0.5, 1e-5, 36.0, (1, 6), (22, 36)), (0.6, 1e-5, 50.0, (2, 10), (34, 50))):
        M, Q2, kp, km = hole(rm, 0.0)
        g = shell(rm, e, vend, 6401, 0.02)
        c = shell(rm, e, vend, 3201, 0.04)
        data[rm] = g
        conv = max(abs(p["Ra"] - q["Ra"]) for p, q in zip(g, c)) / e
        check(f"C0 r-={rm}: one outer and one inner apparent horizon at every time; two grids agree",
              len(g) == int(vend) + 1 and all(q["n"] == 1 and q["no"] == 1 for q in g) and conv < 0.05,
              f"largest difference {conv:.1e} e, constraint {max(q['con'] for q in g):.1e}")
        s1, n1 = fit(g, *w1)
        p1 = e / 2 * km
        check(f"C1 r-={rm}: first phase, drift of r^2 = (e/2) kappa_-", abs(s1 / p1 - 1) < 0.03, f"ratio {s1/p1:.4f} on v = {w1}, {n1} times")
        s2, n2 = fit(g, *w2)
        p2 = e / 2 * kp**2 / km
        check(f"C2 r-={rm}: second phase, drift of r^2 = (e/2) kappa_+^2/kappa_-", abs(s2 / p2 - 1) < 0.03, f"ratio {s2/p2:.4f} on v = {w2}, {n2} times")
        s3, n3 = fit(g, *w2, key="Rout")
        check(f"C3 r-={rm}: outer apparent horizon, drift of r^2 = -(e/2) kappa_+", abs(s3 / (-e / 2 * kp) - 1) < 0.03, f"ratio {s3/(-e/2*kp):.4f}")
        lab = max(abs((q["x0"] - g[0]["x0"]) / (e / (4 * rm) * (math.exp(km * q["v"]) - 1)) - 1) for q in g if 1 <= q["v"] and e * math.exp(km * q["v"]) < 0.004)
        check(f"C4 r-={rm}: the label of the ray that leaves grows by (e/4r-)(exp(kappa_- v)-1)", lab < 0.02, f"largest relative error {lab:.3f}")
        deep = g[-1]["W"] / (e * km / 2)
        check(f"C5 r-={rm}: behind, d(r^2)/dv = (e/2) kappa_- on the innermost ray", abs(deep - 1) < 0.02, f"ratio {deep:.4f}")
        check(f"C6 r-={rm}: an anti-trapped region (r_u > 0, r_v > 0) has formed behind", g[-1]["anti"] and not g[0]["anti"])
        gam = (1 + 2 * km * rm) / rm
        t = 6.0
        expo = 2 * rm * e * km / (4 * rm) / gam * (math.exp(gam * t) - 1)
        got = [q for q in g if abs(q["v"] - t) < 1e-9][0]["Ra"] - g[0]["Ra"]
        check(f"C7 r-={rm} control: the exponential law is rejected", expo > 100 * got, f"at v = 6: measured {got/e:.2f} e, exponential law {expo/e:.2e} e")
        check(f"C8 r-={rm} control: the slope of the first phase is rejected in the second", abs(s2 / p1 - 1) > 0.5, f"ratio {s2/p1:.3f}")
    z = shell(0.5, 0.0, 10.0, 6401, 0.02)
    drift = max(abs(q["Ra"] - 0.25) for q in z if "Ra" in q)
    check("C9 control: without the quantum term the inner horizon does not move", drift < 2e-7, f"{drift:.1e}")
    q = shell(0.5, -1e-5, 6.0, 3201, 0.04)
    check("C10 control: with the opposite sign the inner horizon moves inwards, with the opposite slope",
          abs(fit(q, 1, 6)[0] / (-0.5e-5 * hole(0.5, 0.0)[3]) - 1) < 0.03 and q[-1]["x0"] < q[0]["x0"] < 0)
    return data


if __name__ == "__main__":
    part_a()
    part_b()
    D = part_c()
    if len(sys.argv) > 1:                            # table for the figure
        with open(sys.argv[1], "w") as fh:
            for q in D[0.5]:
                if "Ra" in q:
                    fh.write(f"{q['v']:.1f} {(q['Ra']-0.25)/1e-5:.5f} {(q['Rout']-1)/1e-5:.5f} {q['x0']:.6e}\n")
    print("RESULT ALL CHECKS PASSED" if not FAIL else f"RESULT {len(FAIL)} CHECKS FAILED")
    sys.exit(1 if FAIL else 0)
