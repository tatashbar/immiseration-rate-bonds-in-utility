"""Numerical check for the note "Immiseration at Rate 1/t in a Bonds-in-Utility Economy".

Standard library only. It is an illustration, not a proof.

Model (Section 2 of the note): log consumption, linear labor disutility, log wealth utility,
planner and household discount at the same rate beta, date-0 return fixed, phi G < 1 + chi.

What the program does, for each parameter set:
  1. (floating point) For each x_0 on a grid it solves the inner problem by forward shooting on
     mu, using the formula of Lemma 4,
         c_t = (1+chi) / (phi (1 + mu + chi S_t)),   S_t = sum_{s<t} 1/x_s,
         x_{t+1} = (x_t - chi)/beta + phi c_{t+1} + phi G - 1,
     and reports the x_0 (and root c_0 of the date-0 equation) with the largest welfare W.
  2. (decimal arithmetic, many digits) At that x_0 it recomputes the path to a long horizon and
     prints t c_t against the limit L = (1+chi)(chi + beta M)/(phi chi), the ratio c_{t+1}/c_t,
     and 1 + r_{t+1} against the limit M/(chi + beta M).
  3. It checks the household budget, the Euler equation and the government budget on the path.
  4. It checks that exchanges of consumption between two dates that keep P_0 fixed lower W.

Run:  python3 -I immiseration_check.py
"""
import math
import sys
import time
from decimal import Decimal as D, getcontext

FLOAT_T = 500


def shoot_float(beta, chi, phi, G, xstar, x0, mu, T):
    xs, cs = [x0], [None]
    S = 1.0 / x0
    x = x0
    for t in range(1, T):
        den = 1 + mu + chi * S
        if den <= 0:
            return +1, xs, cs
        c = (1 + chi) / (phi * den)
        x = (x - chi) / beta + phi * c + phi * G - 1
        if x <= chi:
            return -1, xs, cs
        if x > xstar + 1e-9:
            return +1, xs, cs
        cs.append(c)
        xs.append(x)
        S += 1.0 / x
    return 0, xs, cs


def inner_float(beta, chi, phi, G, xstar, x0):
    lo, hi = -1 - chi / x0, 1e6
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        s = shoot_float(beta, chi, phi, G, xstar, x0, mid, FLOAT_T)[0]
        if s > 0:
            lo = mid
        elif s < 0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-15 * max(1.0, abs(mid)):
            break
    mu = 0.5 * (lo + hi)
    st, xs, cs = shoot_float(beta, chi, phi, G, xstar, x0, mu, FLOAT_T)
    n = len(cs)
    val = sum(beta ** t * ((1 + chi) * math.log(cs[t]) - phi * cs[t] + chi * math.log(xs[t]))
              for t in range(1, n))
    return val, mu, n


def scan(beta, chi, phi, G, A0, nx=200):
    kappa = 1 + chi - phi * G
    M = kappa / (1 - beta)
    xstar = chi + beta * M
    best = None
    for i in range(nx + 1):
        x0 = chi + (xstar - chi) * (i / nx) ** 2 * (1 - 1e-9)
        K = 1 + x0 - phi * G                 # date-0 equation: A0/c0 + phi c0 = K
        disc = K * K - 4 * phi * A0
        if disc < 0:
            continue
        val, mu, n = inner_float(beta, chi, phi, G, xstar, x0)
        if n < 50:
            continue
        for c0 in ((K - math.sqrt(disc)) / (2 * phi), (K + math.sqrt(disc)) / (2 * phi)):
            W = (1 + chi) * math.log(c0) - phi * c0 + chi * math.log(x0) + val
            if best is None or W > best[0]:
                best = (W, x0, c0, mu, i)
    return best


def shoot_dec(beta, chi, phi, G, xstar, x0, mu, T, keep):
    one = D(1)
    a1 = one + chi
    S = one / x0
    x = x0
    xs, cs = ([x0], [None]) if keep else (None, None)
    for t in range(1, T + 2):
        den = one + mu + chi * S
        if den <= 0:
            return +1, t, xs, cs
        c = a1 / (phi * den)
        x = (x - chi) / beta + phi * c + phi * G - one
        if x <= chi:
            return -1, t, xs, cs
        if x > xstar:
            return +1, t, xs, cs
        if keep:
            cs.append(c)
            xs.append(x)
        S += one / x
    return 0, T + 2, xs, cs


def run(name, beta_s, chi_s, phi_s, G_s, A0_s, T_report, marks):
    t_start = time.time()
    print("=" * 78)
    print(f"Parameter set {name}: beta={beta_s} chi={chi_s} phi={phi_s} G={G_s} A_0={A0_s}")
    bf, cf, pf, Gf, Af = (float(v) for v in (beta_s, chi_s, phi_s, G_s, A0_s))
    best = scan(bf, cf, pf, Gf, Af)
    W, x0f, c0f, muf, i = best
    print(f"  step 1 (floating point, grid of 201 values of x_0): largest W = {W:.6f} at grid point {i},")
    print(f"         x_0 = {x0f:.6f}, c_0 = {c0f:.6f}, mu = {muf:.6f}; grid end points are 0 and 200")

    # The recursion multiplies errors by 1/beta each period, so the path is shot past the last
    # reported date by a margin with beta^margin < 1e-25, and enough digits are carried.
    margin = int(25 / math.log10(1 / bf)) + 1
    T = T_report + margin
    digits = int(T * math.log10(1 / bf)) + 40
    getcontext().prec = digits
    beta, chi, phi, G, A0 = D(beta_s), D(chi_s), D(phi_s), D(G_s), D(A0_s)
    one = D(1)
    kappa = one + chi - phi * G
    M = kappa / (one - beta)
    xstar = chi + beta * M
    H = one + chi + beta * M - phi * G
    L = (one + chi) * xstar / (phi * chi)
    Rim = M / (chi + beta * M)
    Rim_paper = (one / beta) * (one + chi - phi * G) / (one + chi / beta - phi * G)
    x0 = D(repr(x0f))
    lo, hi = -one - chi / x0, D(10) ** 6
    tol = D(10) ** (-(digits - 8))
    steps = 0
    while hi - lo > tol:
        mid = (lo + hi) / 2
        s = shoot_dec(beta, chi, phi, G, xstar, x0, mid, T, False)[0]
        if s > 0:
            lo = mid
        elif s < 0:
            hi = mid
        else:
            lo = mid
        steps += 1
    mu = (lo + hi) / 2
    st, tt, xs, cs = shoot_dec(beta, chi, phi, G, xstar, x0, mu, T, True)
    n = len(cs) - 1
    print(f"  step 2 (decimal arithmetic, {digits} digits, {steps} bisection steps): mu = {float(mu):.10f},")
    print(f"         path shot to t = {n}, reported to t = {T_report}; x_t stays in (chi, x*] on it")
    print(f"         kappa = {float(kappa):.6f}, M = {float(M):.6f}, x* = {float(xstar):.6f}, H = {float(H):.6f}")
    print(f"         limit of t c_t:  L = (1+chi)(chi+beta M)/(phi chi) = {float(L):.6f}")
    print(f"         limit of 1+r_t:  M/(chi+beta M) = {float(Rim):.10f};  formula of the paper = {float(Rim_paper):.10f}")
    print("         t        c_t          t c_t      t c_t / L    c_{t+1}/c_t    1+r_{t+1}       x_t")
    for t in marks:
        if t > T_report or t + 1 > n:
            continue
        c, cn, x = cs[t], cs[t + 1], xs[t]
        R = (x - chi) * cn / (beta * x * c)
        print(f"   {t:7d}  {float(c):.6e}  {float(t * c):10.5f}  {float(t * c / L):10.6f}"
              f"  {float(cn / c):13.8f}  {float(R):11.8f}  {float(x):9.5f}")

    # step 3: equilibrium identities on the path (date-0 return enters only through A_0)
    c0 = D(repr(c0f))
    K = one + x0 - phi * G
    c0 = (K + (K * K - 4 * phi * A0).sqrt()) / (2 * phi) if c0f > float(K) / (2 * float(phi)) \
        else (K - (K * K - 4 * phi * A0).sqrt()) / (2 * phi)
    cs[0] = c0
    worst_b = worst_e = worst_g = D(0)
    r0 = abs(c0 + xs[0] * c0 - A0 - phi * c0 * (c0 + G))
    for t in range(1, T_report + 1):
        a_prev, a = xs[t - 1] * cs[t - 1], xs[t] * cs[t]
        R = (xs[t - 1] - chi) * cs[t] / (beta * xs[t - 1] * cs[t - 1])
        w, lab = phi * cs[t], cs[t] + G
        worst_b = max(worst_b, abs(cs[t] + a - R * a_prev - w * lab))
        worst_e = max(worst_e, abs(one / cs[t - 1] - chi / a_prev - beta * R / cs[t]) * cs[t - 1])
        worst_g = max(worst_g, abs(G + R * a_prev - a - (one - w) * lab))
    print(f"  step 3: largest residuals for t <= {T_report}: date-0 budget {r0:.1E}, budget {worst_b:.1E},"
          f" Euler {worst_e:.1E}, government budget {worst_g:.1E}")

    # step 4: two-date exchanges that keep P_0 fixed lower W
    getcontext().prec = 60
    beta, chi, phi = +beta, +chi, +phi
    cc = [+v for v in cs[:80]]
    PP = [D(0)] * 80
    # P_t on the first dates: P_t = (x* - x_t)/beta
    for t in range(80):
        PP[t] = (+xstar - (+xs[t])) / beta

    def dW(t1, t2, eps):
        tot = D(0)
        for (t, d) in ((t1, eps), (t2, -eps * beta ** (t1 - t2))):
            tot += beta ** t * ((1 + chi) * ((cc[t] + d).ln() - cc[t].ln()) - phi * d)
        for s in range(t1, t2):
            dP = -phi * beta ** (t1 - s - 1) * eps
            xo = chi + beta * (+M - PP[s])
            tot += beta ** s * chi * ((xo - beta * dP).ln() - xo.ln())
        return tot
    worst = None
    cnt = 0
    for (t1, t2) in ((1, 2), (1, 5), (2, 3), (3, 7), (5, 20), (10, 11), (10, 40), (30, 60)):
        for sgn in (1, -1):
            for size in ("1e-2", "1e-4"):
                eps = sgn * D(size) * cc[t1]
                v = dW(t1, t2, eps)
                cnt += 1
                if worst is None or v > worst:
                    worst = v
    print(f"  step 4: {cnt} two-date exchanges (both signs, two sizes): largest change in W = {float(worst):.3e}"
          f" ({'all negative' if worst < 0 else 'NOT all negative'})")
    print(f"  time: {time.time() - t_start:.1f} s")
    sys.stdout.flush()


if __name__ == "__main__":
    print("Illustration in floating point and decimal arithmetic; not a proof.")
    run("A", "0.9", "1", "1", "0.5", "1", 3000, (1, 10, 100, 300, 1000, 3000))
    run("B", "0.96", "0.05", "1", "0.2", "1", 3000, (1, 10, 100, 300, 1000, 3000))
    print("=" * 78)
    print("DONE")
