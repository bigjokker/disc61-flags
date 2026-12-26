"""The genus arithmetic of route B (Section 7) and the mass arithmetic of Section 5 and Appendix A.7, exactly.

usage: python -I -B replay/replay_genus_mass.py OUT.json

Standard library only; reads data/OPS13.json (flag weights) and data/ENDPOINTS.json (orders of O(L_j)), each checked
against data/PROVENANCE.json. Exit 0 when every check holds, 1 when one fails, 2 on wrong usage, an existing OUT,
python -O or an input that differs from PROVENANCE.

Formulas (classical; Shimura 1971, Props 1.40, 1.43):
  g(X0(N)) = 1 + mu/12 - nu2/4 - nu3/3 - nu_inf/2,   mu = N prod_{p|N} (1 + 1/p),
  nu2 = #{x mod N : x^2 + 1 = 0},  nu3 = #{x mod N : x^2 + x + 1 = 0},  nu_inf = sum_{d|N} phi(gcd(d, N/d));
  nu2 and nu3 are counted directly and compared with the closed forms prod (1 + (-1/p)), prod (1 + (-3/p)) (0 if 4|N,
  resp. 9|N). dim S2(G0(N)) = g(X0(N)); Atkin-Lehner: dim S2(G0(N)) = sum_{M|N} sigma0(N/M) dim S2(G0(M))^new.
  B_{2,chi} = f sum_{a=1}^{f} chi(a) B_2(a/f), B_2(x) = x^2 - x + 1/6, chi = (./61) (Euler's criterion);
  zeta_K(-1) = zeta(-1) L(-1, chi) = (-1/12)(-B_{2,chi}/2) = B_{2,chi}/24.
Checks:
  G1_genus_X0        g(X0(N)) = 0 for N = 1, 2, 3, 5, 6, 10; 1 for N = 15; 3 for N = 30
  G2_X0_30_printed   mu = 72, nu2 = nu3 = 0, nu_inf = 8 for N = 30 (the line printed in Section 7)
  G3_newforms_30     dim S2(G0(M))^new = 0 for M = 1, 2, 3, 5, 6, 10; 1 for M = 15 and M = 30
  M1_zeta_K          B_{2,chi_61} = 44 and zeta_K(-1) = 11/6
  M2_eichler_mass    (1/2) zeta_K(-1) (5 - 1)^2 (3 + 1)^2 = 704/3
  M3_flag_mass       sum_x w(x) over the 320 flags = 440/3 = (1/2)(5/4)(704/3); sum_j 1/|O(L_j)| = 44/3;
                     sum_x w(x) = 10 sum_j 1/|O(L_j)|
"""
import hashlib
import json
import sys
import time
from fractions import Fraction
from math import gcd
from pathlib import Path

if not __debug__:
    sys.stderr.write("Assertions are required; run Python without -O.\n")
    raise SystemExit(2)

T0 = time.perf_counter()
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CHECKS, VALUES, INPUTS = {}, {}, {}


def check(name, ok, detail=None):
    CHECKS[name] = bool(ok)
    if detail is not None:
        VALUES[name] = detail
    print(("ok   " if ok else "FAIL ") + name, flush=True)


def load(name):
    prov = json.loads((DATA / "PROVENANCE.json").read_bytes())
    want = {e["file"]: e["sha256"] for e in prov["files"]}
    raw = (DATA / name).read_bytes()
    h = hashlib.sha256(raw).hexdigest()
    if want.get("data/" + name) != h:
        return None
    INPUTS["data/" + name] = h
    return json.loads(raw)


def primes_of(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def phi(n):
    r = n
    for p in primes_of(n):
        r = r // p * (p - 1)
    return r


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def kron_m1(p):   # (-1/p), with (-1/2) = 0
    return 0 if p == 2 else (1 if p % 4 == 1 else -1)


def kron_m3(p):   # (-3/p), with (-3/3) = 0
    return 0 if p == 3 else (1 if p % 3 == 1 else -1)


def genus_data(N):
    mu = Fraction(N)
    for p in primes_of(N):
        mu *= Fraction(p + 1, p)
    nu2 = sum(1 for x in range(N) if (x * x + 1) % N == 0)
    nu3 = sum(1 for x in range(N) if (x * x + x + 1) % N == 0)
    c2 = 0 if N % 4 == 0 else 1
    c3 = 0 if N % 9 == 0 else 1
    for p in primes_of(N):
        c2 *= 1 + kron_m1(p)
        c3 *= 1 + kron_m3(p)
    if N == 1:
        nu2 = nu3 = c2 = c3 = 1
    nuinf = sum(phi(gcd(d, N // d)) for d in divisors(N))
    g = 1 + mu / 12 - Fraction(nu2, 4) - Fraction(nu3, 3) - Fraction(nuinf, 2)
    return {"mu": mu, "nu2": nu2, "nu3": nu3, "nu2_closed": c2, "nu3_closed": c3, "nu_inf": nuinf, "g": g}


def main(argv):
    if len(argv) != 1 or argv[0].startswith("-"):
        sys.stderr.write("usage: python -I -B replay/replay_genus_mass.py OUT.json\n")
        return 2
    out = Path(argv[0]).resolve()
    if out.exists():
        sys.stderr.write("OUT must not exist\n")
        return 2
    if out == ROOT or ROOT in out.parents:
        sys.stderr.write("OUT must lie outside the package\n")
        return 2
    o13, ends = load("OPS13.json"), load("ENDPOINTS.json")
    if o13 is None or ends is None:
        sys.stderr.write("INTEGRITY_FAIL an input differs from data/PROVENANCE.json\n")
        return 2

    levels = [1, 2, 3, 5, 6, 10, 15, 30]
    gd = {N: genus_data(N) for N in levels}
    want_g = {1: 0, 2: 0, 3: 0, 5: 0, 6: 0, 10: 0, 15: 1, 30: 3}
    closed = all(gd[N]["nu2"] == gd[N]["nu2_closed"] and gd[N]["nu3"] == gd[N]["nu3_closed"] for N in levels)
    check("G1_genus_X0", closed and all(gd[N]["g"] == want_g[N] for N in levels),
          {str(N): {k: str(v) for k, v in gd[N].items()} for N in levels})
    d30 = gd[30]
    check("G2_X0_30_printed", (d30["mu"], d30["nu2"], d30["nu3"], d30["nu_inf"]) == (72, 0, 0, 8)
          and 1 + Fraction(72, 12) - 0 - 0 - Fraction(8, 2) == 3)
    new = {}
    for N in levels:
        new[N] = gd[N]["g"] - sum(len(divisors(N // M)) * new[M] for M in levels if M < N and N % M == 0)
    want_new = {1: 0, 2: 0, 3: 0, 5: 0, 6: 0, 10: 0, 15: 1, 30: 1}
    check("G3_newforms_30", all(new[N] == want_new[N] for N in levels) and all(M in levels for M in divisors(30)),
          {str(N): str(new[N]) for N in levels})

    f = 61
    chi = [0] + [(1 if pow(a, 30, f) == 1 else -1) for a in range(1, f)]
    B2 = f * sum(chi[a] * (Fraction(a, f) ** 2 - Fraction(a, f) + Fraction(1, 6)) for a in range(1, f))
    zeta = Fraction(-1, 12) * (-B2 / 2)
    check("M1_zeta_K", B2 == 44 and zeta == Fraction(11, 6) and chi[f - 1] == 1,
          {"B2_chi61": str(B2), "zeta_K_minus1": str(zeta)})
    mass = Fraction(1, 2) * zeta * (5 - 1) ** 2 * (3 + 1) ** 2
    check("M2_eichler_mass", mass == Fraction(704, 3), {"mass": str(mass)})
    w = [Fraction(x) for x in o13["weights"]]
    vmass = sum(Fraction(1, int(o)) for o in ends["vertex_orders"])
    check("M3_flag_mass", len(w) == 320 and sum(w) == Fraction(440, 3) == Fraction(1, 2) * Fraction(5, 4) * mass
          and vmass == Fraction(44, 3) == Fraction(ends["vertex_mass"]) and sum(w) == 10 * vmass,
          {"sum_w": str(sum(w)), "sum_inverse_O": str(vmass)})

    all_pass = bool(CHECKS) and all(CHECKS.values())
    doc = {"program": "replay_genus_mass", "all_pass": all_pass, "checks": CHECKS, "values": VALUES,
           "inputs_sha256": INPUTS, "seconds": round(time.perf_counter() - T0, 2)}
    out.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    print(("PASS" if all_pass else "FAIL") + f" replay_genus_mass ({len(CHECKS)} checks)")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
