"""Section 9, the local picture at 3: in how many of the 60 conductor-15 classes does a proper automorphism
exchange the two index-3 overlattices?

usage: python -I -B regen/exchange3.py OUT.json

Reads only data/ENDPOINTS.json (key "grams"; SHA-256 checked against data/PROVENANCE.json) and uses the library of
regen/ (lat4.automorphisms: all X with X^T G X = G; native.overlattices3: the two overlattices
(1/3)(3M + Z x), x in the radical of G mod 3 with x^T G x = 0 mod 9). An automorphism X maps (1/3)(3M + Z x1) onto
(1/3)(3M + Z x2) exactly when X x1 = c x2 mod 3 for some c in {1, 2}. Exit 0 when every check holds, 1 when one fails,
2 on wrong usage, an existing OUT, python -O or an input that differs from PROVENANCE.
Checks:
  E1_two_lines_preserved   every automorphism maps each of the two lines to one of them (mod 3)
  E2_exchange_count        a proper automorphism exchanges them in exactly 16 of the 60 classes
  E3_witness               the first such class with one exchanging matrix (det 1, X^T G X = G, X x1 = c x2 mod 3)
"""
import hashlib
import json
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("Assertions are required; run Python without -O.\n")
    raise SystemExit(2)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import lat4  # noqa: E402
import native  # noqa: E402

CHECKS, VALUES = {}, {}


def check(name, ok, detail=None):
    CHECKS[name] = bool(ok)
    if detail is not None:
        VALUES[name] = detail
    print(("ok   " if ok else "FAIL ") + name, flush=True)


def line_of(v):
    """Normalized representative of the line of a nonzero vector of F_3^4 (first nonzero entry 1)."""
    v = [x % 3 for x in v]
    k = next(i for i, x in enumerate(v) if x)
    inv = 1 if v[k] == 1 else 2
    return tuple((inv * x) % 3 for x in v)


def main(argv):
    if len(argv) != 1 or argv[0].startswith("-"):
        sys.stderr.write("usage: python -I -B regen/exchange3.py OUT.json\n")
        return 2
    try:
        return run(argv)
    except Exception as exc:  # a broken lattice computation is a failure with an output file, not a crash
        CHECKS["Z_completed_without_exception"] = False
        out = Path(argv[0]).resolve()
        if not out.exists() and not (out == ROOT or ROOT in out.parents):
            out.write_text(json.dumps({"program": "exchange3", "all_pass": False, "checks": CHECKS, "values": VALUES,
                                       "exception": repr(exc)}, indent=1, sort_keys=True) + "\n", encoding="utf-8",
                           newline="\n")
        print("FAIL exchange3 (exception: " + repr(exc) + ")")
        return 1


def run(argv):
    out = Path(argv[0]).resolve()
    if out.exists():
        sys.stderr.write("OUT must not exist\n")
        return 2
    if out == ROOT or ROOT in out.parents:
        sys.stderr.write("OUT must lie outside the package\n")
        return 2
    data = ROOT / "data"
    prov = {e["file"]: e["sha256"] for e in json.loads((data / "PROVENANCE.json").read_bytes())["files"]}
    raw = (data / "ENDPOINTS.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != prov.get("data/ENDPOINTS.json"):
        sys.stderr.write("INTEGRITY_FAIL data/ENDPOINTS.json differs from data/PROVENANCE.json\n")
        return 2
    grams = json.loads(raw)["grams"]
    preserved, exchanged, witness = True, [], None
    per_class = []
    for j, G in enumerate(grams):
        ov = native.overlattices3(G)
        x1, x2 = ov[0][3]["x"], ov[1][3]["x"]
        l1, l2 = line_of(x1), line_of(x2)
        auts = lat4.automorphisms(G)
        ex = None
        for X in auts:
            im = line_of(lat4.mat_vec(X, x1))
            if im not in (l1, l2):
                preserved = False
            if im == l2 and lat4.det(X) == 1 and ex is None:
                ex = X
        per_class.append({"class": j, "o_order": len(auts), "exchanged_by_proper": ex is not None})
        if ex is not None:
            exchanged.append(j)
            if witness is None:
                witness = {"class": j, "gram": G, "x1": x1, "x2": x2, "X": ex}
    check("E1_two_lines_preserved", preserved and len(grams) == 60)
    check("E2_exchange_count", len(exchanged) == 16, {"classes": exchanged})
    w_ok = False
    if witness is not None:
        X, G, x1, x2 = witness["X"], witness["gram"], witness["x1"], witness["x2"]
        XtGX = lat4.mat_mul(lat4.mat_mul(lat4.transpose(X), G), X)
        img = [sum(X[r][c] * x1[c] for c in range(4)) % 3 for r in range(4)]
        w_ok = (XtGX == [list(r) for r in G] and lat4.det(X) == 1
                and any(img == [(c * v) % 3 for v in x2] for c in (1, 2)))
    check("E3_witness", w_ok, witness)
    all_pass = bool(CHECKS) and all(CHECKS.values())
    out.write_text(json.dumps({"program": "exchange3", "all_pass": all_pass, "checks": CHECKS, "values": VALUES,
                               "per_class": per_class}, indent=1, sort_keys=True) + "\n", encoding="utf-8",
                   newline="\n")
    print(("PASS" if all_pass else "FAIL") + f" exchange3 ({len(CHECKS)} checks)")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
