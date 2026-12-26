"""Full offline replay (standard library only, about four minutes on one core).

usage: python -I -B check/full.py [OUT]
OUT, if given, must not exist; each child's JSON output and SUMMARY.json are written there. Without OUT a temporary
folder is used and removed. Nothing is written inside the package.

1. INTEGRITY: SHA256SUMS of the package and data/PROVENANCE.json (as in check/quick.py). On failure nothing else runs.
2. MATH: the fifteen children listed in check/expected.json run one after another, each as python -I -B with a fresh output
   path and a working directory outside the package. A child passes only if its exit code, its verdict and the exact
   set of its check names with their pass values equal the expected ones. Two children are controls: the
   wrong-weight control must fail in exactly one check (weighted self-adjointness) with exit 1, and the basis-change
   control must pass every check.
3. JOB: PASS when every child ran and matched; FAIL when one ran and differed; INCOMPLETE when one did not produce an
   output file.
Exit 0 with "RESULT full: PASS"; 1 when MATH or JOB is not PASS; 2 on an integrity failure or bad usage.
"""
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

if not __debug__:
    sys.stderr.write("Assertions are required; run Python without -O.\n")
    raise SystemExit(2)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from common import integrity  # noqa: E402

FLAGS = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def run_child(child, outdir, workdir):
    target = outdir / (child["name"] + ".json")
    if target.exists():
        return {"status": "INCOMPLETE", "problems": ["stale output present"]}
    t0 = time.perf_counter()
    r = subprocess.run([sys.executable, "-I", "-B", str(ROOT / child["args"][0]), str(target)] + child["args"][1:],
                       cwd=workdir, capture_output=True, text=True, creationflags=FLAGS)
    secs = round(time.perf_counter() - t0, 1)
    if not target.is_file():
        return {"status": "INCOMPLETE", "seconds": secs, "exit": r.returncode, "problems": ["no output file"],
                "stderr_tail": r.stderr[-400:]}
    try:
        d = json.loads(target.read_bytes())
    except ValueError:
        return {"status": "FAIL", "seconds": secs, "exit": r.returncode, "problems": ["output is not JSON"]}
    problems = []
    if r.returncode != child["exit"]:
        problems.append(f"exit {r.returncode}, expected {child['exit']}")
    if d.get(child["verdict_key"]) is not child["verdict"]:
        problems.append(f"verdict {child['verdict_key']} = {d.get(child['verdict_key'])}, expected {child['verdict']}")
    # strict: a check counts as passed only if its value is the JSON boolean true (a string "false" is not a pass)
    got = {k: (v.get("pass") if isinstance(v, dict) else v) for k, v in d.get("checks", {}).items()}
    if any(not isinstance(x, bool) for x in got.values()):
        problems.append("a check value is not a JSON boolean")
    want = child["checks"]
    if not want:
        problems.append("expected check list is empty")
    missing = sorted(set(want) - set(got))
    extra = sorted(set(got) - set(want))
    differ = sorted(k for k in set(got) & set(want) if got[k] is not want[k])
    if missing:
        problems.append("missing checks: " + ", ".join(missing[:5]))
    if extra:
        problems.append("unexpected checks: " + ", ".join(extra[:5]))
    if differ:
        problems.append("checks with another outcome: " + ", ".join(differ[:5]))
    return {"status": "PASS" if not problems else "FAIL", "seconds": secs, "exit": r.returncode,
            "checks": len(got), "problems": problems, "stderr_tail": r.stderr[-400:] if problems else ""}


def main(argv):
    if len(argv) > 1 or (argv and argv[0].startswith("-")):
        sys.stderr.write("usage: python -I -B check/full.py [OUT]\n")
        return 2
    ok, lines = integrity(ROOT)
    for line in lines:
        print(line, flush=True)
    if not ok:
        print("MATH NOT_RUN\nJOB NOT_RUN\nRESULT full: FAIL (integrity)")
        return 2
    expected = json.loads((HERE / "expected.json").read_bytes())["children"]
    temp = None
    if argv:
        outdir = Path(argv[0]).resolve()
        if outdir.exists():
            sys.stderr.write("OUT must not exist\n")
            return 2
        if outdir == ROOT or ROOT in outdir.parents:
            sys.stderr.write("OUT must lie outside the package\n")
            return 2
        outdir.mkdir(parents=True)
    else:
        temp = Path(tempfile.mkdtemp(prefix="disc61-full-"))
        outdir = temp / "out"
        outdir.mkdir()
    workdir = outdir.parent / (outdir.name + "-cwd")
    workdir.mkdir(exist_ok=True)
    summary = {"children": {}}
    try:
        for child in expected:
            res = run_child(child, outdir, workdir)
            summary["children"][child["name"]] = res
            note = f"{res.get('checks', 0)} checks as expected" if res["status"] == "PASS" else "; ".join(res["problems"])
            print(f"{res['status']} {child['name']} ({note}, {res.get('seconds', 0)} s)", flush=True)
    finally:
        if workdir.exists():
            shutil.rmtree(workdir, ignore_errors=True)
    statuses = [r["status"] for r in summary["children"].values()]
    job = "PASS" if all(s == "PASS" for s in statuses) else ("INCOMPLETE" if "INCOMPLETE" in statuses else "FAIL")
    math = "HOLDS" if job == "PASS" else ("NOT_RUN" if job == "INCOMPLETE" and "FAIL" not in statuses else "FAILS")
    summary.update({"integrity": "INTEGRITY_OK", "math": math, "job": job})
    if temp is None:
        (outdir / "SUMMARY.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    else:
        shutil.rmtree(temp, ignore_errors=True)
    print(f"MATH {math}")
    print(f"JOB {job}")
    print("RESULT full: " + ("PASS" if job == "PASS" else "FAIL"))
    return 0 if job == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
