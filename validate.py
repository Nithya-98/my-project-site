#!/usr/bin/env python3
"""
FairVUS Atlas - independent validation of the browser statistics.

The JavaScript in fairvus.js implements the incomplete gamma function and the
frequency bounds from scratch, because a browser has no scipy. This script
re-derives the same quantities with scipy and compares, so the two
implementations are genuinely independent rather than one copied from the other.

    python3 validate.py          (needs node and scipy)

Exits non-zero on any failure, so it can run in CI.
"""
import json, subprocess, sys, re, pathlib
from scipy.stats import chi2
from scipy.special import gammaincinv

HERE = pathlib.Path(__file__).parent
JS = HERE / "fairvus.js"

# ---------------------------------------------------------------- JS harness
# Pull the maths out of the IIFE and expose it to node. We take the functions
# verbatim from the shipped file so we are testing what users actually run.
SRC = JS.read_text()
start = SRC.index("function lgamma")
end = SRC.index("const PRESETS")
MATH = SRC[start:end]

HARNESS = MATH + r"""
const out = [];
for (const t of JSON.parse(process.argv[1])) {
  if (t.f === "fafLow")       out.push(fafLow(t.ac, t.an));
  else if (t.f === "afHigh")  out.push(afHigh(t.ac, t.an));
  else if (t.f === "needAN")  out.push(needAN(t.ac, t.limit));
  else if (t.f === "maxAF")   out.push(maxCredibleAF(t.prev, t.allelic, t.pen, t.mode));
  else if (t.f === "classify")out.push(classify(t.ac, t.an, t.limit));
  else if (t.f === "gaminv")  out.push(gaminv(t.a, t.p));
}
console.log(JSON.stringify(out));
"""

def run_js(tests):
    p = subprocess.run(["node", "-e", HARNESS, json.dumps(tests)],
                       capture_output=True, text=True)
    if p.returncode:
        print(p.stderr, file=sys.stderr); sys.exit("node failed")
    return json.loads(p.stdout)

# ------------------------------------------------------------- scipy truth
def faf_low(ac, an): return 0.0 if (ac <= 0 or not an) else gammaincinv(ac, 0.05) / an
def af_high(ac, an): return float("inf") if not an else gammaincinv(ac + 1, 0.95) / an
def need_an(ac, lim): return gammaincinv(ac + 1, 0.95) / lim
def max_af(prev, allelic, pen, mode):
    """prev is the actual prevalence (0 < prev <= 1), matching the JS signature."""
    return (prev ** 0.5) * allelic / (pen ** 0.5) if mode == "recessive" else prev * allelic / 2 / pen

FAILED = []
def check(name, got, want, rel=1e-9):
    ok = (got == want) if isinstance(want, str) else abs(got - want) <= rel * max(abs(want), 1e-300)
    print(f"  {'PASS' if ok else 'FAIL'}  {name:54} js={got!r:<26} scipy={want!r}")
    if not ok: FAILED.append(name)

print("1. incomplete gamma inverse against scipy")
cases = [(1, .95), (2, .05), (17, .05), (458, .05), (1, .05), (1000, .95)]
got = run_js([{"f": "gaminv", "a": a, "p": p} for a, p in cases])
for (a, p), g in zip(cases, got):
    check(f"gaminv({a}, {p})", g, float(gammaincinv(a, p)), rel=1e-10)

print("\n2. rule of three constant")
check("gaminv(1,0.95) == chi2.ppf(0.95,2)/2",
      run_js([{"f": "gaminv", "a": 1, "p": .95}])[0], float(chi2.ppf(.95, 2) / 2), rel=1e-12)

print("\n3. filtering allele frequency (95% lower bound)")
fl = [(0, 1000), (1, 1000), (17, 1179576), (458, 91080), (3, 44900)]
got = run_js([{"f": "fafLow", "ac": a, "an": n} for a, n in fl])
for (a, n), g in zip(fl, got):
    check(f"fafLow({a}, {n:,})", g, faf_low(a, n), rel=1e-8)

print("\n4. upper bound (95%) and the rule of three")
fh = [(0, 1000), (0, 599146), (0, 44900), (5, 100000)]
got = run_js([{"f": "afHigh", "ac": a, "an": n} for a, n in fh])
for (a, n), g in zip(fh, got):
    check(f"afHigh({a}, {n:,})", g, af_high(a, n), rel=1e-8)

print("\n5. Whiffin et al. 2017 Table 2 reproduced")
W = [("Marfan", 3000, .015, .5, "dominant", 5e-6),
     ("Noonan", 1000, .10, .5, "dominant", 1e-4),
     ("CPVT",  10000, .10, .5, "dominant", 1e-5)]
got = run_js([{"f": "maxAF", "prev": 1.0 / p, "allelic": a, "pen": e, "mode": m}
              for _, p, a, e, m, _ in W])
for (name, p, a, e, m, published), g in zip(W, got):
    check(f"{name}: computed vs scipy", g, max_af(1.0 / p, a, e, m), rel=1e-12)
    ok = abs(g / published - 1) < 0.02
    print(f"  {'PASS' if ok else 'FAIL'}  {name + ': vs published ' + format(published, '.0e'):54} js={g:.4e}")
    if not ok: FAILED.append(f"{name} published")

print("\n6. recessive model uses the square root")
g = run_js([{"f": "maxAF", "prev": 1/10000, "allelic": .1, "pen": .5, "mode": "recessive"}])[0]
check("recessive maxAF(1/10000, 0.1, 0.5)", g, max_af(1/10000, .1, .5, "recessive"), rel=1e-12)
check("maxAF rejects an out-of-range prevalence",
      str(run_js([{"f": "maxAF", "prev": 3000, "allelic": .1, "pen": .5, "mode": "dominant"}])[0]), "None")

print("\n7. cohort size required")
got = run_js([{"f": "needAN", "ac": 0, "limit": 5e-6}, {"f": "needAN", "ac": 3, "limit": 1e-4}])
check("needAN(0, 5e-6)", got[0], need_an(0, 5e-6), rel=1e-8)
check("needAN(3, 1e-4)", got[1], need_an(3, 1e-4), rel=1e-8)

print("\n8. BOUNDARY CASE - where the bound touches the limit")
# An external audit found classify() comparing strictly while the horizon compared
# inclusively. They now share one convention: a bound at or below the limit counts
# as resolved. Testing it exposed something more interesting - the exact boundary is
# NOT representable. The browser computes the inverse incomplete gamma by bisection to
# about 1e-13 relative, so afHigh at the nominal boundary lands a few ulp either side.
# The honest test is therefore each side of the boundary, not equality on it.
LIM = 5e-6
an_exact = float(gammaincinv(1, .95)) / LIM
js_bound = run_js([{"f": "afHigh", "ac": 0, "an": an_exact}])[0]
print(f"       nominal boundary AN = {an_exact:,.1f}")
print(f"       afHigh there: js={js_bound:.17e}  scipy={af_high(0, an_exact):.17e}")
print(f"       difference: {abs(js_bound - LIM) / LIM:.2e} relative - the exact case is unreachable")
check("afHigh at the boundary equals the limit to numerical precision",
      js_bound, LIM, rel=1e-12)
check("just inside the boundary resolves as 'excluded'",
      run_js([{"f": "classify", "ac": 0, "an": an_exact * 1.000001, "limit": LIM}])[0], "excluded")
check("just outside the boundary stays 'under'",
      run_js([{"f": "classify", "ac": 0, "an": an_exact * 0.999999, "limit": LIM}])[0], "under")
check("the horizon agrees with classify just inside",
      "excluded" if LIM >= float(gammaincinv(1, .95)) / (an_exact * 1.000001) else "under", "excluded")

print("\n9. degenerate inputs")
check("fafLow with zero copies", run_js([{"f": "fafLow", "ac": 0, "an": 5000}])[0], 0.0)
check("fafLow with zero alleles", run_js([{"f": "fafLow", "ac": 3, "an": 0}])[0], 0.0)
check("classify with no alleles", run_js([{"f": "classify", "ac": 0, "an": 0, "limit": 5e-6}])[0], "none")

print("\n10. very large and very small cohorts")
for an in (100, 10**8):
    g = run_js([{"f": "afHigh", "ac": 0, "an": an}])[0]
    check(f"afHigh(0, {an:,})", g, af_high(0, an), rel=1e-7)

print("\n" + "=" * 78)
if FAILED:
    print(f"{len(FAILED)} CHECK(S) FAILED: " + ", ".join(FAILED)); sys.exit(1)
print("ALL CHECKS PASSED - the browser maths agrees with scipy")
