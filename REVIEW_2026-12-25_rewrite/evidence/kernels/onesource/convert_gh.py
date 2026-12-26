#!/usr/bin/env python3
"""The second system: the generalized harmonic right-hand side at a point, made generic by the rules of convert.py.
Usage: convert_gh.py <work>/solver/src/spacetime/gh/equations.rs out.rs"""
import re, sys
t = open(sys.argv[1]).read()
count = {}
def item(start):
    i = t.index("\n" + start) + 1
    d, k = 0, t.index("{", i)
    while True:
        d += (t[k] == "{") - (t[k] == "}")
        k += 1
        if d == 0: return t[i:k]
def sub(pat, rep, s, name, flags=0):
    s, n = re.subn(pat, rep, s, flags=flags)
    count[name] = count.get(name, 0) + n
    return s
def generic(s, struct):
    s = sub(r"^\s*///.*\n", "", s, "doc comments dropped", re.M)
    if not struct: s = sub(r"(?<![\w.])(\d+\.\d+(?:e-?\d+)?)(?![\w.])", r"R::c(\1)", s, "float literals -> R::c()")
    s = sub(r"\bf64\b", "R", s, "f64 -> R")
    s = sub(r"&(GhDerivs|GhParams|Split)\b", r"&\1<R>", s, "struct types get <R>")
    s = sub(r"(-> |: )(Split|Point)\b", r"\1\2<R>", s, "struct types get <R>")
    s = sub(r"^(pub )?struct (\w+)", r"#[derive(Clone, Copy)]\npub struct \2<R>", s, "struct <R>", re.M)
    s = sub(r"^(pub )?fn (\w+)\(", r"#[inline(always)]\npub fn \2<R: Real>(", s, "fn <R: Real>", re.M)
    return sub(r"(?<![\w:.])ln\(", "R::ln(", s, "ln -> R::ln")
src = [(item(s), True) for s in ("pub struct GhDerivs", "pub struct Split", "struct Point")] + [(item(s), False) for s in ("pub fn split(", "fn dg4(", "fn christoffel(", "fn gauge_source(", "fn point(", "pub fn rhs_point(")]
body = "\n\n".join(generic(*s) for s in src)
hand = 0
for a, b in (("if p.mu_l != R::c(0.0) || p.mu_s != R::c(0.0) {", "if p.with_l || p.with_s {"), ("if p.mu_l != R::c(0.0) {", "if p.with_l {")):  # branches on a parameter
    assert body.count(a) == 1, a
    body = body.replace(a, b); hand += 1
open(sys.argv[2], "w").write("// Made by convert_gh.py from solver/src/spacetime/gh/equations.rs: do not edit.\nuse super::gh::*;\nuse super::real::*;\n\n" + body + "\n")
print(f"GH: source lines {sum(len(s.splitlines()) for s, _ in src)}, hand-written edits {hand}, places {count}")
