#!/usr/bin/env python3
"""Makes generic physics (over a scalar type R) from the project's f64 source by text rules.
Usage: convert.py <work>/solver/src/spacetime out.rs   (reads only; prints how many lines and rules it used)"""
import re, sys
src_dir, out = sys.argv[1], sys.argv[2]
z4c = open(f"{src_dir}/z4c.rs").read()
damp = open(f"{src_dir}/damping.rs").read()

def item(text, start):
    """The text of the item that begins at the line starting with `start`, to its closing brace."""
    i = text.index("\n" + start) + 1
    j = text.index("{", i)
    d, k = 0, j
    while True:
        c = text[k]
        d += (c == "{") - (c == "}")
        k += 1
        if d == 0:
            return text[i:k]

fns = [item(z4c, s) for s in (
    "pub fn full(", "pub fn det(", "pub fn inverse(", "pub fn advect_upwind4(", "pub fn ricci_conformal(",
    "pub fn z4c_rhs_with_floor(", "fn z4_sc_rhs_with(")]
structs = [item(z4c, s) for s in ("pub struct Z4cMatter ", "pub struct Z4cDerivs ")]
split = item(damp, "    pub(crate) fn split(").strip()
n_src = sum(len(f.splitlines()) for f in fns + structs + [split])
count = {}

def sub(pat, rep, s, name, flags=0):
    s, n = re.subn(pat, rep, s, flags=flags)
    count[name] = count.get(name, 0) + n
    return s

def generic(s, struct=False):
    s = sub(r"^\s*///.*\n", "", s, "doc comments dropped", re.M)
    s = sub(r"(?<![\w.])(\d+\.\d+(?:e-?\d+)?|\d+e-?\d+)(?![\w.])", r"R::c(\1)", s, "float literals -> R::c()") if not struct else s
    s = sub(r"\bPI\b(?!;)", "R::c(PI)", s, "PI -> R::c(PI)") if not struct else s
    s = sub(r"\bf64\b(?!::consts)", "R", s, "f64 -> R")
    s = sub(r"&(Z4cDerivs|Z4cMatter|Z4cParams)\b", r"&\1<R>", s, "struct types get <R>")
    s = sub(r"pub struct (\w+)", r"pub struct \1<R>", s, "struct <R>")
    s = sub(r"^(pub )?fn (\w+)\(", r"#[inline(always)]\npub fn \2<R: Real>(", s, "fn <R: Real>", re.M)
    s = sub(r"p\.gauge\.(shift|lapse) == (\w+)::(\w+)", r"matches!(p.gauge.\1, \2::\3)", s, "== on an enum with numbers -> matches!")
    return s

body = "\n\n".join(generic(f) for f in fns)
# --- edits that a rule cannot make (each one listed in the report) ---
hand = 0
def edit(old, new):
    global body, hand
    assert body.count(old) == 1, (body.count(old), old)
    body = body.replace(old, new)
    hand += 1
# 1. a branch on a point's value
edit("let d = if beta >= R::c(0.0) {", "let d = R::branch(beta.ge(R::c(0.0)), || {")
edit("(-R::c(3.0) * u(-1) - R::c(10.0) * u(0) + R::c(18.0) * u(1) - R::c(6.0) * u(2) + u(3)) / (R::c(12.0) * h)\n    } else {",
     "(-R::c(3.0) * u(-1) - R::c(10.0) * u(0) + R::c(18.0) * u(1) - R::c(6.0) * u(2) + u(3)) / (R::c(12.0) * h)\n    }, || {")
edit("(-R::c(3.0) * u(1) - R::c(10.0) * u(0) + R::c(18.0) * u(-1) - R::c(6.0) * u(-2) + u(-3)) / (R::c(12.0) * h)\n    };",
     "(-R::c(3.0) * u(1) - R::c(10.0) * u(0) + R::c(18.0) * u(-1) - R::c(6.0) * u(-2) + u(-3)) / (R::c(12.0) * h)\n    });")
# 2. the scheme constants s, c of z4_sc_rhs_with are numbers of the program, one of them also compared
edit("s: R, c: R, chi_floor: R) -> [R; Z4C_FIELDS] {", "s0: f64, c: f64, chi_floor: R) -> [R; Z4C_FIELDS] {\n    let (s, c) = (R::c(s0), R::c(c));")
edit("|k: R| if s == R::c(0.0) {", "|k: R| if s0 == 0.0 {")
edit("let s = if p.formulation == Formulation::Ccz4 { R::c(0.0) } else { R::c(1.0) };", "let s = if p.formulation == Formulation::Ccz4 { 0.0 } else { 1.0 };")
edit("p, s, R::c(1.0), chi_floor);", "p, s, 1.0, chi_floor);")
st = "\n\n".join("#[derive(Clone, Copy)]\n" + generic(s, True) for s in structs)
sp = generic(split.replace("pub(crate) ", "")).replace("split<R: Real>", "split")
open(out, "w").write(f"""// Made by convert.py from solver/src/spacetime/z4c.rs and damping.rs: do not edit.
use super::real::*;
use super::point::*;


{st}

#[derive(Clone, Copy)]
pub struct Damping<R> {{ pub kappa1: R, pub kappa2: R, pub divide_by_lapse: bool }}
impl<R: Real> Damping<R> {{
    {sp}
}}

{body}
""")
print(f"source lines taken: {n_src}; made: {len(open(out).read().splitlines())}; hand-written edits: {hand}")
for k, v in count.items():
    print(f"  {v:5d}  {k}")
