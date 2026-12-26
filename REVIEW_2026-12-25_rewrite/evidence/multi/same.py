"""How much of the several-card code says the same as other GPU-crate code: runs of tokens that occur in both, names kept or not.
usage: same.py ROOT WINDOW"""
import re, sys, os, collections
root, window = sys.argv[1], int(sys.argv[2])
token = re.compile(r'"(?:\\.|[^"\\])*"|[A-Za-z_][A-Za-z0-9_]*|\d[\d_.a-z]*|::|->|=>|[-+*/%&|=<>!]=|&&|\|\||\.\.|\S')
keep = set("fn let mut pub struct impl for in if else match return self Self as ref move loop while break continue usize f64 i32 u64 Vec Option Some None Ok Err Result String str true false map iter zip enumerate collect filter sum max min unwrap expect err arg launch slice len".split())
def tokens(path, names):
    out, cut = [], False
    for no, line in enumerate(open(path), 1):
        if re.match(r'#\[cfg\(.*test.*\)\]', line): cut = True
        if cut and re.match(r'(pub\S* )?mod tests', line): break
        if not line.startswith('#[cfg'): cut = False
        code = re.sub(r'//.*', '', line)
        if re.match(r'\s*(pub(\(.*?\))? )?use ', code): continue
        for t in token.findall(code):
            if not names and re.match(r'[A-Za-z_]', t) and t not in keep: t = 'ID'
            elif not names and re.match(r'\d', t): t = 'N'
            elif not names and t[0] == '"': t = 'S'
            out.append((t, no))
    return out
def same(a, b, names):
    """lines of a (with code) that lie in a run of `window` tokens which also occurs in one of b"""
    seen = set()
    for f in b:
        t = [x[0] for x in tokens(f, names)]
        seen.update(tuple(t[i:i + window]) for i in range(len(t) - window + 1))
    hit = 0; lines = 0; where = {}
    for f in a:
        t = tokens(f, names); marked = set()
        for i in range(len(t) - window + 1):
            if tuple(x[0] for x in t[i:i + window]) in seen: marked.update(x[1] for x in t[i:i + window])
        lines += len({x[1] for x in t}); hit += len(marked); where[f] = marked
    return hit, lines, where
p = lambda *n: [os.path.join(root, x) for x in n]
groups = {
 'vacuum tree in blocks': p('multi/tree.rs', 'multi/moves.rs', 'multi/stage.rs', 'multi/between.rs', 'multi/parts.rs'),
 'star in blocks': p('multi/star.rs', 'multi/star/launch.rs', 'multi/star/neutrinos.rs', 'multi/star/parts.rs', 'multi/star/ring.rs', 'multi/star/stepper.rs', 'multi/star/plan.rs', 'multi/star/memory.rs'),
 'periodic box in blocks': p('multi/periodic.rs'),
 'vacuum tree on one card': p('refine_tree.rs', 'refine_tree/parts.rs', 'refine.rs'),
 'star on one card': p('fluid_tree.rs', 'fluid.rs', 'leakage.rs', 'm1.rs'),
 'periodic box on one card': p('cosmology.rs'),
}
groups = {k: [f for f in v if os.path.exists(f)] for k, v in groups.items()}
print(f'runs of at least {window} tokens; lines with code, without tests')
for names in (True, False):
    print('names and numbers kept' if names else 'names and numbers replaced (same shape)')
    for x, y in [('vacuum tree in blocks', 'vacuum tree on one card'), ('star in blocks', 'star on one card'), ('periodic box in blocks', 'periodic box on one card'), ('star in blocks', 'vacuum tree in blocks'), ('periodic box in blocks', 'vacuum tree in blocks')]:
        h, n, w = same(groups[x], groups[y], names)
        print(f'  {x} ({n}) against {y}: {h} lines = {100 * h / n:.0f} %', {os.path.basename(f): len(m) for f, m in w.items() if m})
a, b = p('multi/parts.rs'), p('multi/tree.rs')
for names in (True, False):
    h, n, w = same(a, b, names); print('multi/parts.rs against multi/tree.rs', 'exact' if names else 'shape', h, 'of', n)
