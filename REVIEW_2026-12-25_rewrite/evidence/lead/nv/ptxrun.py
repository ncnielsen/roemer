"""Run one thread of a PTX kernel on the processor and count what it executes: PTX (made by NVIDIA's compiler) line by line
as C. usage: ptxrun.py KERNEL.one.ptx NAME  -> writes NAME.c with  void NAME(params..., long tid, long *count)"""
import re, sys
src, name = open(sys.argv[1]).read(), sys.argv[2]
body = src[src.index('.visible .entry'):]
params = re.findall(r'\.param (?:\.ptr )?\.(\w+)(?: \.ptr[^,\n]*)? (\w+_param_\d+)', body[:body.index('{')])
code = body[body.index('{') + 1:body.rindex('}')]
CT = {'b8': 'uint8_t', 'u8': 'uint8_t', 'b16': 'uint16_t', 'u16': 'uint16_t', 's16': 'int16_t', 'u32': 'uint32_t', 's32': 'int32_t', 'b32': 'uint32_t', 'u64': 'uint64_t', 's64': 'int64_t', 'b64': 'uint64_t', 'f64': 'double', 'f32': 'float'}
KIND = {'%fd': 'double', '%rd': 'uint64_t', '%r': 'uint32_t', '%p': 'int', '%rs': 'uint16_t', '%f': 'float'}
def reg(x):
    x = x.strip()
    if x in ('%ctaid.x', '%tid.x', '%ntid.x'): return {'%ctaid.x': '(uint32_t)(tid/128)', '%tid.x': '(uint32_t)(tid%128)', '%ntid.x': '128u'}[x]
    m = re.fullmatch(r'0d([0-9A-F]{16})', x)
    if m: return f'hexd(0x{m.group(1)}ull)'
    if re.fullmatch(r'-?\d+', x): return x + 'll'
    if x.startswith('%'): return x.replace('%', 'R')
    return 'A_' + x
def arg(x, t): r = reg(x); return f'(({CT[t]}){r})'
out, counts = [], []
kinds = ['dadd', 'dmul', 'dfma', 'ddiv', 'dsqrt', 'dcmp', 'gload', 'gstore', 'lload', 'lstore', 'int', 'branch']
def count(k, n=1): return f'c[{kinds.index(k)}]+={n};'
def address(a):
    m = re.fullmatch(r'\[([^\]+]+)(?:\+(-?\d+))?\]', a.strip()); b, o = m.group(1), m.group(2) or '0'
    return f'({reg(b) if b.startswith("%") else "(uint64_t)A_" + b}+({o}))'
unknown = set()
for line in code.splitlines():
    l = line.split('//')[0].strip()
    if not l or re.match(r'\.loc\s', l) or l.startswith('.file') or l.startswith('.pragma'): continue
    m = re.match(r'\.local \.align \d+ \.b8\s+(\w+)\[(\d+)\];?', l)
    if m: out.append(f'_Alignas(16) uint8_t A_{m.group(1)}[{m.group(2)}];'); continue
    m = re.match(r'\.reg \.(\w+)\s+(%\w+)<(\d+)>;', l)
    if m:
        t = 'int' if m.group(1) == 'pred' else {'b32': 'uint32_t', 'b64': 'uint64_t', 'f64': 'double', 'b16': 'uint16_t', 'f32': 'float'}[m.group(1)]
        out.append(f'{t} ' + ','.join(m.group(2).replace('%', 'R') + str(i) for i in range(int(m.group(3)))) + ';'); continue
    m = re.match(r'\.reg \.b64\s+(%SPL?);', l)
    if m: out.append(f'uint64_t {reg(m.group(1))};'); continue
    m = re.match(r'(\$?\w+):$', l)
    if m: out.append(m.group(1).replace('$', '') + ':;'); continue
    g = ''
    m = re.match(r'@(!?)(%p\d+)\s+(.*)', l)
    if m: g, l = f'if ({m.group(1)}{reg(m.group(2))}) ', m.group(3)
    l = l.rstrip(';'); op, _, rest = l.partition('\t') if '\t' in l else l.partition(' ')
    op = op.strip(); a = [x.strip() for x in re.findall(r'\s*(\{[^}]*\}|\[[^\]]*\]|[^,]+)', rest) if x.strip()]
    p = op.split('.'); t = p[-1]; s = None
    if op in ('bra', 'bra.uni'): s = count('branch') + f'goto {a[0].replace("$", "")};'
    elif op == 'ret': s = 'return;'
    elif p[0] == 'ld' and p[1] == 'param': s = f'{reg(a[0])}=A_{a[1].strip("[]")};'
    elif p[0] in ('ld', 'st'):
        n = 2 if 'v2' in p else 4 if 'v4' in p else 1; k = ('g' if p[1] == 'global' else 'l') + ('load' if p[0] == 'ld' else 'store')
        rs, ad = (a[0], a[1]) if p[0] == 'ld' else (a[1], a[0]); rs = [x.strip() for x in rs.strip('{}').split(',')]
        s = count(k, n) + ''.join((f'{reg(r)}=(({CT[t]}*){address(ad)})[{i}];' if p[0] == 'ld' else f'(({CT[t]}*){address(ad)})[{i}]={arg(r, t)};') for i, r in enumerate(rs))
    elif p[0] == 'mov': s = f'{reg(a[0])}={reg(a[1]) if a[1].startswith("%") or re.match(r"0d|-?[0-9]", a[1]) else "(uint64_t)A_" + a[1]};'
    elif p[0] == 'cvta': s = f'{reg(a[0])}={reg(a[1])};'
    elif p[0] == 'cvt': s = f'{reg(a[0])}=({CT[p[-2]]}){arg(a[1], t)};'
    elif p[0] == 'setp':
        o = {'eq': '==', 'ne': '!=', 'lt': '<', 'le': '<=', 'gt': '>', 'ge': '>='}
        c = p[1]; x, y = arg(a[1], t), arg(a[2], t)
        e = f'({x}{o[c]}{y})' if c in o and not (t == 'f64' and c == 'ne') else f'({x}<{y}||{x}>{y})' if c == 'ne' else {'neu': f'!({x}=={y})', 'ltu': f'!({x}>={y})', 'geu': f'!({x}<{y})', 'gtu': f'!({x}<={y})', 'leu': f'!({x}>{y})', 'num': f'({x}=={x}&&{y}=={y})', 'nan': f'!({x}=={x}&&{y}=={y})'}[c]
        s = count('dcmp' if t == 'f64' else 'int') + f'{reg(a[0])}={e};'
    elif p[0] == 'selp': s = count('int') + f'{reg(a[0])}={reg(a[3])}?{arg(a[1], t)}:{arg(a[2], t)};'
    elif t == 'f64' and p[0] in ('add', 'sub', 'mul', 'div'): s = count({'add': 'dadd', 'sub': 'dadd', 'mul': 'dmul', 'div': 'ddiv'}[p[0]]) + f'{reg(a[0])}={arg(a[1], t)}{dict(add="+", sub="-", mul="*", div="/")[p[0]]}{arg(a[2], t)};'
    elif t == 'f64' and p[0] == 'rcp': s = count('ddiv') + f'{reg(a[0])}=1.0/{arg(a[1], t)};'
    elif t == 'f64' and p[0] == 'fma': s = count('dfma') + f'{reg(a[0])}=fma({arg(a[1], t)},{arg(a[2], t)},{arg(a[3], t)});'
    elif t == 'f64' and p[0] in ('max', 'min'): s = count('dcmp') + f'{reg(a[0])}=f{p[0]}({arg(a[1], t)},{arg(a[2], t)});'
    elif t == 'f64' and p[0] in ('neg', 'abs', 'sqrt'): s = (count('dsqrt') if p[0] == 'sqrt' else '') + f'{reg(a[0])}={dict(neg="-", abs="fabs", sqrt="sqrt")[p[0]]}({reg(a[1])});'
    elif p[0] == 'mul' and p[1] == 'wide': s = count('int') + f'{reg(a[0])}=(({ "int64_t" if t[0]=="s" else "uint64_t"}){arg(a[1], t)})*{arg(a[2], t)};'
    elif p[0] == 'mad' and p[1] == 'lo': s = count('int') + f'{reg(a[0])}={arg(a[1], t)}*{arg(a[2], t)}+{arg(a[3], t)};'
    elif t == 'pred': s = f'{reg(a[0])}=' + (f'{reg(a[1])}{dict(zip(("and", "or", "xor"), "&|^"))[p[0]]}{reg(a[2])};' if p[0] != 'not' else f'!{reg(a[1])};')
    elif p[0] in ('add', 'sub', 'mul', 'div', 'rem', 'and', 'or', 'xor', 'shl', 'shr'):
        o = dict(add='+', sub='-', mul='*', div='/', rem='%', shl='<<', shr='>>', xor='^'); o['and'] = '&'; o['or'] = '|'
        s = count('int') + f'{reg(a[0])}={arg(a[1], t)}{o[p[0]]}{arg(a[2], "u32" if p[0] in ("shl", "shr") else t)};'
    elif p[0] in ('min', 'max'): s = count('int') + f'{reg(a[0])}={arg(a[1], t)}{"<" if p[0] == "min" else ">"}{arg(a[2], t)}?{arg(a[1], t)}:{arg(a[2], t)};'
    elif p[0] == 'neg': s = count('int') + f'{reg(a[0])}=-{arg(a[1], t)};'
    elif p[0] == 'not': s = count('int') + f'{reg(a[0])}=~{arg(a[1], t)};'
    if s is None: unknown.add(op); s = '/* ? */'
    out.append(g + '{' + s + '}')
if unknown: sys.exit('unknown: ' + ' '.join(sorted(unknown)))
sig = ', '.join(f'{CT[t]} A_{n}' for t, n in params)
print(f'#include <stdint.h>\n#include <math.h>\n#include <string.h>\nstatic double hexd(uint64_t x){{double d;memcpy(&d,&x,8);return d;}}\n/* {" ".join(kinds)} */\nvoid {name}({sig}, long tid, long *c) {{\n' + '\n'.join(out) + '\n}')
