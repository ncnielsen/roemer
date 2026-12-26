"""NVIDIA's compiled kernels (PTX) as C, line by line, with counters: so that what the device compiler made can be run and compared without a card.
Every instruction of the text becomes one C statement with PTX's meaning (rounding, NaN, clamped shifts and conversions). One thread at a time, like the emulation.
module(ptx, names) -> C text with  static void ptx_NAME(parameters)  for each kernel of `names`; the thread's place is read from the emulation's blockIdx, threadIdx, blockDim, gridDim."""
import re
CT = {'b8': 'uint8_t', 'u8': 'uint8_t', 's8': 'int8_t', 'b16': 'uint16_t', 'u16': 'uint16_t', 's16': 'int16_t', 'u32': 'uint32_t', 's32': 'int32_t', 'b32': 'uint32_t', 'u64': 'uint64_t', 's64': 'int64_t', 'b64': 'uint64_t', 'f64': 'double', 'f32': 'float'}
BITS = {'8': 8, '16': 16, '32': 32, '64': 64}
KINDS = ['dadd', 'dmul', 'ddiv', 'dsqrt', 'dcmp', 'dfma', 'gload', 'gstore', 'lload', 'lstore', 'int', 'branch']
HEAD = r'''
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#define NK 12
static inline double p_hex(uint64_t x) { double d; memcpy(&d, &x, 8); return d; }
static inline uint64_t p_bits(double d) { uint64_t x; memcpy(&x, &d, 8); return x; }
static inline double p_min(double a, double b) { if (a != a) return b; if (b != b) return a; if (a == b) return signbit(a) ? a : b; return a < b ? a : b; }
static inline double p_max(double a, double b) { if (a != a) return b; if (b != b) return a; if (a == b) return signbit(a) ? b : a; return a > b ? a : b; }
/* the sum rounded towards zero: the nearest sum, one step back if it is larger in size than the exact one */
static inline double p_addrz(double a, double b) {
    double s = a + b; if (!isfinite(s)) return s;
    double bb = s - a, e = (a - (s - bb)) + (b - bb);
    if ((s > 0 && e < 0) || (s < 0 && e > 0)) return nextafter(s, 0.0);
    return s;
}
static inline int32_t p_s32(double x) { if (x != x) return 0; if (x >= 2147483647.0) return 2147483647; if (x <= -2147483648.0) return (int32_t)0x80000000; return (int32_t)x; }
static inline int64_t p_s64(double x) { if (x != x) return 0; if (x >= 9223372036854775807.0) return INT64_MAX; if (x <= -9223372036854775808.0) return INT64_MIN; return (int64_t)x; }
static inline double p_sat(double x) { if (x != x) return 0.0; return x < 0.0 ? 0.0 : x > 1.0 ? 1.0 : x; }
static inline uint64_t p_shl(uint64_t a, uint32_t n, int w) { return n >= (uint32_t)w ? 0 : a << n; }
static inline uint64_t p_shr(uint64_t a, uint32_t n, int w) { return n >= (uint32_t)w ? 0 : a >> n; }
static inline int64_t p_sar(int64_t a, uint32_t n, int w) { return a >> (n >= (uint32_t)w ? w - 1 : n); }
'''
class Fault(Exception): pass
def reg(x):
    x = x.strip()
    s = {'%ctaid.x': 'blockIdx.x', '%tid.x': 'threadIdx.x', '%ntid.x': 'blockDim.x', '%nctaid.x': 'gridDim.x'}
    if x in s: return s[x]
    if x[0] == '%': return x.replace('%', 'R').replace('$', '')
    m = re.fullmatch(r'0d([0-9A-Fa-f]{16})', x)
    if m: return f'p_hex(0x{m.group(1)}ull)'
    if re.fullmatch(r'-?\d+', x): return x + 'll' if x != '-9223372036854775808' else 'INT64_MIN'
    raise Fault('operand ' + x)
def val(x, t): return f'(({CT[t]}){reg(x)})'
def width(t): return BITS[t[1:]]
def address(a, names, kernel):
    m = re.fullmatch(r'\[\s*([^\]+\s]+)\s*(?:\+\s*(-?\d+))?\s*\]', a); b, o = m.group(1), m.group(2) or '0'
    if b.startswith('%'): return f'({reg(b)}+({o}))'
    if b in names: return f'((uint64_t)G_{b}+({o}))'
    if b in kernel: return f'((uint64_t)L_{b.replace("$","")}+({o}))'
    raise Fault('address ' + a)
def statement(op, a, names, local, args):
    """C text and the kind it counts as"""
    p = op.split('.'); t = p[-1]; f64 = t == 'f64'
    ad = lambda x: address(x, names, local)
    if op in ('bra', 'bra.uni'): return f'goto {a[0].replace("$", "")};', 'branch'
    if op in ('ret', 'exit'): return 'return;', None
    if p[0] == 'ld' and p[1] == 'param':
        n = a[1].strip('[]'); assert n in args, n; return f'{reg(a[0])}=A_{n};', None
    if p[0] in ('ld', 'st'):
        n = 2 if 'v2' in p else 4 if 'v4' in p else 1
        space = p[1] if p[1] in ('global', 'local', 'const', 'shared') else 'global'
        k = ('l' if space == 'local' else 'g') + ('load' if p[0] == 'ld' else 'store')
        rs, m = (a[0], a[1]) if p[0] == 'ld' else (a[1], a[0]); rs = [x.strip() for x in rs.strip('{}').split(',')]
        if p[0] == 'ld': return f'{{{CT[t]}*q=({CT[t]}*){ad(m)};' + ''.join(f'{reg(r)}=q[{i}];' for i, r in enumerate(rs)) + '}', (k, n)
        return f'{{{CT[t]}*q=({CT[t]}*){ad(m)};' + ''.join(f'q[{i}]={val(r, t)};' for i, r in enumerate(rs)) + '}', (k, n)
    if p[0] == 'atom':
        what = p[2]; q = f'({CT[t]}*){ad(a[1])}'
        if what == 'add': return f'{reg(a[0])}=__sync_fetch_and_add({q},{val(a[2], t)});', 'gstore'
        if what == 'max': return f'{{{CT[t]}*q={q};{CT[t]} o=*q,v={val(a[2], t)};while(o<v){{{CT[t]} w=__sync_val_compare_and_swap(q,o,v);if(w==o)break;o=w;}}{reg(a[0])}=o;}}', 'gstore'
        if what == 'cas': return f'{reg(a[0])}=__sync_val_compare_and_swap({q},{val(a[2], t)},{val(a[3], t)});', 'gstore'
        raise Fault(op)
    if p[0] == 'mov':
        if a[0].startswith('{'):
            lo, hi = [x.strip() for x in a[0].strip('{}').split(',')]
            v = f'p_bits({reg(a[1])})' if a[1].startswith('%fd') else f'(uint64_t){reg(a[1])}'
            return f'{{uint64_t v={v};{reg(lo)}=(uint32_t)v;{reg(hi)}=(uint32_t)(v>>32);}}', None
        if a[1].startswith('{'):
            lo, hi = [x.strip() for x in a[1].strip('{}').split(',')]; v = f'((uint64_t)(uint32_t){reg(hi)}<<32|(uint32_t){reg(lo)})'
            return f'{reg(a[0])}=' + (f'p_hex({v})' if a[0].startswith('%fd') else v) + ';', None
        x = a[1]
        if x in names: return f'{reg(a[0])}=(uint64_t)G_{x};', None
        if x in local: return f'{reg(a[0])}=(uint64_t)L_{x.replace("$","")};', None
        if t == 'b64' and a[0].startswith('%fd') and x.startswith('%rd'): return f'{reg(a[0])}=p_hex({reg(x)});', None
        if t == 'b64' and a[0].startswith('%rd') and x.startswith('%fd'): return f'{reg(a[0])}=p_bits({reg(x)});', None
        return f'{reg(a[0])}={reg(x)};', None
    if p[0] in ('cvta', ):
        x = a[1]; return f'{reg(a[0])}=' + (f'(uint64_t)G_{x}' if x in names else f'(uint64_t)L_{x.replace("$","")}' if x in local else reg(x)) + ';', None
    if p[0] == 'cvt':
        d, s = p[-2], p[-1]; x = val(a[1], s)
        if 'sat' in p: assert d == s == 'f64'; return f'{reg(a[0])}=p_sat({x});', 'dcmp'
        if s == 'f64' and d == 'f64': return f'{reg(a[0])}={dict(rzi="trunc", rmi="floor", rpi="ceil", rni="nearbyint")[p[1]]}({x});', 'dcmp'
        if s == 'f64': assert 'rzi' in p, op; return f'{reg(a[0])}=({CT[d]})p_{"s64" if d in ("s64", "u64") else "s32"}({x});', 'dcmp'
        return f'{reg(a[0])}=({CT[d]}){x};', 'dcmp' if d == 'f64' else 'int'
    if p[0] == 'setp':
        assert len(p) == 3, op
        c, x, y = p[1], val(a[1], t), val(a[2], t); o = {'eq': '==', 'ne': '!=', 'lt': '<', 'le': '<=', 'gt': '>', 'ge': '>=', 'lo': '<', 'ls': '<=', 'hi': '>', 'hs': '>='}
        if f64 and c == 'ne': e = f'({x}<{y}||{x}>{y})'
        elif c in o: e = f'({x}{o[c]}{y})'
        else: e = {'neu': f'!({x}=={y})', 'ltu': f'!({x}>={y})', 'geu': f'!({x}<{y})', 'gtu': f'!({x}<={y})', 'leu': f'!({x}>{y})', 'equ': f'!({x}<{y}||{x}>{y})', 'num': f'({x}=={x}&&{y}=={y})', 'nan': f'!({x}=={x}&&{y}=={y})'}[c]
        return f'{reg(a[0])}={e};', 'dcmp' if f64 else 'int'
    if p[0] == 'selp': return f'{reg(a[0])}={reg(a[3])}?{val(a[1], t) if t != "b64" or not a[0].startswith("%fd") else reg(a[1])}:{val(a[2], t) if t != "b64" or not a[0].startswith("%fd") else reg(a[2])};', 'int'
    if f64:
        r = p[1] if len(p) > 2 else ''
        if p[0] == 'add' and r == 'rz': return f'{reg(a[0])}=p_addrz({val(a[1], t)},{val(a[2], t)});', 'dadd'
        if p[0] in ('add', 'sub', 'mul', 'div'): assert r in ('rn', ''), op; return f'{reg(a[0])}={val(a[1], t)}{dict(add="+", sub="-", mul="*", div="/")[p[0]]}{val(a[2], t)};', {'add': 'dadd', 'sub': 'dadd', 'mul': 'dmul', 'div': 'ddiv'}[p[0]]
        if p[0] == 'rcp': assert r == 'rn'; return f'{reg(a[0])}=1.0/{val(a[1], t)};', 'ddiv'
        if p[0] == 'fma': assert r == 'rn'; return f'{reg(a[0])}=fma({val(a[1], t)},{val(a[2], t)},{val(a[3], t)});', 'dfma'
        if p[0] in ('max', 'min'): return f'{reg(a[0])}=p_{p[0]}({val(a[1], t)},{val(a[2], t)});', 'dcmp'
        if p[0] == 'sqrt': assert r == 'rn'; return f'{reg(a[0])}=sqrt({val(a[1], t)});', 'dsqrt'
        if p[0] == 'neg': return f'{reg(a[0])}=-{val(a[1], t)};', None
        if p[0] == 'abs': return f'{reg(a[0])}=fabs({val(a[1], t)});', None
        if p[0] == 'copysign': return f'{reg(a[0])}=copysign({val(a[2], t)},{val(a[1], t)});', None
        raise Fault(op)
    if t == 'pred':
        if p[0] == 'not': return f'{reg(a[0])}=!{reg(a[1])};', None
        return f'{reg(a[0])}={reg(a[1])}{dict(zip(("and", "or", "xor"), "&|^"))[p[0]]}{reg(a[2])};', None
    if t in CT and t != 'f32':
        w = width(t); x = val(a[1], t); y = val(a[2], t) if len(a) > 2 else None; u = 'uint%d_t' % w
        if p[0] == 'mul' and p[1] == 'wide': W = ('int%d_t' if t[0] == 's' else 'uint%d_t') % (2 * w); return f'{reg(a[0])}=({W}){x}*({W}){y};', 'int'
        if p[0] == 'mul' and p[1] == 'hi': W = ('__int128' if t[0] == 's' else 'unsigned __int128') if w == 64 else ('int64_t' if t[0] == 's' else 'uint64_t'); return f'{reg(a[0])}=({CT[t]})((({W}){x}*({W}){y})>>{w});', 'int'
        if p[0] in ('add', 'sub', 'mul'): return f'{reg(a[0])}=({u})(({u}){x}{dict(add="+", sub="-", mul="*")[p[0]]}({u}){y});', 'int'
        if p[0] == 'mad': assert p[1] == 'lo'; return f'{reg(a[0])}=({u})(({u}){x}*({u}){y}+({u}){val(a[3], t)});', 'int'
        if p[0] in ('div', 'rem'): return f'{reg(a[0])}={x}{"/" if p[0] == "div" else "%"}{y};', 'int'
        if p[0] in ('and', 'or', 'xor'): return f'{reg(a[0])}={x}{dict(zip(("and", "or", "xor"), "&|^"))[p[0]]}{y};', 'int'
        if p[0] == 'not': return f'{reg(a[0])}=({u})~{x};', 'int'
        if p[0] == 'bfi': return f'{{uint64_t len={reg(a[4])},pos={reg(a[3])},m=(len>=64?~0ull:(1ull<<len)-1)<<pos;{reg(a[0])}=({u})(((({u}){x}<<pos)&m)|(({u}){y}&~m));}}', 'int'
        if p[0] == 'bfe' and t[0] == 'u': return f'{{uint64_t len={reg(a[3])};{reg(a[0])}=({u})(({x}>>{reg(a[2])})&(len>=64?~0ull:(1ull<<len)-1));}}', 'int'
        if p[0] == 'neg': return f'{reg(a[0])}=({u})(0-({u}){x});', 'int'
        if p[0] == 'abs': return f'{reg(a[0])}={x}<0?-{x}:{x};', 'int'
        if p[0] == 'shl': return f'{reg(a[0])}=({u})p_shl(({u}){x},(uint32_t){reg(a[2])},{w});', 'int'
        if p[0] == 'shr': return f'{reg(a[0])}=' + (f'({u})p_sar({x},(uint32_t){reg(a[2])},{w});' if t[0] == 's' else f'({u})p_shr(({u}){x},(uint32_t){reg(a[2])},{w});'), 'int'
        if p[0] in ('min', 'max'): return f'{reg(a[0])}={x}{"<" if p[0] == "min" else ">"}{y}?{x}:{y};', 'int'
    raise Fault(op + ' ' + str(a))
RT = {'pred': 'int', 'b16': 'uint16_t', 'b32': 'uint32_t', 'b64': 'uint64_t', 'f64': 'double', 'f32': 'float'}
def operands(rest):
    out, d, cur = [], 0, ''
    for c in rest:
        if c in '{[(': d += 1
        if c in '}])': d -= 1
        if c == ',' and d == 0: out.append(cur.strip()); cur = ''
        else: cur += c
    if cur.strip(): out.append(cur.strip())
    return out
def kernel(name, params, body, names, index):
    out, block, local = [], {}, set()
    def flush():
        if block: out.append(''.join(f'c[{KINDS.index(k)}]+={n};' for k, n in block.items())); block.clear()
    pending = []                                   # the statements of a block come after its count
    def close():
        flush(); out.extend(pending); pending.clear()
    for line in body.split('\n'):
        l = line.split('//')[0].strip()
        if not l or re.match(r'\.(loc|file|pragma|section)\b', l): continue
        if l in '{}': pending.append(l) if l == '{' else pending.append('}'); continue
        m = re.match(r'\.local \.align (\d+) \.b8\s+(\S+)\[(\d+)\];', l)
        if m: local.add(m.group(2)); out.append(f'_Alignas(16) uint8_t L_{m.group(2).replace("$","")}[{m.group(3)}];'); continue
        m = re.match(r'\.reg \.(\w+)\s+(%\w+)<(\d+)>;', l)
        if m: out.append(f'{RT[m.group(1)]} ' + ','.join(m.group(2).replace('%', 'R') + str(i) for i in range(int(m.group(3)))) + ';'); continue
        m = re.match(r'\.reg \.(\w+)\s+(%\w+);', l)
        if m: (pending if m.group(2) == '%temp' else out).append(f'{RT[m.group(1)]} {reg(m.group(2))};'); continue
        m = re.match(r'(\$?\w+):$', l)
        if m: close(); out.append(m.group(1).replace('$', '') + ':;'); continue
        g = ''; m = re.match(r'@(!?)(%p\d+)\s+(.*)', l)
        if m: g, l = f'if({m.group(1)}{reg(m.group(2))}) ', m.group(3)
        l = l.rstrip(';').strip(); q = re.match(r'(\S+)\s*(.*)', l, re.S); op, a = q.group(1), operands(q.group(2))
        s, k = statement(op, a, names, local, dict(params))
        if k is not None:
            kind, n = k if isinstance(k, tuple) else (k, 1); block[kind] = block.get(kind, 0) + n
        pending.append(g + ('{' + s + '}' if g else s))
        if op.startswith('bra') or op == 'ret': close()
    close()
    sig = ', '.join(f'{CT[t]} A_{n}' for n, t in params)
    return f'static void ptx_{name}({sig}) {{\nuint64_t* c = p_count[{index}];\n' + '\n'.join(out) + '\n}\n'
def module(ptx, wanted):
    ptx = re.sub(r'/\*.*?\*/', '', ptx, flags=re.S)
    names, out = {}, []
    head = ptx[:ptx.index('.visible .entry')]
    for m in re.finditer(r'^\.(global|const)\s+(?:\.align (\d+) )?\.(\w+)\s+(\w+)(?:\[(\d+)\])?(?:\s*=\s*(\{.*?\}|\S+?))?;', head, re.M | re.S):
        space, al, t, n, size, init = m.groups(); names[n] = 1
        if size: out.append(f'static _Alignas(16) {CT[t]} G_{n}[{size}]' + (' = ' + init if init else '') + ';')
        else: out.append(f'static {CT[t]} G_{n}[1]' + (f' = {{{init if not init.startswith("0d") else "0"}}}' if init else '') + ';'); 
        if init and init.startswith('0d'): out.append(f'__attribute__((constructor)) static void init_{n}(void) {{ G_{n}[0] = p_hex(0x{init[2:]}ull); }}')
    entries = {}
    for part in ptx.split('.visible .entry ')[1:]:
        n = part[:part.index('(')].strip()
        if n not in wanted: continue
        a = part.index('('); d = 0
        for i in range(a, len(part)):
            d += (part[i] == '(') - (part[i] == ')')
            if d == 0: break
        params = [(x, t) for t, x in re.findall(r'\.param \.(\w+)(?: \.ptr[^,\n]*?)? (\w+)\s*[,\n)]', part[a:i + 1] + '\n')]
        b = part.index('{', i); entries[n] = (params, part[b + 1:part.rindex('}')])
    missing = [n for n in wanted if n not in entries]
    if missing: raise Fault('no entry ' + ' '.join(missing))
    order = list(entries)
    out.append(f'static __thread uint64_t p_count[{len(order)}][NK];')
    for i, n in enumerate(order): out.append(kernel(n, *entries[n], names, i))
    return '\n'.join(out), order, {n: entries[n][0] for n in order}
if __name__ == '__main__':
    import sys
    t = open(sys.argv[1]).read(); w = re.findall(r'\.visible \.entry (\w+)', t)
    c, order, params = module(t, w); print(len(c), 'bytes of C,', len(order), 'kernels')
    open(sys.argv[2], 'w').write(HEAD + 'struct p3 { unsigned x, y, z; }; static __thread struct p3 blockIdx, threadIdx, blockDim, gridDim;\n' + c)
