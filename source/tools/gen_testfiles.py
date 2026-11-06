"""Write synthetic MemRBC-like test objects in R serialization (rds / RData / qs2) and qdata format,
without R. Used to test the Rust reader."""
import struct, gzip, bz2, lzma, math, random, sys, os
import zstandard

class W:
    def __init__(s, xdr=True): s.b = bytearray(); s.xdr = xdr
    def i(s, v): s.b += struct.pack('>i' if s.xdr else '<i', v)
    def d(s, v): s.b += struct.pack('>d' if s.xdr else '<d', v)
    def raw(s, x): s.b += x

def flags(t, obj=False, attr=False, tag=False, levs=0):
    return t | (1 << 8 if obj else 0) | (1 << 9 if attr else 0) | (1 << 10 if tag else 0) | (levs << 12)

class Sym:
    def __init__(s, n): s.n = n

def charsxp(w, s):
    if s is None: w.i(9); w.i(-1); return
    e = s.encode(); w.i(flags(9, levs=64 if any(c > 127 for c in e) else 0)); w.i(len(e)); w.raw(e)

class Ser:
    def __init__(s, w): s.w = w; s.syms = {}
    def sym(s, name):
        if name in s.syms: s.w.i((s.syms[name] << 8) | 255); return
        s.w.i(1); charsxp(s.w, name); s.syms[name] = len(s.syms) + 1
    def attrs(s, at):
        for k, v in at:
            s.w.i(flags(2, tag=True)); s.sym(k); s.obj(v)
        s.w.i(254)
    def obj(s, o, at=None):
        w = s.w; at = list(at or [])
        if isinstance(o, R): at = o.attrs + at; o = o.val
        isobj = any(k == 'class' for k, _ in at)
        if o is None: w.i(254); return
        if isinstance(o, AltSeq):
            w.i(238)
            # info: pairlist(class sym, pkg sym, type int)
            w.i(flags(2)); s.sym('compact_intseq'); w.i(flags(2)); s.sym('base'); w.i(flags(2)); w.i(13); w.i(1); w.i(13); w.i(254)
            w.i(14); w.i(3); w.d(o.n); w.d(o.start); w.d(1.0)
            if at: s.attrs_as_pairlist(at)
            else: w.i(254)
            return
        if isinstance(o, list):
            o = [float(x) for x in o]
            w.i(flags(14, isobj, bool(at))); w.i(len(o)); [w.d(x) for x in o]
        elif isinstance(o, Ints):
            w.i(flags(13, isobj, bool(at))); w.i(len(o.v)); [w.i(x) for x in o.v]
        elif isinstance(o, Lgl):
            w.i(flags(10, isobj, bool(at))); w.i(len(o.v)); [w.i(x) for x in o.v]
        elif isinstance(o, Strs):
            w.i(flags(16, isobj, bool(at))); w.i(len(o.v)); [charsxp(w, x) for x in o.v]
        elif isinstance(o, dict):
            at = [('names', Strs(list(o.keys())))] + at
            w.i(flags(19, isobj, True)); w.i(len(o))
            for v in o.values(): s.obj(v)
        elif isinstance(o, Env):
            w.i(4); w.i(0); w.i(253); s.attrs_frame(o.frame); w.i(254); w.i(254); return
        else: raise TypeError(type(o))
        if at: s.attrs(at)
    def attrs_as_pairlist(s, at):
        s.w.i(flags(2, tag=True)); s.sym(at[0][0]); s.obj(at[0][1])
        for k, v in at[1:]: s.w.i(flags(2, tag=True)); s.sym(k); s.obj(v)
        s.w.i(254)
    def attrs_frame(s, fr):
        for k, v in fr.items(): s.w.i(flags(2, tag=True)); s.sym(k); s.obj(v)
        s.w.i(254)

class R:
    def __init__(s, val, **attrs): s.val = val; s.attrs = [(k.replace('_dot_', '.'), v) for k, v in attrs.items()]
class Ints:
    def __init__(s, v): s.v = v
class Lgl:
    def __init__(s, v): s.v = v
class Strs:
    def __init__(s, v): s.v = v
class AltSeq:
    def __init__(s, n, start=1): s.n = n; s.start = start
class Env:
    def __init__(s, frame): s.frame = frame

def stream(o, xdr=True, version=3):
    w = W(xdr); w.raw(b'X\n' if xdr else b'B\n'); w.i(version); w.i(4 * 65536 + 4 * 256 + 1); w.i(3 * 65536 + 5 * 256)
    if version == 3: w.i(5); w.raw(b'UTF-8')
    Ser(w).obj(o); return bytes(w.b)

def rdata(named, xdr=True):
    w = W(xdr); w.raw(b'RDX3\n' + (b'X\n' if xdr else b'B\n')); w.i(3); w.i(4 * 65536 + 4 * 256 + 1); w.i(3 * 65536 + 5 * 256); w.i(5); w.raw(b'UTF-8')
    s = Ser(w)
    for k, v in named.items():
        w.i(flags(2, tag=True)); s.sym(k); s.obj(v)
    w.i(254); return bytes(w.b)

def shuffle(b, es=8):
    n = len(b); rem = n % es; ne = (n - rem) // es
    out = bytearray(n)
    for j in range(es):
        for i in range(ne): out[j * ne + i] = b[i * es + j]
    out[n - rem:] = b[n - rem:]
    return bytes(out)

def qx(payload, magic, shuffle_blocks=False, bs=1 << 20):
    hdr = bytes([0x0B, 0x0E, 0x0A, magic, 1, 1, 2, 1 if shuffle_blocks else 0]) + bytes(16)
    out = bytearray(hdr); cctx = zstandard.ZstdCompressor(level=3)
    for p in range(0, len(payload), bs):
        blk = payload[p:p + bs]
        if shuffle_blocks and (p // bs) % 2 == 1:
            z = cctx.compress(shuffle(blk)); out += struct.pack('<I', len(z) | 0x80000000) + z
        else:
            z = cctx.compress(blk); out += struct.pack('<I', len(z)) + z
    return bytes(out)

# ---- qdata (deferred payload layout) ----
def qdata_obj(o):
    struct_b = bytearray(); payloads = {'s': [], 'c': [], 'r': [], 'i': [], 'raw': []}
    def hdr(kind, n, nattr):
        if nattr: struct_b.extend(bytes([0xE0 | nattr]) if nattr < 32 else bytes([0x1E, nattr]))
        base5 = {'lgl': 0x80, 'int': 0x60, 'real': 0x40, 'chr': 0xA0, 'list': 0x20}[kind]
        h32 = {'lgl': 0x0F, 'int': 0x0B, 'real': 0x07, 'chr': 0x13, 'list': 0x03}[kind]
        if n < 32: struct_b.append(base5 | n)
        else: struct_b.append(h32); struct_b.extend(struct.pack('<I', n))
    def strg(buf, x):
        e = x.encode(); buf.append(len(e)) if len(e) < 253 else (buf.append(253), buf.extend(struct.pack('<H', len(e)))); buf.extend(e)
    def attrs(at):
        for k, v in at: strg(struct_b, k); rec(v)
    def rec(o, at=None):
        at = list(at or [])
        if isinstance(o, R): at = o.attrs + at; o = o.val
        if o is None: struct_b.append(0); return
        if isinstance(o, dict):
            at = [('names', Strs(list(o.keys())))] + at
            hdr('list', len(o), len(at)); attrs(at)
            for v in o.values(): rec(v)
        elif isinstance(o, list):
            o = [float(x) for x in o]; hdr('real', len(o), len(at)); attrs(at); payloads['r'].append(struct.pack('<%dd' % len(o), *o))
        elif isinstance(o, (Ints, Lgl)):
            hdr('int' if isinstance(o, Ints) else 'lgl', len(o.v), len(at)); attrs(at); payloads['i'].append(struct.pack('<%di' % len(o.v), *o.v))
        elif isinstance(o, AltSeq):
            v = list(range(int(o.start), int(o.start) + int(o.n))); hdr('int', len(v), len(at)); attrs(at); payloads['i'].append(struct.pack('<%di' % len(v), *v))
        elif isinstance(o, Strs):
            hdr('chr', len(o.v), len(at)); attrs(at); b = bytearray(); [strg(b, x) for x in o.v]; payloads['s'].append(bytes(b))
        else: raise TypeError(type(o))
    rec(o)
    return bytes(struct_b) + b''.join(b''.join(payloads[k]) for k in ['s', 'c', 'r', 'i', 'raw'])

# ---- shapes ----
def coeffs(L, rng, amp=0.35, c=1.0):
    K = (L + 1) ** 2 - 1
    A = [[0.0] * 3 for _ in range(K)]
    aref = [[7.731, 0, 0], [0, 0, 5.076], [0, 7.731, 0]]
    for i in range(3):
        for j in range(3): A[i][j] = aref[i][j]
    # l = 2, K = 0 component on z (biconcave-ish)
    A[3 + 2][2] = -1.6 * c
    for k in range(8, K):
        l = int(math.isqrt(k + 1)); A[k] = [amp * rng.uniform(-1, 1) / l ** 2.5 for _ in range(3)]
    return A

def colmajor(A):  # [K,3] -> column-major list
    return [A[k][c] for c in range(3) for k in range(len(A))]

def main(out):
    rng = random.Random(7); L = 6; K = (L + 1) ** 2 - 1
    A = coeffs(L, rng)
    aref = [7.731, 0, 0, 0, 0, 7.731, 0, 5.076, 0]
    mem = R({
        'A': R(colmajor(A), dim=Ints([K, 3]), C0=[1.3]),
        'bas': {'L_max': Ints([L]), 'Pointsymmetry': Lgl([0])},
        'Params': {'M.K_b': [0.2], 'M.K_ADE': [0.2], 'M.C0': [1.3], 'M.mu': [2.5]},
        'Ref': {'ARef': R(aref, dim=Ints([3, 3]))},
        'grd': {'GridType': Strs(['WGrid']), 'U': [0.1] * 2000},
        'history': Strs(['created', 'Newton converged', 'saved']),
        'idx': AltSeq(10),
        'env': Env({'x': [1.0]}),
    }, **{'class': Strs(['MemRBC'])})
    N = 7
    phi = []
    for j in range(N):
        Aj = coeffs(L, random.Random(100 + j), amp=0.2, c=0.4 + 0.2 * j); phi += colmajor(Aj)
    chain = R({
        'phi': R(phi, dim=Ints([3 * K, N])),
        'basis': {'L': Ints([L]), 'Ai': Ints([K]), 'pointsym': Lgl([0])},
        'par': {'K_b': [0.2], 'K_ADE': [0.2], 'Ka': [5.0], 'mu': [2.5]},
        'C0': [1.0 + 0.1 * j for j in range(N)],
        'ref': {'ARef': R(aref, dim=Ints([3, 3]))},
        'grid': {'type': Strs(['RGrid']), 'ndof': Ints([1260])},
        'Newton': {'iter': Ints([12])},
    }, **{'class': Strs(['MemChain'])})
    os.makedirs(out, exist_ok=True)
    s = stream(mem)
    open(f'{out}/memrbc.rds', 'wb').write(gzip.compress(s))
    open(f'{out}/memrbc_xz.rds', 'wb').write(lzma.compress(s, format=lzma.FORMAT_XZ))
    open(f'{out}/memrbc_bz2.rds', 'wb').write(bz2.compress(s))
    open(f'{out}/memrbc_v2.rds', 'wb').write(gzip.compress(stream(R(mem.val, **{'class': Strs(['MemRBC'])}) if False else mem, version=2)) if False else gzip.compress(s))
    open(f'{out}/chain.qs2', 'wb').write(qx(stream(chain, xdr=False), 0xC1))
    big = R(dict(chain.val, pad=[0.5] * 300000), **{'class': Strs(['MemChain'])})
    open(f'{out}/chain_big_shuffle.qs2', 'wb').write(qx(stream(big, xdr=False), 0xC1, shuffle_blocks=True))
    open(f'{out}/chain.RData', 'wb').write(gzip.compress(rdata({'notes': Strs(['hello']), 'M': chain})))
    plain = R(colmajor(A), dim=Ints([K, 3]), C0=[0.8])
    open(f'{out}/plain.rds', 'wb').write(gzip.compress(stream(plain)))
    open(f'{out}/chain.qdata', 'wb').write(qx(qdata_obj(chain), 0xCD))
    print('written to', out)

main(sys.argv[1] if len(sys.argv) > 1 else 'testdata')
