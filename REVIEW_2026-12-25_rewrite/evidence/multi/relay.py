"""A cable between two probes: relay.py LISTEN_PORT TO_PORT MODE [args].
Modes: pass | cut DIR BYTES | stall DIR BYTES SECONDS | rate DIR BYTES_PER_S | flip DIR BYTE BIT | order K SPEC
DIR: 1 (first to second), 2, or 0 (both). `order`: the K-th command from the first gets another payload (SPEC, python) and a right checksum."""
import socket, struct, sys, threading, time
def table():
    t = []
    for i in range(256):
        c = i
        for _ in range(8):
            c = (c >> 1) ^ 0x82F63B78 if c & 1 else c >> 1
        t.append(c)
    return t
T = table()
def crc(b):
    c = 0xFFFFFFFF
    for x in b:
        c = (c >> 8) ^ T[(c ^ x) & 255]
    return c ^ 0xFFFFFFFF
def header(h, load):
    h = bytearray(h[:20]) + struct.pack("<II", len(load), crc(load))
    return bytes(h) + struct.pack("<I", crc(h))
def raw(src, dst, which, mode, args, log):
    seen = 0
    try:
        while True:
            b = src.recv(1 << 16)
            if not b:
                break
            if mode == "cut" and int(args[0]) in (0, which) and seen + len(b) >= int(args[1]):
                dst.sendall(b[: int(args[1]) - seen]); log(f"cut direction {which} after {args[1]} bytes")
                src.close(); dst.close(); return
            if mode == "stall" and int(args[0]) in (0, which) and seen < int(args[1]) <= seen + len(b):
                log(f"direction {which} stalls for {args[2]} s"); time.sleep(float(args[2])); log("goes on")
            if mode == "rate" and int(args[0]) in (0, which):
                r = float(args[1])
                for i in range(0, len(b), 4096):
                    dst.sendall(b[i:i + 4096]); time.sleep(len(b[i:i + 4096]) / r)
                seen += len(b); continue
            if mode == "flip" and int(args[0]) == which and seen <= int(args[1]) < seen + len(b):
                b = bytearray(b); b[int(args[1]) - seen] ^= 1 << int(args[2]); b = bytes(b); log(f"flipped byte {args[1]}")
            dst.sendall(b); seen += len(b)
    except OSError as e:
        log(f"direction {which}: {e}")
    log(f"direction {which}: {seen} bytes")
    for s in (dst,):
        try: s.shutdown(socket.SHUT_WR)
        except OSError: pass
def exactly(s, n):
    b = b""
    while len(b) < n:
        x = s.recv(n - len(b))
        if not x: raise OSError("closed")
        b += x
    return b
def orders(src, dst, args, log):
    k, spec, count = int(args[0]), args[1], 0
    try:
        while True:
            h = exactly(src, 32); n = struct.unpack("<I", h[20:24])[0]; load = exactly(src, n)
            if h[6] == 1:
                if count == k:
                    new = eval(spec, {"struct": struct, "load": load, "u": lambda *v: b"".join(struct.pack("<Q", x & (2**64 - 1)) for x in v), "d": lambda *v: b"".join(struct.pack("<d", x) for x in v)})
                    log(f"order {count} ({len(load)} bytes, kind {load[:8].hex()}) becomes {len(new)} bytes"); load = new; h = header(h, load)
                count += 1
            dst.sendall(h + load)
    except OSError as e:
        log(f"orders: {e}")
    try: dst.shutdown(socket.SHUT_WR)
    except OSError: pass
port, to, mode, args = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4:]
l = socket.socket(); l.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1); l.bind(("127.0.0.1", port)); l.listen(1); print("relay ready", flush=True)
a, _ = l.accept(); b = socket.create_connection(("127.0.0.1", to))
for s in (a, b): s.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
t0 = time.time(); log = lambda m: print(f"  relay {time.time() - t0:.1f} s: {m}", flush=True)
f = threading.Thread(target=(lambda: orders(a, b, args, log)) if mode == "order" else (lambda: raw(a, b, 1, mode, args, log)))
g = threading.Thread(target=lambda: raw(b, a, 2, mode if mode != "order" else "pass", args, log))
f.start(); g.start(); f.join(); g.join()
