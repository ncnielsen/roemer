# distance of a coordinate times the key's factor from a rounding tie (x.5), over many grid layouts: 0 = a tie, which the last bit decides
import math
sp = sorted(set([i / 8 for i in range(4, 257)] + [i / 10 for i in range(5, 321)] + [i / 100 for i in range(50, 400)] + [i / 3 for i in range(2, 73)] + [i / 7 for i in range(4, 100)]))
for name, f in (("10^6 (now)", 1e6), ("2^20", 2.0 ** 20)):
    ties = lay = 0; near = 1.0
    for s in sp:
        for l in range(1, 13):
            h = s / 2 ** (l - 1); lay += 1
            d = min(abs((abs(k * 0.5 * h) * f) % 1.0 - 0.5) for k in range(0, 113))
            near = min(near, d); ties += d < 1e-6
    print(f"key factor {name}: {ties} of {lay} layouts ({len(sp)} coarsest spacings, 1 to 12 levels) have a coordinate on a tie; smallest distance {near:.2e}")
