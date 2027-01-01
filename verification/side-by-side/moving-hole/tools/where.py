"""Where and when the moving hole first departs (PLAN.md, section 9): where.py FOLDER, with where_{rest,v1}_{coarse,fine}.h5."""
import sys
import h5py

SHELLS = "abcdef"


def read(path, shell):
    with h5py.File(path, "r") as f:
        g = f["err_" + shell]
        return [round(t, 6) for t in g["t"][:]], list(g["metric_error"][:])


def departures(folder, grid, load=read):
    """For each shell (its departure or None) and the ratios by time."""
    out, ratios = {}, {}
    for s in SHELLS:
        (t, rest), (tm, move) = (load(f"{folder}/where_{k}_{grid}.h5", s) for k in ("rest", "v1"))
        rest = dict(zip(t, rest))
        r = {x: m / rest[x] for x, m in zip(tm, move) if x > 0 and rest.get(x, 0) > 0}
        ratios[s] = r
        late = [x for x in r if r[x] < 3]
        ok = [x for x in r if not late or x > max(late)]
        out[s] = min(ok) if ok else None
    return out, ratios


def word(folder, load=read):
    votes = []
    for grid in ("coarse", "fine"):
        dep, ratios = departures(folder, grid, load)
        print(grid, "departures:", dep)
        for s in SHELLS:
            print("  ", s, " ".join(f"{x:g}:{v:.3g}" for x, v in sorted(ratios[s].items())))
        times = [t for t in dep.values() if t is not None]
        if not times:
            votes.append(None)
            continue
        first = [s for s in SHELLS if dep[s] == min(times)]
        votes.append(max(first, key=lambda s: ratios[s][min(times)]))
    if votes[0] is None or votes[0] != votes[1]:
        return "not decided"
    return "from the cut-out" if votes[0] == "a" else f"from elsewhere (shell {votes[0]})"


if __name__ == "__main__":
    print(word(sys.argv[1]))
