"""List the polylines of a vector figure (EPS): eps -> pdf (ghostscript) -> svg (pdftocairo) -> points in page units."""
import re, subprocess, sys, os, numpy as np
def paths(eps, tmp):
    b = os.path.join(tmp, os.path.basename(eps)[:-4])
    if not os.path.exists(b + ".svg"):
        subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-dEPSCrop", "-sDEVICE=pdfwrite", "-dCompressPages=false", f"-sOutputFile={b}.pdf", eps], check=True)
        subprocess.run(["pdftocairo", "-svg", b + ".pdf", b + ".svg"], check=True)
    s = open(b + ".svg").read()
    s = re.sub(r"(?s)<defs>.*?</defs>", "", s)
    out = []
    for m in re.finditer(r"<path([^>]*)/>", s):
        a = dict(re.findall(r'([\w-]+)="([^"]*)"', m.group(1)))
        T = [1, 0, 0, 1, 0, 0]
        if "transform" in a: T = [float(x) for x in re.findall(r"[-\d.eE]+", a["transform"])]
        for sub in re.split(r"(?=M)", a.get("d", "")):
            n = [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e-?\d+)?", sub)]
            if len(n) < 4: continue
            p = np.array(n).reshape(-1, 2)
            q = np.c_[T[0]*p[:, 0] + T[2]*p[:, 1] + T[4], T[1]*p[:, 0] + T[3]*p[:, 1] + T[5]]
            out.append((q, a.get("stroke", "") , a.get("stroke-dasharray", ""), a.get("fill", ""), "C" in sub))
    return out
if __name__ == "__main__":
    for i, (q, c, d, f, cu) in enumerate(paths(sys.argv[1], sys.argv[2])):
        if len(q) >= int(sys.argv[3] if len(sys.argv) > 3 else 2):
            print(i, len(q), c[:28], "dash" if d and d != "none" else "", "C" if cu else "", f[:12], "x %.2f..%.2f y %.2f..%.2f" % (q[:, 0].min(), q[:, 0].max(), q[:, 1].min(), q[:, 1].max()), "first %.2f,%.2f" % tuple(q[0]))
