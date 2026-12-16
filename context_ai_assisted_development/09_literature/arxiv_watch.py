#!/usr/bin/env python3
"""Weekly literature watch: new arXiv papers relevant to the package, as a Markdown digest.

    python3 arxiv_watch.py [DAYS]        (default 7; writes digest_YYYY-MM-DD.md next to this file)

Fetches every paper submitted in the window to gr-qc, astro-ph.HE, astro-ph.CO and physics.comp-ph (paged, with
retries on 429/503), keeps those whose title or abstract
matches numerical-relativity keywords, ranks them by how many topic keywords they hit, skips papers listed
in an earlier digest (seen.txt), and writes title, authors, link, matched topics and the first sentences
of the abstract. Triage (adopt / watch / skip) is done afterwards, see README.md.
"""
import datetime as dt
import pathlib
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

HERE = pathlib.Path(__file__).resolve().parent
ATOM = "{http://www.w3.org/2005/Atom}"
# a paper must hit one of these to be considered at all (broad on purpose: the 12 Dec run missed papers on
# neutron stars, collapse and neutrinos because this list held only method words; ranking sorts them afterwards)
CORE = ["numerical relativity", "numerical-relativity", "3+1", "bssn", "z4c", "ccz4", "generalized harmonic",
        "moving puncture", "puncture", "apparent horizon", "binary black hole", "binary neutron star",
        "gravitational waveform", "cauchy-characteristic", "grmhd", "general-relativistic magnetohydrodynamic",
        "boson star", "mesh refinement", "discontinuous galerkin", "spectral method", "gpu", "exascale",
        "neutron star", "black hole", "gravitational wave", "collapse", "neutrino", "perfect fluid", "equation of state",
        "simulation", "accretion", "torus", "merger", "kilonova", "critical phenomena", "scalar field", "cosmolog"]
# topics, for ranking and for the digest
TOPICS = {
    "formulations": ["bssn", "z4c", "ccz4", "generalized harmonic", "constraint damping", "hyperbolic", "gauge"],
    "black holes": ["binary black hole", "puncture", "apparent horizon", "excision", "merger", "ringdown", "quasinormal"],
    "waveforms": ["waveform", "psi4", "cauchy-characteristic", "extrapolation", "memory", "surrogate"],
    "neutron stars": ["neutron star", "tov", "equation of state", "hydrodynamics", "grmhd", "neutrino", "kilonova", "ejecta"],
    "numerics": ["mesh refinement", "amr", "discontinuous galerkin", "finite volume", "finite difference", "spectral",
                 "reconstruction", "riemann solver", "time integration", "boundary condition"],
    "computing": ["gpu", "cuda", "hip", "exascale", "performance", "scaling", "task-based", "reproducib"],
    "fields and cosmology": ["boson star", "scalar field", "proca", "superradiance", "cosmolog", "inflation", "modified gravity",
                             "gauss-bonnet", "dark matter"],
    "initial data": ["initial data", "elliptic", "conformal thin sandwich", "xcts", "bowen-york"],
}
CATEGORIES = ["gr-qc", "astro-ph.HE", "physics.comp-ph", "astro-ph.CO"]


API = "https://export.arxiv.org/api/query"
PAGE = 200


def get(params, tries=7):
    """One API call, retried with backoff on 429/503/timeouts (arXiv asks for at most one call every 3 s; the
    14 Dec run failed on a single 429)."""
    url = API + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "arxiv-watch/1.1 (literature digest)"})
    wait = 10
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                return ET.fromstring(r.read())
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or attempt == tries - 1:
                raise
            wait = max(wait, int(e.headers.get("Retry-After") or 0))
        except (urllib.error.URLError, TimeoutError):
            if attempt == tries - 1:
                raise
        print(f"arXiv busy, retrying in {wait} s ({attempt + 1}/{tries})", file=sys.stderr)
        time.sleep(wait)
        wait = min(wait * 2, 900)


def fetch(days):
    """Every paper submitted in the window, per category, page by page (no keyword pre-filter at the API, so
    nothing is cut off; the filter is applied here)."""
    until = dt.datetime.now(dt.timezone.utc)
    since = until - dt.timedelta(days=days)
    window = f"[{since:%Y%m%d%H%M} TO {until:%Y%m%d%H%M}]"
    out, ids = [], set()
    for cat in CATEGORIES:
        start = 0
        while True:
            root = get({"search_query": f"cat:{cat} AND submittedDate:{window}", "sortBy": "submittedDate",
                        "sortOrder": "descending", "start": start, "max_results": PAGE})
            entries = root.findall(f"{ATOM}entry")
            for e in entries:
                arxiv_id = e.findtext(f"{ATOM}id").rsplit("/", 1)[-1]
                if arxiv_id in ids:
                    continue
                ids.add(arxiv_id)
                published = dt.datetime.fromisoformat(e.findtext(f"{ATOM}published").replace("Z", "+00:00"))
                title = " ".join(e.findtext(f"{ATOM}title").split())
                abstract = " ".join(e.findtext(f"{ATOM}summary").split())
                authors = [a.findtext(f"{ATOM}name") for a in e.findall(f"{ATOM}author")]
                out.append((arxiv_id, title, authors, abstract, published.date()))
            time.sleep(3)
            if len(entries) < PAGE:
                break
            start += PAGE
    return out


def main():
    days = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    seen_file = HERE / "seen.txt"
    seen = set(seen_file.read_text().split()) if seen_file.exists() else set()
    papers = fetch(days)
    rows = []
    for arxiv_id, title, authors, abstract, date in papers:
        base = arxiv_id.split("v")[0]
        if base in seen:
            continue
        text = (title + " " + abstract).lower()
        if not any(k in text for k in CORE):
            continue
        topics = [t for t, ks in TOPICS.items() if any(k in text for k in ks)]
        hits = sum(sum(k in text for k in ks) for ks in TOPICS.values())
        rows.append((hits, base, title, authors, abstract, date, topics))
    rows.sort(key=lambda r: -r[0])
    today = dt.date.today().isoformat()
    lines = [f"# Literature digest {today} (last {days} days, {len(rows)} papers)", "",
             "Triage each: **adopt** (propose a roadmap item), **watch**, or **skip**; see README.md.", ""]
    TOP = 50   # the best-ranked in full; the rest (the broad filter lets many in) as one line each
    for hits, base, title, authors, abstract, date, topics in rows[:TOP]:
        who = ", ".join(authors[:3]) + (" et al." if len(authors) > 3 else "")
        first = ". ".join(abstract.split(". ")[:2]).rstrip(".") + "."
        lines += [f"## [{title}](https://arxiv.org/abs/{base})", f"{who} — {date} — topics: {', '.join(topics) or '—'}", "", first, ""]
    if rows[TOP:]:
        lines += ["## Lower ranked (titles only)", ""]
        lines += [f"- [{title}](https://arxiv.org/abs/{base}) — {', '.join(topics) or '—'}" for _, base, title, _, _, _, topics in rows[TOP:]]
    (HERE / f"digest_{today}.md").write_text("\n".join(lines))
    with seen_file.open("a") as f:
        for r in rows:
            f.write(r[1] + "\n")
    print(f"digest_{today}.md: {len(rows)} papers")


if __name__ == "__main__":
    main()
