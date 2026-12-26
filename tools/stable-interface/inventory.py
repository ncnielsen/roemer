#!/usr/bin/env python3
"""List everything a user of Roemer can depend on, one line per item, sorted, so that two versions can be compared.

    python3 tools/stable-interface/inventory.py [--root DIR] [--out DIR] [--rust] [--jobs 2]
    diff DIR_A/rust.txt DIR_B/rust.txt
    python3 tools/stable-interface/inventory.py --check [--rust]     compare with the lists kept in recorded/
    python3 tools/stable-interface/inventory.py --record [--rust]    keep the present lists there

--check names every line that went or changed "breaking" and every other one "new", and ends with 1 if there is any. A
changed list is recorded with --record and committed together with its line in CHANGELOG.md.

Written into --out (default target/stable-interface):
  runfiles.txt    run files: every table's keys, every key read with its default, the registry's kinds and types
  program.txt     the program: commands, options, exit codes, environment variables
  formats.txt     checkpoint container and identity versions, sections, output attributes
  python.txt      the Python package: functions, classes, fields, exceptions (from the source, not imported)
  rust.txt        with --rust: public items of the published crates with their signatures (rustdoc's JSON)
  differences.txt what the lists say about themselves: keys the parser reads that the registry does not list, …
  summary.txt     the counts

The first four are read from the source text (no build). They find what is written in the usual forms (`check_keys(…)`,
`num(…)`, `k("name", Type, "…")`, `Section::f64(…)`, `Saved::values(…)`, `set_attr(…)`); a key read in another way is not seen, so a new
form of reading keys needs a line here. rust.txt needs cargo; rustdoc's JSON is an unstable output of the stable
compiler (RUSTC_BOOTSTRAP=1), so its format changes with the compiler: compare lists made with one compiler. It is made with
the compiler of recorded/compiler.txt; where another one is active, `rustup` provides it.
"""
import argparse
import ast
import collections
import json
import os
import re
import subprocess
import sys
from pathlib import Path

CRATES = [
    ("numerical-relativity", "solver", []),
    ("numerical-relativity-gpu", "gpu", []),
    ("roemer", "roemer", []),
    ("numerical-relativity-cluster", "cluster", []),
]
STR = r'"((?:[^"\\]|\\.)*)"'


def without_tests(text):
    """The source without what follows a top-level `#[cfg(test)] mod` (the repository keeps tests at the end)."""
    m = re.search(r"^#\[cfg\(test\)\]\s*\n(?:#\[[^\n]*\]\s*\n)*mod \w+ \{", text, re.M)
    return text[: m.start()] if m else text


def sources(root, *folders):
    for folder in folders:
        for p in sorted((root / folder).rglob("*.rs")):
            rel = p.relative_to(root).as_posix()
            if re.search(r"(^|/)(tests?|examples|target)(/|\.rs$)|_tests?(_\w+)?\.rs$|emag_diagnosis|refined_fluid/magnetised_star|_tests/|every_key", rel):
                continue
            yield rel, without_tests(p.read_text())


def list_after(text, start):
    """The balanced […] that starts at or after `start`."""
    i = text.index("[", start)
    depth = 0
    for j in range(i, len(text)):
        depth += {"[": 1, "]": -1}.get(text[j], 0)
        if depth == 0:
            return text[i : j + 1]
    return text[i:]


def run_files(root):
    """(lines, keys the parsers accept by table, keys the registry lists by constant)."""
    lines, parsed, listed, shared = set(), collections.defaultdict(set), {}, {}
    for _, text in sources(root, "solver/src"):
        shared.update(re.findall(r"const ([A-Z0-9_]+): &str = " + STR, text))
    for rel, text in sources(root, "solver/src"):
        reader = {"solver/src/spacetime/gh/runfile.rs": "gh", "solver/src/spacetime/sgb/runfile.rs": "sgb"}.get(rel, "main")
        const = {}
        named = [(m.start(), m[1], re.sub(r" ?\{\}", "", m[2]).replace("{name}", "puncture").replace("{SEC}", "fluid.atmosphere")) for m in re.finditer(r"(?:const|let) (\w+)(?:: &str)? = (?:format!\()?" + STR, text)]

        def name(a, at):
            """The table's name: a literal, or the nearest `const SEC` or `let sec = format!(…)` above position `at`."""
            a = a.strip().strip("&")
            if '"' in a:
                return a.strip('"')
            return next((v for p, n, v in reversed(named) if n == a and p < at), "{" + a + "}")

        for m in re.finditer(r"const (\w*KEYS): \[&str; \d+\] = ", text):
            const[m[1]] = re.findall(STR, list_after(text, m.end() - 1))
        for m in re.finditer(r"\bcheck_keys\(&?\w+, ([^,]+), &(\w+|\[)", text):
            keys = re.findall(STR, list_after(text, m.start(2))) if m[2] == "[" else const.get(m[2], [])
            t = name(m[1], m.start())
            for k in keys if isinstance(keys, list) else []:
                lines.add(f"key      {reader:4} [{t}] {k}")
                parsed[reader, t].add(k)
        for m in re.finditer(r"\b(num|int|text|boolean|vec3)\(\s*&?\w+, ([^,()]+), " + STR + r"(?:, ((?:[^()]|\([^()]*\))*))?\)", text):
            default = {"None": "required"}.get((m[4] or "").strip(), (m[4] or "").strip())
            default = re.sub(r"^Some\((.*)\)$", r"\1", default) or ("[0, 0, 0]" if m[1] == "vec3" else "?")
            lines.add(f"default  {reader:4} [{name(m[2], m.start())}] {m[3]}: {m[1]} = {default}")
        for m in re.finditer(r"const (\w+): &\[(?:[\w:]+::)?KeySpec\] = ", text):
            ks = re.findall(r"(?:\bk\(|KeySpec::new\(|KeySpec \{ name: )" + STR + r", (?:ty: )?(?:KeyType::)?(\w+)", list_after(text, m.end() - 1))
            listed[f"{rel}:{m[1]}"] = {k for k, _ in ks}
            for k, ty in ks:
                lines.add(f"registry {Path(rel).stem if Path(rel).stem != 'piece' else Path(rel).parent.name}.{m[1]} {k}: {ty}")
        for m in re.finditer(r"\b(InitialData|Observer|Section)Entry(?: \{\s*(?:kind|table): |::new\(\s*)(?:" + STR + r"|([\w:]+))\s*,", text):
            n = m[2] or shared.get((m[3] or "").split("::")[-1])
            if n:
                lines.add("piece    " + {"InitialData": "[initial_data] kind = {}", "Observer": "[[observe]] {}", "Section": "[{}]"}[m[1]].format(n))
        if rel.endswith("registry/builtin.rs"):
            lines |= {f"piece    [initial_data] kind = {k}" for k in re.findall(r"\bd\(\s*" + STR + ",", text)}
            lines |= {f"piece    [{k}]" for k in re.findall(r"\bs\(" + STR + ",", text)}
        if rel.endswith("run/runfile.rs"):
            block = list_after(text, text.index("=", text.index("pub const OBSERVER_KEYS")))
            for m in re.finditer(r"\(\s*" + STR + r",\s*&\[(.*?)\]\s*,?\s*\)", block, re.S):
                lines.add(f"piece    [[observe]] {m[1]}")
                for k, ty in re.findall(r"\(" + STR + r", (\w+)\)", m[2]):
                    lines.add(f"key      main [[observe]] {m[1]}.{k}: {ty}")
    return sorted(lines), parsed, listed


def program(root):
    lines = set()
    for rel, text in sources(root, "roemer/src", "cluster/src", "solver/src/cce", "solver/src", "gpu/src"):
        if rel in ("roemer/src/cli.rs", "cluster/src/lib.rs", "solver/src/cce/cli.rs"):
            for o in re.findall(r'(?<![\w])"(--[a-z][\w-]*)"', text):
                lines.add(f"option   {rel}: {o}")
            for c in re.findall(r'cmd == "([\w-]+)"', text) + re.findall(r'^        "([a-z]+)" => \{', text.split("match cmd.as_str()")[-1], re.M):
                if c in ("queued", "running"):  # a job's states, not commands
                    continue
                lines.add(f"command  {rel}: {c}")
            for c in re.findall(r'^        Some\("([a-z]+)"\)', text.split("pub fn main_with")[-1].split("\n    };")[0], re.M):
                lines.add(f"command  {rel}: {c}")
            for c in re.findall(r"ExitCode::(from\(\d+\)|SUCCESS|FAILURE)", text):
                lines.add(f"exit     {rel}: {c}")
        for v in re.findall(r'env::var(?:_os)?\("(\w+)"\)|option_env!\("(\w+)"\)', text):
            lines.add(f"env      {''.join(v)} ({rel})")
    b = root / "roemer/build.rs"
    if b.exists():
        for v in re.findall(r'env::var(?:_os)?\("(\w+)"\)', b.read_text()):
            lines.add(f"env      {v} (roemer/build.rs, when built)")
    return sorted(lines)


def formats(root):
    lines, const = set(), {}
    for _, text in sources(root, "solver/src"):
        const.update(re.findall(r"const ([A-Z0-9_]+): &str = " + STR, text))
    for rel, text in sources(root, "solver/src"):
        for m in re.finditer(r"Section::(f64|bytes)\((?:format!\()?" + STR + r"[^;]*?, (\d+), ", text):
            lines.add(f"section  {m[2]} {m[1]} v{m[3]}")
        # (the pieces of a system's state, solver/src/run/state.rs: numbers, or a note whose first payload says what it is)
        for m in re.finditer(r"(?:Saved::values\(|values_of!\()\s*(?:format!\()?" + STR, text):
            lines.add(f"section  {m[1]} f64 v1")
        for m in re.finditer(r"Saved::note\(\s*(?:" + STR + r"|([A-Z0-9_]+))", text):
            payload = re.search(r"Payload::(F64|Bytes)|\btext\(", text[m.end():])
            lines.add(f"section  {m[1] or const.get(m[2], m[2])} {'f64' if payload[1] == 'F64' else 'bytes'} v1")
        if rel.endswith("hydro/fluid_cells.rs"):
            for n in re.findall(r"^\s+Kept::\w+ => " + STR, text, re.M):
                lines.add(f"section  {n} f64 v1")
        for m in re.finditer(r"set_attr\((?:&format!\()?(?:" + STR + r"|([A-Z0-9_]+))", text):
            lines.add(f"attr     {m[1] or const.get(m[2], m[2])} ({rel})")
        if rel.endswith("run/checkpoint/mod.rs"):
            for n, v in re.findall(r"pub const (MAGIC|CONTAINER_VERSION|END): [^=]+= ([^;]+);", text):
                lines.add(f"checkpoint {n} = {v}")
        if rel.endswith("run/checkpoint/identity.rs"):
            lines.add("identity version " + re.search(r"pub const VERSION: i64 = (\d+)", text)[1])
            for k in re.findall(r't\.kv\(\s*"(\w+)"', text):
                lines.add(f"identity key {k}")
        if rel.endswith("run/runfile.rs"):
            lines.add("run-file format " + re.search(r"pub const FORMAT: i64 = (\d+)", text)[1])
    return sorted(lines)


def python(root):
    tree = ast.parse((root / "python/python/numerical_relativity/__init__.py").read_text())
    public, lines = set(), []
    for n in tree.body:
        if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "__all__":
            public = set(ast.literal_eval(n.value))
    sig = lambda f: f"({ast.unparse(f.args)}) -> {ast.unparse(f.returns) if f.returns else '?'}"
    for n in tree.body:
        if isinstance(n, ast.FunctionDef) and n.name in public:
            lines.append(f"def   {n.name}{sig(n)}")
        if isinstance(n, ast.ClassDef) and n.name in public:
            lines.append(f"class {n.name}({', '.join(map(ast.unparse, n.bases))})")
            for b in n.body:
                if isinstance(b, ast.AnnAssign):
                    lines.append(f"field {n.name}.{b.target.id}: {ast.unparse(b.annotation)}" + (" (has a default)" if b.value and "default" in ast.unparse(b.value) or isinstance(b.value, ast.Constant) else ""))
                if isinstance(b, ast.FunctionDef) and (not b.name.startswith("_") or b.name.startswith("__")):
                    lines.append(f"def   {n.name}.{b.name}{sig(b)}")
    return sorted(lines)


# --- Rust: rustdoc's JSON -------------------------------------------------------------------------------------------


class Doc:
    def __init__(self, data):
        self.index, self.paths, self.root = data["index"], data["paths"], str(data["root"])
        self.uses, self.walked = [], set()
        self.lines, self.stats, self.lib = set(), collections.Counter(), self.index[str(data["root"])]["name"]

    def ty(self, t):
        if t is None:
            return "_"
        if isinstance(t, str):
            return t
        (k, v), = t.items()
        if k == "resolved_path":
            return self.path(v)
        if k in ("primitive", "generic"):
            return v
        if k == "tuple":
            return "(" + ", ".join(map(self.ty, v)) + ")"
        if k == "slice":
            return f"[{self.ty(v)}]"
        if k == "array":
            return f"[{self.ty(v['type'])}; {v['len']}]"
        if k == "borrowed_ref":
            return "&" + ("mut " if v["is_mutable"] else "") + self.ty(v["type"])
        if k == "raw_pointer":
            return "*" + ("mut " if v["is_mutable"] else "const ") + self.ty(v["type"])
        if k == "impl_trait":
            return "impl " + self.bounds(v)
        if k == "dyn_trait":
            return "dyn " + " + ".join(self.path(x["trait"]) for x in v["traits"])
        if k == "function_pointer":
            return "fn" + self.sig(v["sig"], False)
        if k == "qualified_path":
            return f"<{self.ty(v['self_type'])}>::{v['name']}"
        return k

    def bounds(self, bs):
        return " + ".join(self.path(b["trait_bound"]["trait"]) for b in bs if "trait_bound" in b)

    def path(self, p):
        name, a = p.get("path") or p.get("name") or "?", p.get("args")
        name = name.split("::")[-1]
        if not a:
            return name
        if "parenthesized" in a:
            x = a["parenthesized"]
            return f"{name}({', '.join(map(self.ty, x['inputs']))})" + (f" -> {self.ty(x['output'])}" if x["output"] else "")
        x = a["angle_bracketed"]
        args = [self.ty(g["type"]) if "type" in g else str(g.get("const", {}).get("expr", "")) for g in x["args"] if isinstance(g, dict) and "lifetime" not in g]
        args += [f"{c['name']} = {self.ty(c['binding']['equality'].get('type'))}" for c in x.get("constraints", []) if "equality" in c["binding"]]
        return name + (f"<{', '.join(args)}>" if args else "")

    def sig(self, s, names=True):
        return "(" + ", ".join((f"{n}: " if names else "") + self.ty(t) for n, t in s["inputs"]) + ")" + (f" -> {self.ty(s['output'])}" if s["output"] else "")

    def add(self, line, item=None):
        exhaustive = item and any("non_exhaustive" in json.dumps(a) for a in item.get("attrs", []))
        deprecated = item and item.get("deprecation")
        self.lines.add(line + (" #[non_exhaustive]" if exhaustive else "") + (" #[deprecated]" if deprecated else ""))
        return exhaustive

    def assoc(self, where, impl_id, trait=False):
        for i in impl_id:
            it = self.index.get(str(i))
            if not it or not (trait or it["visibility"] == "public"):
                continue
            (k, v), = it["inner"].items()
            if k == "function":
                self.stats["method"] += 1
                self.add(f"fn     {where}::{it['name']}{self.sig(v['sig'])}" + ("" if not trait else " {default}" if v["has_body"] else " {required}"), it)
            elif k in ("assoc_const", "assoc_type"):
                self.add(f"{k:6} {where}::{it['name']}", it)

    def shown_by_use(self):
        """Items that a public `use` shows from a module that is not public itself, with their contents."""
        for i, at, name in self.uses:
            if i not in self.walked:
                self.index[str(i)]["name"] = name
                self.walk(i, at, frozenset())

    def walk(self, i, at, seen):
        it = self.index.get(str(i))
        if not it or (i, at) in seen:
            return
        seen = seen | {(i, at)}
        self.walked.add(i)
        (k, v), = it["inner"].items()
        name = f"{at}::{it['name']}" if at else it["name"]
        if k == "use":
            target = self.index.get(str(v["id"])) if v["id"] is not None else None
            if v["is_glob"]:
                self.add(f"use    {at}::* = {v['source']}")
                if target and "module" in target["inner"]:
                    for c in target["inner"]["module"]["items"]:
                        self.walk(c, at, seen)
            else:
                self.add(f"use    {at}::{v['name']} = {v['source']}")
                if target:
                    self.uses.append((v["id"], at, v["name"]))
            return
        if it["visibility"] not in ("public", "default"):
            return
        if k == "module":
            self.stats["module"] += 1
            self.add(f"mod    {name}", it)
            for c in v["items"]:
                self.walk(c, name, seen)
            return
        self.stats[k] += 1
        if k == "function":
            self.add(f"fn     {name}{self.sig(v['sig'])}", it)
            out = v["sig"]["output"]
            if out and self.ty(out).endswith(", String>") and self.ty(out).startswith("Result<"):
                self.stats["function returning Result<_, String>"] += 1
        elif k == "struct":
            ne = self.add(f"struct {name}", it)
            kind = v["kind"]
            fields = kind["plain"]["fields"] if isinstance(kind, dict) and "plain" in kind else [f for f in kind["tuple"] if f is not None] if isinstance(kind, dict) and "tuple" in kind else []
            hidden = isinstance(kind, dict) and kind.get("plain", {}).get("has_stripped_fields", False)
            shown = [self.index[str(f)] for f in fields if str(f) in self.index and self.index[str(f)]["visibility"] == "public"]
            if shown and not hidden and not ne and len(shown) == len(fields):
                self.stats["struct with every field public, not non_exhaustive"] += 1
                self.lines.add(f"open   struct {name} ({len(shown)} fields)")
            for f in shown:
                self.add(f"field  {name}.{f['name']}: {self.ty(f['inner']['struct_field'])}", f)
        elif k == "enum":
            if not self.add(f"enum   {name}", it):
                self.stats["enum, not non_exhaustive"] += 1
                self.lines.add(f"open   enum {name}")
            for x in v["variants"]:
                w = self.index[str(x)]
                body = w["inner"]["variant"]["kind"]
                inner = ""
                if isinstance(body, dict):
                    ids = body["tuple"] if "tuple" in body else body["struct"]["fields"]
                    parts = [self.index[str(f)] for f in ids if f is not None]
                    inner = "(" + ", ".join(("" if "tuple" in body else p["name"] + ": ") + self.ty(p["inner"]["struct_field"]) for p in parts) + ")"
                self.add(f"variant {name}::{w['name']}{inner}", w)
        elif k == "trait":
            self.add(f"trait  {name}: {self.bounds(v['bounds'])}", it)
            self.assoc(name, v["items"], trait=True)
        elif k in ("constant", "static", "type_alias"):
            self.add(f"{'const' if k == 'constant' else 'type' if k == 'type_alias' else k:6} {name}: {self.ty(v['type'])}", it)
        if k in ("struct", "enum"):
            for b in v["impls"]:
                im = self.index.get(str(b))
                im = im and im["inner"].get("impl")
                if im and not im["trait"]:
                    self.assoc(name, im["items"])
                elif im and im["trait"] and not im["is_synthetic"] and not im["blanket_impl"]:
                    t = im["trait"]["path"].split("::")[-1]
                    if t in ("Copy", "Clone", "Default", "PartialEq", "Eq", "Debug", "Display", "Error", "From", "Drop") or str(im["trait"]["id"]) in self.index:
                        self.add(f"impl   {self.path(im['trait'])} for {name}")

    def foreign(self):
        """Types of other crates in this crate's signatures and fields (their version is part of this crate's promise)."""
        out = collections.Counter()

        def look(x):
            if isinstance(x, dict):
                if "resolved_path" in x:
                    p = self.paths.get(str(x["resolved_path"]["id"]))
                    if p and p["crate_id"] != 0:
                        out["::".join(p["path"])] += 1
                for v in x.values():
                    look(v)
            elif isinstance(x, list):
                for v in x:
                    look(v)

        for it in self.index.values():
            if it["crate_id"] != 0 or it["visibility"] not in ("public", "default"):
                continue
            (k, v), = it["inner"].items()
            if k in ("function", "struct_field", "constant", "type_alias"):
                look(v)
        return {p: n for p, n in out.items() if p.split("::")[0] not in ("core", "alloc", "std")}


def rust(root, jobs):
    env = dict(os.environ, RUSTC_BOOTSTRAP="1", **compiler_env(root))
    target = Path(env.get("CARGO_TARGET_DIR", root / "target"))
    lines, summary = [], []
    for crate, folder, features in CRATES:
        if not (root / folder / "Cargo.toml").exists() or f'name = "{crate}"' not in (root / folder / "Cargo.toml").read_text():
            continue
        cmd = ["cargo", "rustdoc", "-q", "-j", str(jobs), "--lib", "-p", crate, *features, "--", "-Z", "unstable-options", "--output-format", "json", "--cap-lints", "allow"]
        subprocess.run(cmd, cwd=root, env=env, check=True)
        doc = Doc(json.loads((target / "doc" / (crate.replace("-", "_") + ".json")).read_text()))
        doc.walk(int(doc.root), "", frozenset())
        doc.shown_by_use()
        lines += [f"{crate}: {x}" for x in sorted(doc.lines)]
        lines += [f"{crate}: foreign {p}" for p in sorted(doc.foreign())]
        summary.append(f"{crate}: {len(doc.lines)} lines; " + ", ".join(f"{k} {n}" for k, n in sorted(doc.stats.items())))
    return lines, summary


RECORDED = Path("tools/stable-interface/recorded")


def compiler_env(root):
    """The environment that selects the recorded compiler, if another one is active."""
    kept = root / RECORDED / "compiler.txt"
    want = kept.read_text().strip() if kept.exists() else None
    have = subprocess.run(["rustc", "--version"], capture_output=True, text=True, check=True).stdout.split()[1]
    return {"RUSTUP_TOOLCHAIN": want} if want and want != have else {}


def changes(old, new):
    """What makes `new` differ from `old`: (breaking, new). A line that went is breaking; so is a new line that asks more of its user."""
    gone, more = collections.Counter(old) - collections.Counter(new), collections.Counter(new) - collections.Counter(old)
    asks = [x for x in more if x.endswith("{required}") or x.startswith("default ") and x.endswith("= required")]
    breaking = ["- " + x for x in gone] + ["+ " + x for x in asks]
    return sorted(breaking, key=lambda x: x[2:]), ["+ " + x for x in sorted(more) if x not in asks]


def guide_paths(root):
    """The library paths in the guide's Rust examples: {path: chapter}."""
    out = {}

    def each(prefix, tree):
        """The paths of a `use` tree: a::{b, c::d}."""
        m = re.match(r"(.*?)\{(.*)\}$", tree, re.S)
        if not m:
            yield prefix + tree.split(" as ")[0].strip()
            return
        depth, start = 0, 0
        for i, c in enumerate(m[2] + ","):
            depth += {"{": 1, "}": -1}.get(c, 0)
            if c == "," and depth == 0:
                if m[2][start:i].strip():
                    yield from each(prefix + m[1].strip(), m[2][start:i].strip())
                start = i + 1

    for chapter in sorted((root / "docs/guide/src").glob("*.md")):
        for block in re.findall(r"^```rust.*?\n(.*?)^```", chapter.read_text(), re.S | re.M):
            block = re.sub(r"^# ", "", block, flags=re.M)
            block = re.sub(r"//.*", "", block)
            uses = re.findall(r"^\s*use ([\w:]+(?:\{.*?\})?(?:\*)?);", block, re.S | re.M)
            for u in uses + re.findall(r"\b((?:numerical_relativity|numerical_relativity_gpu|roemer)::[\w:]+)", block):
                for path in each("", u):
                    if path.split("::")[0] in ("numerical_relativity", "numerical_relativity_gpu", "roemer"):
                        out.setdefault(path, chapter.name)
    return out


def not_promised(root, rust):
    """The guide's paths that the list of public Rust items does not hold."""
    items = set()
    for x in rust:
        word, _, rest = x.split(": ", 1)[1].partition(" ")
        rest = rest.strip()
        if word == "use" and " = " in rest:
            items.add(rest.split(" = ")[0])
        elif word not in ("impl", "open", "foreign"):
            items.add(re.match(r"\w+(?:::\w+)*", rest)[0])

    def known(path):
        path = re.sub(r"::(\*|self)?$", "", path)
        return path in items or path.startswith("roemer::") and "numerical_relativity::" + path[8:] in items

    return {p: c for p, c in guide_paths(root).items() if not known(p)}


def check(root, lists):
    """Compare with the recorded lists; the number of differences."""
    total = 0
    recorded = lists.get("rust") or (root / RECORDED / "rust.txt").read_text().splitlines()
    for path, chapter in not_promised(root, recorded).items():
        total += 1
        print(f"guide: {chapter} uses {path}, which the list of public Rust items does not hold")
    for k, new in lists.items():
        kept = root / RECORDED / f"{k}.txt"
        breaking, more = changes(kept.read_text().splitlines(), new)
        total += len(breaking) + len(more)
        for word, found in (("breaking", breaking), ("new", more)):
            for x in found:
                print(f"{k}: {word}: {x}")
    if total:
        print(f"\n{total} differences from {RECORDED}. If they are meant: name them in CHANGELOG.md (those called breaking under Breaking), then")
        print("    python3 tools/stable-interface/inventory.py --record" + (" --rust" if "rust" in lists else ""))
    return total


def main():
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    a.add_argument("--out", type=Path)
    a.add_argument("--rust", action="store_true", help="also the public Rust items (needs cargo)")
    a.add_argument("--check", action="store_true", help="compare with the recorded lists; 1 if they differ")
    a.add_argument("--record", action="store_true", help="keep the present lists")
    a.add_argument("--jobs", type=int, default=2)
    a = a.parse_args()
    root = a.root.resolve()
    out = a.out or root / "target/stable-interface"
    runs, parsed, listed = run_files(root)
    lists = {"runfiles": runs, "program": program(root), "formats": formats(root), "python": python(root)}
    summary = [f"{k}: {len(v)} lines" for k, v in lists.items()]
    if a.rust:
        lists["rust"], s = rust(root, a.jobs)
        summary += s
    if a.record:
        (root / RECORDED).mkdir(exist_ok=True)
        for k, v in lists.items():
            (root / RECORDED / f"{k}.txt").write_text("\n".join(v) + "\n")
        if a.rust and not (root / RECORDED / "compiler.txt").exists():
            (root / RECORDED / "compiler.txt").write_text(subprocess.run(["rustc", "--version"], capture_output=True, text=True, check=True).stdout.split()[1] + "\n")
        print(f"recorded: {', '.join(lists)}")
        return 0
    if a.check:
        found = check(root, lists)
        if not found:
            print(f"as recorded: {', '.join(f'{k} ({len(v)} lines)' for k, v in lists.items())}")
        return 1 if found else 0
    differences = []
    builtin = "solver/src/run/registry/builtin.rs:"
    for table, const in (("grid", "GRID"), ("gauge", "GAUGE"), ("evolution", "EVOLUTION"), ("device", "DEVICE"), ("checkpoint", "CHECKPOINT"), ("fluid", "FLUID")):
        accepted, known = parsed["main", table], listed.get(builtin + const, set())
        for k in sorted(accepted - known):
            differences.append(f"[{table}] {k}: read by the parser, not listed by the registry (`roemer extensions`, suggestions)")
        for k in sorted(known - accepted):
            differences.append(f"[{table}] {k}: listed by the registry, refused by the parser")
    lists["differences"], lists["summary"] = differences, summary
    out.mkdir(parents=True, exist_ok=True)
    for k, v in lists.items():
        (out / f"{k}.txt").write_text("\n".join(v) + "\n")
    print("\n".join(summary + differences))
    print(f"written to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
