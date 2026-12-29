"""Tests of compare_card_programs.py without building anything: `python -m pytest benchmarks/tools/test_compare_card_programs.py`."""
import subprocess

import pytest

import compare_card_programs as c

DEVICE = """mod cuda {
    const KNOWN: i32 = 1;
    // compute_: the text alone
    const KNOWN_ARCHS: [i32; 2] = [90, 89];
    pub fn compile(src: &str) -> Result<(), String> {
        let opts = CompileOptions { fmad: Some(false) }; // no fused multiply-add
        Ok(())
    }
}
mod hip {
    pub fn options() -> Vec<String> { vec!["-O3".into()] }
    pub fn compile(src: &str) {}
}
"""


@pytest.fixture
def tree(tmp_path):
    src = tmp_path / "gpu/src"
    src.mkdir(parents=True)
    (src / "device.rs").write_text(DEVICE)
    (src / "hip.rs").write_text("pub fn build(src: &str) { compile(src) }\n")
    (tmp_path / "Cargo.lock").write_text('[[package]]\nname = "cudarc"\nversion = "0.19.10"\nsource = "x"\n')
    return tmp_path


def test_settings(tree):
    s = c.settings(tree)
    assert "[90, 89];" in s["nvidia"] and "fmad: Some(false)" in s["nvidia"] and 'version = "0.19.10"' in s["nvidia"]
    assert "-O3" in s["amd"] and "fn build" in s["amd"] and "fmad" not in s["amd"]
    # a comment is no setting, an option is
    device = tree / "gpu/src/device.rs"
    device.write_text(DEVICE.replace("no fused multiply-add", "other words"))
    assert c.settings(tree) == s
    device.write_text(DEVICE.replace("Some(false)", "Some(true)"))
    assert c.settings(tree)["nvidia"] != s["nvidia"] and c.settings(tree)["amd"] == s["amd"]


def test_settings_that_are_not_found_are_an_error(tree):
    (tree / "gpu/src/device.rs").write_text(DEVICE.replace("KNOWN_ARCHS", "ARCHS"))
    with pytest.raises(c.CannotCompare, match="KNOWN_ARCHS"):
        c.settings(tree)
    (tree / "gpu/src/device.rs").write_text(DEVICE)
    (tree / "gpu/src/other.rs").write_text("compile_ptx_with_opts(src, opts)")
    with pytest.raises(c.CannotCompare, match="other.rs"):
        c.settings(tree)


def test_same_changed_new_and_gone(tmp_path, capsys):
    before = {"nvidia": ("s", {"a": "1\n", "b": "2\n", "gone": "3\n"}), "amd": ("s", {"a": "1\n"})}
    after = {"nvidia": ("s", {"a": "1\n", "b": "2\n4\n", "new": "3\n"}), "amd": ("s", {"a": "1\n"})}
    assert not c.report(before, after, tmp_path)
    said = capsys.readouterr().out
    assert "nvidia: 1 programs the same, 1 changed, 1 new, 1 gone; compiler settings the same" in said
    assert "changed  b  (+1 −0 lines)" in said and "new      new" in said and "gone     gone" in said
    assert "+4" in (tmp_path / "diff/nvidia/b.diff").read_text()


def test_equal_programs_with_other_settings_are_not_the_same(tmp_path, capsys):
    p = {"a": "1\n"}
    assert c.report({"nvidia": ("s", p), "amd": ("s", p)}, {"nvidia": ("s", p), "amd": ("s", p)}, tmp_path / "1")
    assert not c.report({"nvidia": ("s", p), "amd": ("s", p)}, {"nvidia": ("s", p), "amd": ("t", p)}, tmp_path / "2")
    assert "CHANGED" in capsys.readouterr().out


def cargo(monkeypatch, tmp_path, said, code=0, files=()):
    """A cargo that says `said`, writes `files` and ends with `code`."""
    def run(command, env, stdout, **_):
        for name, text in files:
            (tmp_path / "out/amd" / name).write_text(text)
        stdout.write(said)
        stdout.flush()
        return subprocess.CompletedProcess(command, code)
    monkeypatch.setattr(c.subprocess, "run", run)
    return lambda: c.programs(tmp_path, "abc", "amd", tmp_path / "out/amd", tmp_path / "target", 1)


OK = f"test x::write_card_programs ... ok\ntest x::{c.COMPLETE} ... ok\n"


@pytest.mark.parametrize("said, code, files, message", [
    (OK, 0, [], "empty"),
    (OK, 0, [("a.cu", " \n")], "empty"),
    ("running 0 tests\n", 0, [("a.cu", "x")], "did not run"),
    ("error[E0433]: no `stages` in the crate\n", 101, [], "no `stages` in the crate"),
])
def test_no_list_is_never_called_the_same(monkeypatch, tmp_path, said, code, files, message):
    with pytest.raises(c.CannotCompare, match=message):
        cargo(monkeypatch, tmp_path, said, code, files)()


def test_a_list(monkeypatch, tmp_path):
    assert cargo(monkeypatch, tmp_path, OK, 0, [("a.cu", "x")])() == {"a": "x"}
