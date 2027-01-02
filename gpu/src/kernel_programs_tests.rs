//! Every kernel program the crate builds, compiled for AMD cards without one (`--features hip`): hipRTC compiles for
//! a named architecture on any computer that has AMD's run-time compiler. A change to a kernel that only AMD's
//! compiler refuses, or that would run wrongly there without a message, shows here and not first on a card:
//!
//! `cargo test --release -p roemer-gpu --features hip kernel_programs -- --nocapture`
//!
//! The compiler needs no installation: `gpu/amd/README.md` says how to unpack it into a folder. Without it the test says so
//! and passes (`NR_REQUIRE_HIPRTC=1` makes that an error). `NR_HIP_ARCHS` names the architectures (default gfx1201, RDNA 4);
//! `NR_DUMP_KERNELS=<folder>` keeps each program's source and compiled code there.
//!
//! In the compiled code of every kernel it checks: rounding to nearest, denormals of double precision kept, a stack of known
//! size, and no function left separate (one gave wrong values on a card without an error, see `device::options`).

use crate::GpuMatter;
use roemer_core::hydro::fluid_cells::Coupling;
use roemer_core::spacetime::cosmology::fluid::Radiation;
use roemer_core::spacetime::gh::GhParams;
use roemer_core::fields::complex_scalar::{ComplexScalarField, Potential};
use roemer_core::fields::proca::ProcaField;
use roemer_core::fields::superradiance::ProcaKernel;
use roemer_core::spacetime::matter::Matter;
use roemer_core::spacetime::z4c::{Formulation, Z4cParams, Z4C_FIELDS};
use roemer_core::spacetime::matter::{MaxwellCleaning, ScalarField};

/// Every program: its name and source, as the crate hands it to the compiler.
fn programs() -> Vec<(String, String)> {
    let mut p: Vec<(String, String)> = Vec::new();
    let mut add = |name: &str, src: String| p.push((name.to_string(), src));
    let with = crate::matter_source;
    add("wave", crate::WAVE_SRC.to_string());
    add("z4c_maxwell", crate::default_z4c_source());
    add("z4c_scalar", with(&ScalarField));
    add("z4c_cleaning", with(&MaxwellCleaning::new(0.1)));
    add("z4c_proca", with(&ProcaField::new(0.4, 1.0)));
    for (name, q) in [("mini", Potential::Mini), ("self_interacting", Potential::SelfInteracting { lambda: 100.0 }), ("solitonic", Potential::Solitonic { sigma0: 0.2 })] {
        add(&format!("z4c_complex_scalar_{name}"), with(&ComplexScalarField { potential: q }));
    }
    add("z4c_star", crate::star_z4c_source());
    add("z4c_radiation", with(&Radiation));
    let blocks = |z4c: String| crate::multi::blocks_source(&z4c);
    add("blocks_maxwell", blocks(crate::default_z4c_source()));
    add("blocks_scalar", blocks(with(&ScalarField)));
    add("blocks_cleaning", blocks(with(&MaxwellCleaning::new(0.1))));
    add("blocks_proca", blocks(with(&ProcaField::new(0.4, 1.0))));
    add("blocks_complex_scalar", blocks(with(&ComplexScalarField { potential: Potential::Solitonic { sigma0: 0.2 } })));
    add("blocks_periodic", blocks(crate::multi::periodic::kernels_source()));
    add("blocks_star", blocks(crate::multi::star::z4c_source()));
    for (name, field, neutrinos) in [("", false, false), ("_mhd", true, false), ("_neutrinos", false, true), ("_mhd_neutrinos", true, true)] {
        for (order, coupling) in [("", Coupling::Mean), ("_fourth", Coupling::FourthOrder)] {
            add(&format!("blocks_star_fluid{name}{order}"), crate::multi::star::fluid_program(field, neutrinos, coupling));
        }
    }
    add("linear", crate::linear_source(false));
    add("linear_slab", crate::linear_source(true));
    add("weyl", crate::weyl::program(false));
    add("weyl_slab", crate::weyl::program(true));
    add("gh", crate::gh::GH_SRC.to_string());
    add("gh_sixth", crate::gh::GH_SIXTH_SRC.to_string());
    let gauge = GhParams { gamma0: 1.0, ..GhParams::default() };
    for (name, p) in [("harmonic", gauge), ("shift", GhParams { mu_s: 0.3, ..gauge }), ("logarithm", GhParams { mu_l: 0.3, mu_s: 0.3, ..gauge })] {
        add(&format!("gh_printed_{name}"), crate::gh::printed_source(&p));
    }
    add("sgb", crate::sgb::SGB_SRC.to_string());
    add("superradiance", crate::superradiance::source_text(&ProcaKernel(ProcaField::new(0.4, 1.0))));
    add("refine", crate::refine::REFINE_SRC.to_string());
    add("poisson", crate::poisson::POISSON_SRC.to_string());
    add("cosmology", crate::cosmology::cosmology_source());
    add("fluid", crate::fluid::kernel_source());
    for (name, field, coupling) in [("", false, Coupling::Mean), ("_mhd", true, Coupling::Mean), ("_fourth", false, Coupling::FourthOrder), ("_mhd_fourth", true, Coupling::FourthOrder)] {
        add(&format!("fluid_tree{name}"), crate::fluid_tree::tree_source(field, coupling));
    }
    add("eos_eval", crate::eos::tests::eval_program());
    add("eos_eval_y", crate::eos::tests::convergence::eval_y_program());
    add("leakage_eval", crate::leakage::tests::eval_program());
    add("m1_eval", crate::m1::tests::eval_program());
    // the kernels with the rates, each a program of its own: here with default options, and of one of them with other formulations too
    let mut stage = |from: &str, z4c: &str, kernel: &str, p: Z4cParams, nm: usize| {
        add(&format!("{kernel}_{from}"), crate::stages::program(z4c, kernel, &p, 0.1, Z4C_FIELDS + nm));
    };
    let (maxwell, usual) = (crate::default_z4c_source(), Z4cParams::default());
    for kernel in ["z4c_rhs_interior", "z4c_rk4_interior", "z4c_lsrk_stage", "z4c_lsrk_stage_slab"] {
        stage("vacuum", &maxwell, kernel, usual, 0);
    }
    for (name, f) in [("bssn", Formulation::Bssn), ("ccz4", Formulation::Ccz4), ("z4cc", Formulation::Z4cc)] {
        stage(name, &maxwell, "z4c_rk4_interior", usual.with_formulation(f), 0);
    }
    stage("maxwell", &maxwell, "z4c_rk4_interior", usual, 6);
    let mut with_matter = |from: &str, m: &dyn GpuMatter| stage(from, &with(m), "z4c_rk4_interior", usual, m.field_names().len());
    with_matter("cleaning", &MaxwellCleaning::new(0.1));
    with_matter("complex_scalar", &ComplexScalarField { potential: Potential::Solitonic { sigma0: 0.2 } });
    with_matter("scalar", &ScalarField);
    with_matter("proca", &ProcaField::new(0.4, 1.0));
    stage("vacuum", &blocks(maxwell.clone()), "z4c_rk4_block", usual, 0);
    stage("radiation", &blocks(crate::multi::periodic::kernels_source()), "cosmo_block_stage", usual, Radiation.field_names().len());
    stage("star", &crate::star_z4c_source(), "z4c_rhs_interior", usual, 0);
    for kernel in ["star_block_stage", "z4c_rk4_block"] {
        stage("star", &blocks(crate::multi::star::z4c_source()), kernel, usual, 0);
    }
    for name in crate::stages::NAMES {
        assert!(p.iter().any(|(n, _)| n.starts_with(name)), "{name} is in no program of this test");
    }
    p
}

/// The names of the kernels in a source, without the parts an `#ifndef NAME` or `#ifdef NAME` leaves out; `all`: with the parts that need a
/// definition which is not there.
fn kernels(src: &str, all: bool) -> Vec<String> {
    let (mut names, mut defined, mut kept) = (Vec::new(), std::collections::HashSet::new(), Vec::new());
    for line in src.lines() {
        let mut words = line.split_whitespace();
        let (first, name) = (words.next().unwrap_or(""), words.next().unwrap_or(""));
        match first {
            "#define" => drop(defined.insert(name)),
            "#ifndef" => kept.push(!defined.contains(name)),
            "#ifdef" => kept.push(all || defined.contains(name)),
            "#if" => kept.push(true),
            "#else" => *kept.last_mut().unwrap() ^= true,
            "#endif" => drop(kept.pop()),
            _ => {}
        }
        if let Some((_, r)) = line.split_once("__global__ void").filter(|_| kept.iter().all(|&k| k)) {
            names.push(r[..r.find('(').unwrap()].trim().to_string());
        }
    }
    names
}

/// Every kernel file of the crate is in a program above, so a new one cannot be forgotten.
#[test]
fn kernel_programs_hold_every_kernel() {
    let all = programs();
    let known: std::collections::HashSet<String> = all.iter().flat_map(|(_, s)| kernels(s, false)).collect();
    let mut dirs = vec![std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src")];
    let mut files = 0;
    while let Some(d) = dirs.pop() {
        for f in std::fs::read_dir(d).unwrap().map(|f| f.unwrap().path()) {
            if f.is_dir() {
                dirs.push(f);
            } else if f.extension().is_some_and(|e| e == "cu") {
                files += 1;
                for k in kernels(&std::fs::read_to_string(&f).unwrap(), true) {
                    assert!(known.contains(&k), "{k} of {} is in no program of this test", f.display());
                }
            }
        }
    }
    assert!(files > 0, "no kernel files found");
}

/// Where `text` names an integer type or a number whose width depends on the system: `long` alone (also `unsigned long`) and numbers like `6L`. Comments do not count.
fn widths_of_the_system(text: &str) -> Vec<String> {
    let mut found = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let code = line.split("//").next().unwrap_or("");
        let words: Vec<&str> = code.split(|c: char| !(c.is_alphanumeric() || c == '_')).filter(|w| !w.is_empty()).collect();
        let mut k = 0;
        while k < words.len() {
            let w = words[k];
            let long = w == "long" && {
                let pair = words.get(k + 1) == Some(&"long");
                k += pair as usize;
                !pair
            };
            let number = w.starts_with(|c: char| c.is_ascii_digit()) && w[w.trim_end_matches(['u', 'U', 'l', 'L']).len()..].matches(['l', 'L']).count() == 1;
            if long || number {
                found.push(format!("line {}: {}", i + 1, line.trim()));
                break;
            }
            k += 1;
        }
    }
    found
}

/// Indices in kernels are `long long`, 64 bits on every system. `long` has 32 bits in the kernels of a Windows computer, where a list of 64-bit
/// numbers from the host would be read as twice as many halves, without an error.
#[test]
fn kernel_programs_use_integers_of_one_width() {
    for bad in ["long n = 1;", "const long* p", "unsigned long k", "(long)n * n", "x = 6L * m;", "long long a; long b;", "3UL"] {
        assert_eq!(widths_of_the_system(bad).len(), 1, "{bad}");
    }
    for good in ["long long n = 1;", "const long long* p", "unsigned long long k", "6LL * m", "0x3ffLL", "3ULL", "1.0", "int i; // a long list", "along"] {
        assert!(widths_of_the_system(good).is_empty(), "{good}");
    }
    let mut wrong = Vec::new();
    for (name, text) in programs() {
        wrong.extend(widths_of_the_system(&text).into_iter().map(|w| format!("program {name}, {w}")));
    }
    assert!(wrong.is_empty(), "integers whose width depends on the system ({}):\n{}", wrong.len(), wrong[..wrong.len().min(20)].join("\n"));
}

/// What a kernel's descriptor in the compiled code says (LLVM's AMDGPU guide, "Kernel Descriptor").
#[cfg(feature = "hip")]
struct Descriptor {
    name: String,
    /// Stack of one thread, bytes.
    stack: u32,
    /// The stack's size is not known to the compiler.
    dynamic_stack: bool,
    /// Rounding of double precision (0 to nearest).
    round_f64: u32,
    /// Denormals of double precision (3 kept in arguments and results).
    denormals_f64: u32,
}

/// The kernels' descriptors in the code hipRTC returns (an ELF file, or a bundle that holds one), and the names of
/// all functions in it.
#[cfg(feature = "hip")]
fn descriptors(code: &[u8]) -> (Vec<Descriptor>, Vec<String>) {
    let start = code.windows(6).rposition(|w| w == b"\x7fELF\x02\x01").expect("an ELF file in the compiled code");
    let e = &code[start..];
    let u16a = |o: usize| u16::from_le_bytes(e[o..o + 2].try_into().unwrap()) as usize;
    let u32a = |o: usize| u32::from_le_bytes(e[o..o + 4].try_into().unwrap());
    let u64a = |o: usize| u64::from_le_bytes(e[o..o + 8].try_into().unwrap()) as usize;
    let (shoff, shentsize, shnum) = (u64a(0x28), u16a(0x3a), u16a(0x3c));
    let sections: Vec<usize> = (0..shnum).map(|i| shoff + i * shentsize).collect();
    let (mut out, mut functions) = (Vec::new(), Vec::new());
    // the symbols (SHT_SYMTAB = 2, local ones included): the descriptor of kernel k is the object k.kd
    for &s in sections.iter().filter(|&&s| u32a(s + 4) == 2) {
        let strings = u64a(sections[u32a(s + 40) as usize] + 24);
        for sym in (u64a(s + 24)..u64a(s + 24) + u64a(s + 32)).step_by(24) {
            let n = strings + u32a(sym) as usize;
            let name = String::from_utf8_lossy(&e[n..n + e[n..].iter().position(|&c| c == 0).unwrap()]).into_owned();
            // (STT_FUNC = 2)
            if e[sym + 4] & 15 == 2 {
                functions.push(name);
                continue;
            }
            let Some(name) = name.strip_suffix(".kd") else { continue };
            let sec = sections[u16a(sym + 6)];
            let kd = u64a(sec + 24) + u64a(sym + 8) - u64a(sec + 16);
            let rsrc1 = u32a(kd + 48);
            out.push(Descriptor {
                name: name.to_string(),
                stack: u32a(kd + 4),
                dynamic_stack: u16a(kd + 56) >> 11 & 1 == 1,
                round_f64: rsrc1 >> 14 & 3,
                denormals_f64: rsrc1 >> 18 & 3,
            });
        }
    }
    (out, functions)
}

#[cfg(feature = "hip")]
#[test]
fn kernel_programs_compile_for_amd() {
    use crate::hip::{build, compiler_available};
    if let Err(e) = compiler_available() {
        assert!(std::env::var_os("NR_REQUIRE_HIPRTC").is_none(), "NR_REQUIRE_HIPRTC is set, but {e:?}");
        println!("AMD compile check skipped: no HIP run-time compiler found ({e:?}); gpu/amd/README.md says how to get one without installing it");
        return;
    }
    let dump = std::env::var_os("NR_DUMP_KERNELS").map(std::path::PathBuf::from);
    let archs = std::env::var("NR_HIP_ARCHS").unwrap_or_else(|_| "gfx1201".into());
    let mut wrong = Vec::new();
    for arch in archs.split([',', ' ']).filter(|a| !a.is_empty()) {
        let options = crate::device::options(Some(arch));
        // a·b + c: two operations with the options of every kernel, one with contraction allowed (the control that
        // the difference would show)
        let muladd = "extern \"C\" __global__ void muladd(double* o, const double* a, const double* b) { o[0] = a[0] * b[0] + o[0]; }";
        let two = build(muladd, &options).unwrap();
        let one = build(muladd, &[options.clone(), vec!["-ffp-contract=fast".into()]].concat()).unwrap();
        assert_eq!(two, build(muladd, &options).unwrap(), "{arch}: the compiler does not repeat itself");
        assert_ne!(two, one, "{arch}: -ffp-contract makes no difference");
        for (name, src) in programs() {
            let t = std::time::Instant::now();
            let code = match build(&src, &options) {
                Ok(c) => c,
                Err(e) => {
                    wrong.push(format!("{arch} {name}: {e:?}"));
                    continue;
                }
            };
            if let Some(d) = &dump {
                std::fs::create_dir_all(d).unwrap();
                std::fs::write(d.join(format!("{name}.cu")), &src).unwrap();
                std::fs::write(d.join(format!("{name}.{arch}.o")), &code).unwrap();
            }
            let (ds, functions) = descriptors(&code);
            for f in functions.iter().filter(|f| !kernels(&src, false).contains(f)) {
                wrong.push(format!("{arch} {name}: the function {f} is not inlined"));
            }
            for k in kernels(&src, false) {
                let Some(d) = ds.iter().find(|d| d.name == k) else {
                    wrong.push(format!("{arch} {name}: kernel {k} is not in the compiled code"));
                    continue;
                };
                if d.dynamic_stack {
                    wrong.push(format!("{arch} {name}: {k} has a stack of unknown size ({} bytes known)", d.stack));
                }
                if d.round_f64 != 0 || d.denormals_f64 != 3 {
                    wrong.push(format!("{arch} {name}: {k} rounds with mode {} and treats denormals with mode {}", d.round_f64, d.denormals_f64));
                }
            }
            let deepest = ds.iter().max_by_key(|d| d.stack).unwrap();
            println!("{arch} {name}: {} kernels in {:.1} s, largest stack {} bytes ({})", ds.len(), t.elapsed().as_secs_f64(), deepest.stack, deepest.name);
        }
    }
    assert!(wrong.is_empty(), "{} problems:\n{}", wrong.len(), wrong.join("\n"));
}
