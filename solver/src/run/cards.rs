//! `[device] gpus`, `block_points` and `computers`: the graphics cards one run uses. Like the rest of `[device]` they are no part of
//! a run's identity: the results are computationally equivalent (identical to the last bit) on any number of cards, so a
//! checkpoint resumes on any other number.
//!
//! Black holes, boson stars, Proca stars, light, cosmological runs and stars of fluid on refinement trees can use several cards; every
//! other kind of run is refused by name ([`refusal`]), never run quietly on one card.

use crate::hydro::fluid_cells::Coupling;
use crate::mesh::refinement_tree::{Cube, RefinedTree};
use crate::run::machine::{Given, Machine};
use crate::run::registry::{keys::Keys, Registry};
use crate::run::runfile::RunFile;

/// Blocks are not cut thinner than this (the GPU crate's stencils need it).
pub const MIN_BLOCK_POINTS: usize = 8;

/// Which cards (`[device] gpus`, `roemer run --gpus`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Which {
    /// `"all"`: every card of the machine.
    All,
    /// The first so many cards.
    Count(usize),
    /// These cards, by number.
    List(Vec<usize>),
}

/// `[device] gpus`, `block_points`, `computers`, `machine` and `machine_file`. The default is the first card, its boxes whole.
#[derive(Clone, Debug, PartialEq)]
pub struct Cards {
    pub which: Which,
    /// About how many points per side a block has (for tests and tuning); None: chosen by the GPU crate.
    pub block_points: Option<usize>,
    /// The other computers whose cards take part, each as `ADDRESS:PORT` where `roemer assist` listens (at most one so far).
    pub computers: Vec<String>,
    /// Numbers of the machine that are given (`machine`); the others are measured.
    pub machine: Option<crate::run::machine::Given>,
}

impl Default for Cards {
    fn default() -> Self {
        Self { which: Which::Count(1), block_points: None, computers: Vec::new(), machine: None }
    }
}

const COMPUTERS: &str = "[device] computers: a list with the address and port where `roemer assist` listens on the other computer, such as [\"192.168.1.2:4040\"]";

/// The other computers, checked as far as that goes without a network.
fn others(all: Vec<String>) -> Result<Vec<String>, String> {
    for a in &all {
        let port = a.rsplit_once(':').filter(|(host, port)| !host.is_empty() && port.parse::<u16>().is_ok_and(|p| p > 0));
        if port.is_none() {
            return Err(format!("{COMPUTERS} (not \"{a}\")"));
        }
        if a.parse::<std::net::SocketAddr>().is_ok_and(|a| a.ip().is_unspecified()) {
            return Err(format!("{COMPUTERS} (\"{a}\" names no computer)"));
        }
    }
    if all.len() > 1 { Err("[device] computers: one other computer so far".into()) } else { Ok(all) }
}

const GPUS: &str = "[device] gpus: a number of cards from 1, \"all\", or a list of different card numbers such as [0, 1]";

fn count(v: i64) -> Result<Which, String> {
    if v < 1 { Err(format!("{GPUS} (not {v})")) } else { Ok(Which::Count(v as usize)) }
}

fn list(numbers: Vec<i64>) -> Result<Which, String> {
    let mut seen = Vec::new();
    for v in &numbers {
        let card = usize::try_from(*v).map_err(|_| format!("{GPUS} (not {v})"))?;
        if seen.contains(&card) {
            return Err(format!("{GPUS} (card {card} is named twice)"));
        }
        seen.push(card);
    }
    if seen.is_empty() { Err(format!("{GPUS} (the list is empty)")) } else { Ok(Which::List(seen)) }
}

impl Cards {
    /// Of a `[device]` table.
    pub(crate) fn parse(d: &Keys) -> Result<Self, String> {
        let which = match d.table().get("gpus") {
            None => Self::default().which,
            Some(toml::Value::Integer(v)) => count(*v)?,
            Some(toml::Value::Array(a)) => list(a.iter().filter_map(|v| v.as_integer()).collect())?,
            Some(_) => Which::All,
        };
        Ok(Self {
            which,
            block_points: d.opt_int("block_points"),
            computers: others(d.words("computers").unwrap_or_default().into_iter().map(String::from).collect())?,
            machine: match (d.table().get("machine").and_then(|m| m.as_table()), d.opt_file("machine_file")) {
                (Some(t), _) => Some(Given::Here(Machine::parse(t, "device.machine")?)),
                (_, file) => file.map(Given::File),
            },
        })
    }

    /// `--gpus`: `all`, a number, or card numbers separated by commas (`0,1`; one card by number: `1,`).
    pub fn set_from_argument(&mut self, arg: &str) -> Result<(), String> {
        let number = |s: &str| s.trim().parse::<i64>().map_err(|_| "--gpus: all, a number of cards, or card numbers separated by commas (0,1)".to_string());
        self.which = match arg {
            "all" => Which::All,
            _ if arg.contains(',') => list(arg.trim_end_matches(',').split(',').map(number).collect::<Result<_, _>>()?)?,
            _ => count(number(arg)?)?,
        };
        Ok(())
    }

    /// `--computers`: the other computer's address and port.
    pub fn set_computers_from_argument(&mut self, arg: &str) -> Result<(), String> {
        self.computers = others(arg.split(',').map(|a| a.trim().to_string()).collect())?;
        Ok(())
    }

    /// Whether the run takes the one-card path: the first card, its boxes whole.
    pub fn first_card_only(&self) -> bool {
        self.block_points.is_none() && self.computers.is_empty() && (self.which == Which::Count(1) || self.which == Which::List(vec![0]))
    }

    /// The numbers of the cards on a machine that has `present`; an error if it has too few.
    pub fn numbers(&self, present: usize) -> Result<Vec<usize>, String> {
        let wanted = match &self.which {
            Which::All => (0..present).collect(),
            Which::Count(n) => (0..*n).collect(),
            Which::List(l) => l.clone(),
        };
        match wanted.iter().max() {
            Some(&last) if last < present => Ok(wanted),
            _ => Err(format!("[device] gpus = {}: this machine has {present} card{}", self.which, if present == 1 { "" } else { "s" })),
        }
    }

    /// The error of a run of kind `what`, which the GPU crate evolves on the first card only; None if that is what is
    /// asked for.
    pub fn refused_for(&self, what: &str) -> Option<String> {
        (!self.first_card_only()).then(|| {
            format!("[device] gpus, block_points, computers: {what} run on the first card only (gpus = 1); several cards, another card or blocks are for black holes, boson stars, Proca stars and light on a radiative grid, for cosmological runs, and for stars on refinement trees ([grid] levels > 1), with a magnetic field or with a table; another computer for black holes, Maxwell fields, such stars and cosmological runs")
        })
    }
}

impl std::fmt::Display for Which {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Which::All => write!(f, "\"all\""),
            Which::Count(n) => write!(f, "{n}"),
            Which::List(l) => write!(f, "{l:?}"),
        }
    }
}

/// Why `rf` cannot use the cards it asks for, if it cannot: its kind of run is evolved on the first card only.
pub fn refusal(rf: &RunFile) -> Option<String> {
    let ram_expansion = rf.device.memory.ram_expansion;
    let what = if crate::run::runner::refined_fluid_run(rf) {
        if !ram_expansion {
            return None;
        }
        "stars with ram_expansion"
    } else if ram_expansion {
        "runs with ram_expansion"
    } else if crate::spacetime::cosmology::run::is_cosmological(rf) {
        return None;
    } else if rf.initial_data.is_star() {
        "stars on one level"
    } else if rf.grid.periodic {
        "runs on a periodic grid"
    } else {
        return None;
    };
    rf.device.cards.refused_for(what)
}

/// What the memory of stars on refinement trees depends on, beside their boxes.
#[derive(Clone, Copy, Debug)]
pub struct StarMemory {
    /// Layers of ghost cells inside a refined box.
    pub ghost: usize,
    /// Values of the tabulated equation of state, if there is one.
    pub table: Option<usize>,
    /// The spacetime does not evolve.
    pub fixed: bool,
    /// There is a magnetic field.
    pub field: bool,
    /// There are neutrinos: with leakage, with the M1 transport.
    pub leakage: bool,
    pub m1: bool,
    /// How the points and the cells are coupled.
    pub coupling: Coupling,
}

/// [`StarMemory`] of `rf`, a run of stars on refinement trees; None for other runs.
pub fn star_memory(rf: &RunFile) -> Option<StarMemory> {
    let table = || crate::run::runner::table_spec(rf).and_then(|e| e.build().ok()).and_then(|e| if let crate::hydro::eos::Eos::Tabulated(t) = e { Some(t.table.data.len()) } else { None });
    let scheme = rf.sections.get("neutrinos").and_then(|t| t.get("scheme")).and_then(|v| v.as_str());
    crate::run::runner::refined_fluid_run(rf).then(|| StarMemory { leakage: scheme == Some("leakage"), m1: scheme == Some("m1"), ghost: rf.evolution.fluid_scheme.ghost(), table: table(), fixed: rf.evolution.cowling, field: rf.evolution.mhd.is_some(), coupling: rf.evolution.coupling })
}

/// What a layout is, and its boxes per level.
pub type Layout = (&'static str, Vec<Vec<Cube>>);

/// The boxes of a run on a refinement tree as they are laid out at the start and, if it has a chain of boxes per puncture, once those
/// have merged on every level, as large as they can get: what each is, and its boxes per level. Sizes only: no grid is made, so a run for a larger
/// machine can be planned here.
pub fn layouts(rf: &RunFile, reg: &Registry) -> Result<Vec<Layout>, String> {
    let g = &rf.grid;
    let centres = crate::run::runner::follow_positions_in(rf, reg)?;
    let chains_from = g.chains_from.unwrap_or(g.levels);
    let mut start = RefinedTree::puncture_cubes(g.points, g.chain_points, g.spacing, g.levels, chains_from, g.centre, &centres);
    if g.chains_from.is_some() {
        start[chains_from - 1][0].n = g.common_points;
    }
    let mut merged = start.clone();
    for l in chains_from..g.levels {
        let (above, here) = start.split_at_mut(l);
        merge(&mut here[0], &above[l - 1], |a, b| a.overlaps(b));
        // each pair about the middle of its parent, touching on a diagonal of the orbit's plane: the merged box is largest there
        let (above, here) = merged.split_at_mut(l);
        let (up, half) = (above[l - 1][0], here[0][0].half_width());
        for (k, c) in here[0].iter_mut().enumerate() {
            c.origin = up.origin;
            for a in 0..2 {
                c.origin[a] += if k % 2 == 0 { -half } else { half };
            }
        }
        merge(&mut here[0], &above[l - 1], |_, _| true);
    }
    let mut out = vec![("at the start", start)];
    if out[0].1.iter().zip(&merged).any(|(a, b)| a.len() != b.len()) {
        out.push(("once the boxes have merged, at most", merged));
    }
    Ok(out)
}

/// Replace boxes that `meet` by the cube round them, as [`RefinedTree`] does.
fn merge(boxes: &mut Vec<Cube>, above: &[Cube], meet: impl Fn(&Cube, &Cube) -> bool) {
    while let Some((a, b)) = (0..boxes.len()).flat_map(|a| (a + 1..boxes.len()).map(move |b| (a, b))).find(|&(a, b)| meet(&boxes[a], &boxes[b])) {
        let one = boxes[a];
        let up = above.iter().find(|p| (0..3).all(|k| (one.origin[k] - p.origin[k]).abs() <= p.half_width())).unwrap_or(&above[0]);
        boxes[a] = one.merged(&boxes[b], up.origin, up.h);
        boxes.remove(b);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn device(keys: &str) -> Result<Cards, String> {
        Cards::parse(&Keys::read(&keys.parse().unwrap(), "device", crate::run::registry::table::DEVICE)?)
    }

    /// Each form of `gpus` and `block_points`, and each error.
    #[test]
    fn keys_and_errors() {
        assert_eq!(device("").unwrap(), Cards::default());
        assert_eq!(device("gpus = 3").unwrap().which, Which::Count(3));
        assert_eq!(device("gpus = \"all\"").unwrap().which, Which::All);
        assert_eq!(device("gpus = [2, 0]\nblock_points = 32").unwrap(), Cards { which: Which::List(vec![2, 0]), block_points: Some(32), ..Cards::default() });
        for (keys, says) in [
            ("gpus = 0", "(not 0)"),
            ("gpus = -2", "a whole number, \"all\" or a list of whole numbers (got -2)"),
            ("gpus = []", "the list is empty"),
            ("gpus = [1, 1]", "card 1 is named twice"),
            ("gpus = [0, -1]", "a list of whole numbers"),
            ("gpus = \"both\"", "a whole number, \"all\" or a list"),
            ("gpus = [\"0\"]", "a list of whole numbers"),
            ("block_points = 7", "a whole number ≥ 8"),
            ("block_points = \"8\"", "a whole number ≥ 8"),
            ("computers = \"10.0.0.2:4040\"", "must be a list of strings"),
            ("computers = [\"10.0.0.2\"]", "(not \"10.0.0.2\")"),
            ("computers = [\"10.0.0.2:0\"]", "(not"),
            ("computers = [\":4040\"]", "(not"),
            ("computers = [\"0.0.0.0:4040\"]", "names no computer"),
            ("computers = [\"[::]:4040\"]", "names no computer"),
            ("computers = [\"10.0.0.2:4040\", \"10.0.0.3:4040\"]", "one other computer so far"),
        ] {
            let e = device(keys).unwrap_err();
            assert!(e.contains(says), "{keys}: {e}");
        }
        for key in ["gpus = 1", "block_points = 48", "computers = [\"10.0.0.2:4040\"]", "machine_file = \"a.toml\""] {
            let e = crate::run::runfile::parse(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 17\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[device]\n{key}\n")).unwrap_err();
            assert!(e.contains("needs kind = \"gpu\""), "{e}");
        }
    }

    #[test]
    fn the_command_lines_form() {
        let arg = |a: &str| {
            let mut c = Cards::default();
            c.set_from_argument(a).map(|_| c.which)
        };
        assert_eq!(arg("2"), Ok(Which::Count(2)));
        assert_eq!(arg("all"), Ok(Which::All));
        assert_eq!(arg("0,2"), Ok(Which::List(vec![0, 2])));
        assert_eq!(arg("1,"), Ok(Which::List(vec![1])));
        for bad in ["0", "-1", "two", "0,0", ",", ""] {
            assert!(arg(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn cards_of_the_machine() {
        let cards = |which| Cards { which, ..Cards::default() };
        assert_eq!(cards(Which::All).numbers(3).unwrap(), [0, 1, 2]);
        assert_eq!(cards(Which::Count(2)).numbers(3).unwrap(), [0, 1]);
        assert_eq!(cards(Which::List(vec![2, 0])).numbers(3).unwrap(), [2, 0]);
        assert_eq!(cards(Which::Count(4)).numbers(3).unwrap_err(), "[device] gpus = 4: this machine has 3 cards");
        assert_eq!(cards(Which::List(vec![1])).numbers(1).unwrap_err(), "[device] gpus = [1]: this machine has 1 card");
        assert!(cards(Which::All).numbers(0).is_err());
        assert!(cards(Which::Count(1)).first_card_only() && cards(Which::List(vec![0])).first_card_only());
        assert!(!cards(Which::List(vec![1])).first_card_only() && !cards(Which::All).first_card_only());
        assert!(!Cards { which: Which::Count(1), block_points: Some(8), ..Cards::default() }.first_card_only());
    }

    /// Every kind of run without support is refused by name, unless it asks for the first card only; vacuum runs
    /// and cosmological ones are not.
    #[test]
    fn refused_by_name() {
        let gpu = |body: &str, keys: &str| crate::run::runfile::parse(&format!("format = 4\ndefaults = \"0.16\"\n{body}[device]\nkind = \"gpu\"\n{keys}\n"));
        let end = "[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
        let flat = format!("system = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"flat\"\n{end}");
        let (gas, matter) = ("k = 100.0\n", "[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n");
        let star = format!("{}{matter}[fluid.atmosphere]\nrho_atm = 1e-10\n", flat.replace("\"vacuum\"", "\"fluid\"").replace("kind = \"flat\"\n", &format!("kind = \"tov\"\nrho_c = 1.28e-3\n{gas}")));
        let refined = star.replace("points = 41\n", "points = 41\nlevels = 2\n");
        let dir = std::env::temp_dir().join(format!("nr_cards_table_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (file, model) = (dir.join("table.h5"), crate::hydro::eos::tabulated::model::IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 });
        let mut table = crate::hydro::eos::tabulated::synthetic(model, [121, 41, 21], 1e-3);
        table.set_composition(crate::hydro::neutrinos::model_composition);
        table.write_stellarcollapse(&file, 0.0).unwrap();
        let eos = format!("[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature_mev = 0.001\natm_temperature_mev = 0.001\n", file.display());
        let hot = refined.replace(gas, "").replace(matter, &eos);
        let cases = [
            (star.clone(), "stars on one level"),
            (format!("{flat}[boundary]\nkind = \"periodic\"\n"), "runs on a periodic grid"),
        ];
        for (body, name) in &cases {
            for keys in ["gpus = 2", "gpus = \"all\"", "gpus = [1]", "computers = [\"10.0.0.2:4040\"]"] {
                let e = gpu(body, keys).map(|_| ()).unwrap_err();
                assert!(e.contains(name) && e.contains("first card only (gpus = 1)"), "{name}, {keys}: {e}");
            }
            gpu(body, "gpus = 1").unwrap_or_else(|e| panic!("{name}: {e}"));
        }
        let hole = flat.replace("kind = \"flat\"\n", "kind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.25, 0.25, 0.25]\n");
        let universe = "system = \"cosmology\"\n[grid]\npoints = 32\nspacing = 0.2\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 1.0\n[evolution]\nt_end = 6.0\nformulation = \"bssn\"\n";
        for keys in ["gpus = 2", "computers = [\"10.0.0.2:4040\"]"] {
            let e = gpu(&refined, &format!("{keys}\nram_expansion = true")).map(|_| ()).unwrap_err();
            assert!(e.contains("stars with ram_expansion run on the first card only"), "{keys}: {e}");
            for body in [&hole[..], universe] {
                let e = gpu(body, &format!("{keys}\nram_expansion = true")).map(|_| ()).unwrap_err();
                assert!(e.contains("runs with ram_expansion run on the first card only"), "{keys}: {e}");
            }
        }
        // one card with RAM expansion: all but a star on one level
        for body in [&hole[..], universe, &refined, &cases[1].0] {
            assert!(gpu(body, "ram_expansion = true").unwrap().device.memory.ram_expansion);
        }
        let e = crate::run::runner::validate(&gpu(&star, "ram_expansion = true").unwrap()).unwrap_err().to_string();
        assert!(e.contains("ram_expansion does not take stars on one level"), "{e}");
        let field = "[fluid.magnetic]\na_b = 1.0\n";
        let (magnetised, one_level) = (format!("{refined}{field}"), format!("{star}{field}"));
        let [leaking, radiating] = ["leakage", "m1"].map(|scheme| format!("{hot}[neutrinos]\nscheme = \"{scheme}\"\n"));
        for body in [&hole, universe, &refined, &hot, &magnetised, &one_level, &leaking, &radiating] {
            assert_eq!(gpu(body, "gpus = 2").unwrap().device.cards.which, Which::Count(2));
            assert_eq!(gpu(body, "gpus = \"all\"").unwrap().device.cards.which, Which::All);
            assert_eq!(gpu(body, "gpus = [1]").unwrap().device.cards.which, Which::List(vec![1]));
        }
        for body in [&hole, universe, &refined, &hot, &magnetised, &one_level, &leaking, &radiating] {
            assert_eq!(gpu(body, "computers = [\"10.0.0.2:4040\"]").unwrap().device.cards.computers, ["10.0.0.2:4040"]);
        }
        std::fs::remove_dir_all(&dir).ok();
        let e = gpu(&universe.replace("\"periodic\"", "\"flrw\""), "gpus = 2").map(|_| ()).unwrap_err();
        assert!(e.contains("[boundary] kind = \"flrw\""), "{e}");
    }

    /// The generalized harmonic and scalar–Gauss–Bonnet run files, which are read on their own.
    #[test]
    fn other_formulations_are_refused_by_name() {
        let gh = |keys: &str| {
            let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.1\npoints = 33\nlevels = 1\n[initial_data]\nkind = \"flat\"\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n[device]\nkind = \"gpu\"\n{keys}\n");
            crate::spacetime::gh::runfile::parse(&text).map(|_| ())
        };
        let sgb = |keys: &str| {
            let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../benchmarks/runs/films/sgb_spinning_hair.toml")).unwrap().replace("kind = \"gpu\"", &format!("kind = \"gpu\"\n{keys}"));
            crate::spacetime::sgb::runfile::parse(&text).map(|_| ())
        };
        for keys in ["gpus = 2", "gpus = \"all\"", "gpus = [1]", "computers = [\"10.0.0.2:4040\"]"] {
            assert!(gh(keys).unwrap_err().contains("generalized harmonic runs run on the first card only"), "{keys}");
            assert!(sgb(keys).unwrap_err().contains("scalar–Gauss–Bonnet runs run on the first card only"), "{keys}");
        }
        gh("gpus = 1").unwrap();
        sgb("gpus = 1").unwrap();
        for (e, name) in [(gh("ram_expansion = true"), "generalized harmonic runs"), (sgb("ram_expansion = true"), "scalar–Gauss–Bonnet runs")] {
            let e = e.unwrap_err();
            assert!(e.contains("ram_expansion"), "{name}: {e}");
        }
    }

    /// The boxes planned from the run file are those of the tree it builds, separate and overlapping.
    #[test]
    fn layouts_are_the_trees() {
        for x in [0.3, 1.2, 2.35] {
            let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 41\nlevels = 4\n[grid.chains]\nfirst_level = 3\npoints = 21\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [-{x}, 0.05, 0.05]\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [{x}, 0.05, 0.05]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.4\n[evolution.damping]\nkappa1 = 0.02\n");
            let rf = crate::run::runfile::parse(&text).unwrap();
            let planned = layouts(&rf, Registry::builtin()).unwrap();
            let tree = crate::run::runner::layout_in(&rf, Registry::builtin()).unwrap();
            let built: Vec<Vec<Cube>> = tree.levels.iter().map(|l| l.iter().map(|b| Cube { n: b.grid.n(), h: b.grid.h(), origin: b.origin }).collect()).collect();
            assert_eq!(planned[0].1, built, "x = {x}");
            assert_eq!(planned.len(), if built.iter().all(|l| l.len() == 1) { 1 } else { 2 });
            if let Some((_, merged)) = planned.get(1) {
                assert!(merged.iter().all(|l| l.len() == 1) && merged[3][0].n >= 41, "{merged:?}");
            }
        }
    }
}
