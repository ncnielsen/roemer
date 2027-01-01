"""Adds to the tree DIR one line that prints a hash of every number a step of the extraction gives: python3 -I hash_steps.py DIR."""
import sys
from pathlib import Path

END = '        Ok(sample.expect("asked for the values at null infinity"))\n    }\n\n    /// The values at null infinity at the current time'
HASH = '''        let sample = sample.expect("asked for the values at null infinity");
        let mut hash = 0xcbf29ce484222325u64;
        let c = |f: &[C64]| f.iter().flat_map(|c| [c.re, c.im]).collect::<Vec<f64>>();
        for f in [c(&self.state.j), self.state.x.concat(), self.state.u_in.clone(), sample.u_inertial.clone(), sample.du_inertial.clone(), c(&sample.strain), c(&sample.news), c(&sample.psi4_integral)] {
            for v in f {
                hash = (hash ^ v.to_bits()).wrapping_mul(0x100000001b3);
            }
        }
        println!("BITS {hash:016x}");
        Ok(sample)
    }

    /// The values at null infinity at the current time'''
path = Path(sys.argv[1]) / "solver/src/cce/evolve.rs"
text = path.read_text()
if text.count(END) != 1:
    raise SystemExit(f"{path}: the end of a step is not where it is looked for")
path.write_text(text.replace(END, HASH))
