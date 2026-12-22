//! The solver's example `sgb_hair` (scalar hair on a Kerr black hole, East & Ripley 2021, Fig. 2) stepped on the GPU,
//! with the same arguments, outputs and checkpoints; computationally equivalent (identical to the last bit) to the processor's run.
#[path = "../../solver/examples/sgb_hair.rs"]
mod sgb_hair;

fn main() {
    sgb_hair::run(|tree, kernel| {
        let mut gpu = numerical_relativity_gpu::sgb::tree(tree, kernel, sgb_hair::eps_ko())?;
        Ok(Box::new(move |tree: &mut _, dt, steps| {
            for _ in 0..steps {
                gpu.step(dt)?;
            }
            gpu.download(tree)
        }))
    });
}
