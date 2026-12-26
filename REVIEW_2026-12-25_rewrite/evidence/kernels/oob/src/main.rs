//! Do the checkers see a mistake? A kernel that reads one number past a buffer and one that was never set.
use numerical_relativity_gpu::device::{LaunchConfig, PushKernelArg};
use numerical_relativity_gpu::Gpu;
fn main() {
    let gpu = Gpu::new().unwrap();
    let k = gpu.load("extern \"C\" __global__ void probe_oob(const double* x, double* o, int n) { double t[64]; for (int i = 0; i < 64; i += 2) t[i] = x[0]; o[0] = x[n]; o[1] = t[n % 64] > 0.5 ? 1.0 : 2.0; }", &["probe_oob"]).unwrap();
    let (x, mut o) = (gpu.stream.clone_htod(&[1.0f64; 17][..]).unwrap(), gpu.stream.alloc_zeros::<f64>(2).unwrap());
    let mut b = gpu.stream.launch_builder(&k[0]);
    b.arg(&x).arg(&mut o).arg(&17i32);
    unsafe { b.launch(LaunchConfig { grid_dim: (1, 1, 1), block_dim: (1, 1, 1), shared_mem_bytes: 0 }) }.unwrap();
    println!("ran: {:?}", gpu.stream.clone_dtoh(&o).unwrap().len());
}
