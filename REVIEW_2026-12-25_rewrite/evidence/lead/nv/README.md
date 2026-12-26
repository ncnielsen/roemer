# Counting the card's instructions without a card (06_performance.md, 6.4; RW-25, RW-26)

NVIDIA's compiler runs on any computer. Nothing of NVIDIA is in this folder; install it from its official packages into an empty folder `py` beside the scripts:

```sh
pip install --target py nvidia-cuda-nvcc-cu12==12.9.86 nvidia-cuda-nvrtc-cu12==12.9.86 nvidia-cuda-runtime-cu12==12.9.79
```

and `nvdisasm` (conda package `cuda-nvdisasm` 12.9.88) into `dis/pkg`.

| File | What it does |
|---|---|
| `nvrtc.py` | compiles a kernel text as the project does (run-time compiler, `--fmad=false`) |
| `only.py` | keeps one kernel of the result |
| `variants.py` | the stage kernel with the options of a vacuum run fixed (`v_hand`) and the recorded text in four steps (`../fewer_ops`), compiled and disassembled |
| `count.py` | counts machine instructions by kind in the disassembled text (loops count once) |
| `ptxrun.py` | translates the compiled intermediate text (PTX) of one kernel into C, line by line, with a counter |
| `count_run.py` | runs one interior point of all programs: are the values equal, how many operations were executed |
| `counts.txt` | the results |

A division is 8 double-precision instructions in the machine code (7 fused, 1 multiplication, read from the disassembly; 311 divisions and 2,197 fused instructions in the project's kernel).
