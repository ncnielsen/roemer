"""Compile kernel text with NVIDIA's run-time compiler as the project does (fmad off), without a card.
usage: nvrtc.py SOURCE ARCH OUT.ptx [extra options]"""
import ctypes, glob, sys, os, time
here = os.path.dirname(os.path.abspath(__file__))
lib = ctypes.CDLL(glob.glob(here + "/py/nvidia/cuda_nvrtc/lib/libnvrtc.so.12")[0])
def compile(src, arch, extra=()):
    prog = ctypes.c_void_p()
    assert lib.nvrtcCreateProgram(ctypes.byref(prog), src.encode(), b"k.cu", 0, None, None) == 0
    opts = [f"--gpu-architecture={arch}", "--fmad=false", *extra]
    arr = (ctypes.c_char_p * len(opts))(*[o.encode() for o in opts])
    r = lib.nvrtcCompileProgram(prog, len(opts), arr)
    n = ctypes.c_size_t(); lib.nvrtcGetProgramLogSize(prog, ctypes.byref(n)); log = ctypes.create_string_buffer(n.value); lib.nvrtcGetProgramLog(prog, log)
    if r != 0: raise SystemExit(log.value.decode()[:3000])
    lib.nvrtcGetPTXSize(prog, ctypes.byref(n)); ptx = ctypes.create_string_buffer(n.value); lib.nvrtcGetPTX(prog, ptx)
    return ptx.value.decode()
if __name__ == "__main__":
    t = time.time(); ptx = compile(open(sys.argv[1]).read(), sys.argv[2], sys.argv[4:]); open(sys.argv[3], "w").write(ptx)
    print(sys.argv[3], len(ptx), "bytes of ptx,", round(time.time() - t, 1), "s")
