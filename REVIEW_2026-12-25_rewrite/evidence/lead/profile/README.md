# Where a whole run spends its time

`prof.c.txt` (rename to `prof.c`) is a sampling profiler of 40 lines: preloaded into the unchanged program it stores the call stack every 2 ms of processor time and writes the
stacks at the end, at most 400,000. `show.py PROGRAM X.prof [ROWS]` counts them by function: "self" is the innermost function of the program itself, "total" anywhere on the stack.

    gcc -O2 -shared -fPIC -o prof.so prof.c
    RAYON_NUM_THREADS=1 PROF_OUT=r1.prof LD_PRELOAD=./prof.so roemer run r1_cpu.toml

With one worker thread the parallel part runs on the worker and everything serial on the main thread, so the two totals show how much of a run cannot use more threads.
`r1_top.txt`, `stars_top.txt`: the result for the reference binary of black holes and for two neutron stars.
