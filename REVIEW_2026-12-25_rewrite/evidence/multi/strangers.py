"""N strangers (127.0.0.2) connect to the waiting assistant and say nothing; then the right computer calls."""
import socket, subprocess, sys, time, os
A = "<SCRATCH>/areas/multi"
n, port = int(sys.argv[1]), int(sys.argv[2])
env = dict(os.environ, NR_EMULATE_THREADS="1", RAYON_NUM_THREADS="1", NR_EMULATE_DEVICES="2", RUST_BACKTRACE="0")
second = subprocess.Popen(["nice", f"{A}/probe2.bin", "second", f"127.0.0.1:{port}", "127.0.0.1"], stdout=open(f"{A}/strangers_second.log", "w"), stderr=subprocess.STDOUT, env=env)
while "listening" not in open(f"{A}/strangers_second.log").read(): time.sleep(0.1)
all_ = []
for i in range(n):
    s = socket.socket(); s.bind(("127.0.0.2", 0)); s.connect(("127.0.0.1", port)); all_.append(s)
print(f"{n} strangers connected")
t = time.time()
r = subprocess.run(["nice", "timeout", "200", f"{A}/probe2.bin", "first", f"127.0.0.1:{port}", "1", "0"], capture_output=True, text=True, env=env)
print(f"the call took {time.time() - t:.1f} s:", (r.stdout + r.stderr).strip().split("\n")[-1][:300])
time.sleep(3)
if second.poll() is None: print("the second still waits"); second.terminate()
second.wait()
log = open(f"{A}/strangers_second.log").read().strip().split("\n")
print("second:", len([l for l in log if "turned away" in l]), "turned away;", log[-1][:300])
