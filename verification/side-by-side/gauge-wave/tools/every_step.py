#!/usr/bin/env python3
"""The other code's gauge wave with every evolved field at every step: every_step.py DISSIPATION > wave.par   (A = 0.1, 100 points, 20 steps)"""
import os, subprocess, sys
base = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "inputs.py"), "0.1", "2", "0.05"], capture_output=True, text=True, check=True).stdout
base = base.replace('Cactus::terminate = "time"\nCactus::cctk_final_time = 0.05', 'Cactus::terminate = "iteration"\nCactus::cctk_itlast = 20')
assert "itlast" in base and base.count("ML_BSSN::epsDiss = 0.02") == 1
base = base.replace("ML_BSSN::epsDiss = 0.02", f"ML_BSSN::epsDiss = {float(sys.argv[1])!r}")
base = base[:base.index("IOBasic::outInfo_every")].replace("IO::out_dir = $parfile", 'IO::out_dir = "out"')
f = "log_confac metric Gamma trace_curv curv lapse dtlapse shift dtshift".split()
v = " ".join("ML_BSSN::ML_" + g for g in f) + " ML_ADMConstraints::ML_Ham ML_ADMConstraints::ML_mom"
print(base + f'''IOBasic::outInfo_every = 10
IOBasic::outInfo_vars = "ADMBase::alp"
CarpetIOASCII::out_precision = 17
CarpetIOASCII::out1D_every = 1
CarpetIOASCII::out1D_vars = "{v}"
CarpetIOASCII::out1D_x = yes
CarpetIOASCII::out1D_y = no
CarpetIOASCII::out1D_z = no
CarpetIOASCII::out1D_d = no
CarpetIOASCII::out1D_xline_yi = 3
CarpetIOASCII::out1D_xline_zi = 3
CarpetIOASCII::compact_format = yes
''')
