#!/usr/bin/env python3
"""The place for the reader of the Einstein Toolkit's HDF5 output. Not written yet: it waits for the first files.

It is to write one trace-state file for each saved time (README.md, "The file"), from the output files and the parameter file alone.
What it has to settle with real files in hand, and to write in the header:
  - which variables are there and under which names; phi or W for the conformal factor (chi = W^2 = exp(-4 phi));
  - ghost points and overlapping pieces of the grid: each point once, in the order ix, iy, iz with iz fastest;
  - K_hat = K where there is no Theta (BSSN), and Theta left out, not set to zero;
  - the sign of K (K_ij = -1/2 dt gamma_ij / alpha for a lapse alpha without shift), seen from two saved times and not assumed;
  - single or double precision: levels below 1e-7 mean nothing in single precision."""
import sys

sys.exit("not written yet: see the head of this file")
