#!/bin/bash
# build.sh FOLDER: the Einstein Toolkit ET_2026_05 with the parts these runs need, on Ubuntu 24.04. Not yet tried.
# First, once, as administrator:
#   apt install build-essential gfortran git subversion curl python3 python3-venv perl pkg-config patch libopenmpi-dev openmpi-bin libhdf5-dev libhdf5-openmpi-dev libhwloc-dev libgsl-dev liblapack-dev libblas-dev libssl-dev libfftw3-dev zlib1g-dev
# A Toolkit already built with these parts will do as well: see PLAN.md, section 2.
set -euo pipefail
[ $# = 1 ] || { echo "build.sh FOLDER"; exit 2; }
mkdir -p "$1"; cd "$1"; R=ET_2026_05; J=${JOBS:-$(nproc)}
[ -f GetComponents ] || curl -fsSLo GetComponents "https://raw.githubusercontent.com/gridaphobe/CRL/$R/GetComponents"
[ -d manifest ] || git clone -q -b "$R" https://bitbucket.org/einsteintoolkit/manifest.git
# The release's own list, cut to the parts that are used. FULL=1 takes the whole list, if the short one lacks something.
if [ "${FULL:-0}" = 1 ]; then cp manifest/einsteintoolkit.th list.th; else
python3 -I - manifest/einsteintoolkit.th > list.th <<'P'
import re, sys
keep = re.compile(r"^(CactusBase/(?!IOASCII)|CactusNumerical/(Dissipation|LocalInterp|LocalReduce|MoL|ReflectionSymmetry|Slab|SpaceMask|SphericalSurface|TensorTypes)$|CactusUtils/(Vectors|NaNChecker|SystemTopology|TimerReport)$|"
                  r"Carpet/(Carpet|CarpetInterp|CarpetIOASCII|CarpetIOBasic|CarpetIOHDF5|CarpetIOScalar|CarpetLib|CarpetReduce|CarpetRegrid2|CarpetSlab|CycleClock|LoopControl|Timers)$|EinsteinBase/|EinsteinEvolve/NewRad$|"
                  r"ExternalLibraries/(BLAS|FFTW3|GSL|HDF5|hwloc|LAPACK|MPI|OpenSSL|pthreads|zlib)$|KrancNumericalTools/GenericFD$|McLachlan/ML_(ADMConstraints|BSSN|BSSN_Helper|CCZ4|CCZ4_Helper)$|Numerical/AEILocalInterp$|Scalar/Scalar)")
for line in open(sys.argv[1]):
    name = line.split("#")[0].strip()
    if re.match(r"^[A-Za-z]\w*/\w+$", name) and not keep.match(name): continue
    sys.stdout.write(line)
P
fi
[ -d Cactus ] || perl GetComponents --parallel --root Cactus list.th
cd Cactus
[ -f simfactory/etc/defs.local.ini ] || ./simfactory/bin/sim setup-silent
./simfactory/bin/sim build -j "$J" --thornlist ../list.th --optionlist generic.cfg
{ git -C ../manifest rev-parse HEAD; gcc --version | head -1; mpirun --version | head -1; dpkg-query -W libhdf5-dev; } > ../versions.txt
[ -d ../venv ] || python3 -m venv ../venv; ../venv/bin/pip install -q numpy scipy h5py
ls -l exe/cactus_sim; echo "built; run with $PWD/exe/cactus_sim FILE.par"
