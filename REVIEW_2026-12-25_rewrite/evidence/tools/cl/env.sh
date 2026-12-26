export TLS=<SCRATCH>/areas/tools/cl RAYON_NUM_THREADS=1
export PATH=$TLS/fake:$PATH HOME=$TLS/home R=$TLS/../bin/roemer
new() { export ROEMER_CLUSTER_DIR=$TLS/state-$1; rm -rf "$ROEMER_CLUSTER_DIR"; mkdir -p "$ROEMER_CLUSTER_DIR"; J=$ROEMER_CLUSTER_DIR/jobs; }
c() { echo "\$ roemer cluster $*"; timeout "${T:-25}" "$R" cluster "$@" 2>&1 | cut -c1-230; echo "   exit ${PIPESTATUS[0]}"; }
