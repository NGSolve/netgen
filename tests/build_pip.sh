set -e
ulimit -n 1024000 # lower open file limit, seems to affect performance

# This script runs *inside* the manylinux build image (see pip_linux in
# .gitlab-ci.yml) and builds one stable ABI wheel (cp312-abi3, runs on CPython
# >= 3.12) using scikit-build-core (PEP 517) + auditwheel. The MPI headers are
# staged where the CMake build expects them (Netgen is built with the run-time
# MPI wrapper).
mkdir -p /opt/openmpi/include /opt/mpich/include
cp -a /usr/include/openmpi-x86_64/* /opt/openmpi/include/
cp -a /usr/include/mpich-x86_64/* /opt/mpich/include/

rm -rf wheelhouse dist
export NETGEN_CCACHE=1
export NETGEN_ARCH=avx2
export NETGEN_MPI=ON

# build with the oldest supported CPython, the wheel works with all newer ones
export PYDIR="/opt/python/cp312-cp312/bin"
$PYDIR/pip install -U pip requests packaging
# nothing to do if this version is already published on PyPI
$PYDIR/python3 ./tests/utils.py --check-pip || exit 0
# Build deps are installed directly into the (header-equipped) manylinux
# interpreter; we build with --no-isolation so CMake's FindPython sees the
# real Python headers (an isolated build venv has none).
$PYDIR/pip install -U build auditwheel twine ninja cmake
$PYDIR/python3 ./tests/utils.py --install-build-requires

# Point CMake at the Python prefix for Tcl/Tk discovery (as the old setup.py did)
PYPREFIX=$($PYDIR/python3 -c 'import sys; print(sys.prefix)')
# Link legacy libGL.so.1 (manylinux whitelisted), vendored glvnd libs clash with the system ones
export CMAKE_ARGS="-DCMAKE_PREFIX_PATH=${PYPREFIX} -DPython3_ROOT_DIR=${PYPREFIX} -DOpenGL_GL_PREFERENCE=LEGACY"

$PYDIR/python3 -m build --wheel --no-isolation --outdir dist .

# Repair to a manylinux wheel. OCC (libTK*) is shipped by the separate
# netgen-occt wheel and pre-loaded at run time, so exclude it from vendoring.
mkdir -p wheelhouse
$PYDIR/python3 -m auditwheel repair --exclude 'libTK*' -w wheelhouse dist/*.whl
ls wheelhouse/netgen_mesher*-cp312-abi3-*manylinux*.whl

echo "==================== wheel contents ===================="
$PYDIR/python3 -m zipfile -l wheelhouse/netgen_mesher*.whl || true
echo "========================================================"

# the same wheel must work with every supported CPython
for pyversion in 312 313 314 315
do
    PY="/opt/python/cp${pyversion}-cp${pyversion}/bin/python3"
    [ -x $PY ] || continue
    $PY -m pip install --force-reinstall wheelhouse/netgen_mesher*.whl
    $PY -c 'import sys, netgen, netgen.occ, netgen.meshing; print(sys.version, netgen.__version__, netgen.config.PYTHON_STABLE_ABI)'
done

# NETGEN_SKIP_UPLOAD: set by the ngsolve pip build, which uploads netgen together with ngsolve
[ -n "$NETGEN_SKIP_UPLOAD" ] || $PYDIR/twine upload --skip-existing wheelhouse/netgen_mesher*manylinux*.whl
