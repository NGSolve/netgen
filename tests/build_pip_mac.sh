set -e

# Build and upload the macOS stable ABI wheel (cp312-abi3) using cibuildwheel
# (it downloads the CPython runtimes, runs delocate and tests the wheel with all
# CPython versions listed in pyproject.toml).
# The build configuration lives in pyproject.toml ([tool.cibuildwheel.*]).
rm -rf wheelhouse dist

export PATH=/Applications/CMake.app/Contents/bin:$PATH

python3 -m pip install -U pip cibuildwheel twine
python3 -m cibuildwheel --platform macos --output-dir wheelhouse
# NETGEN_SKIP_UPLOAD: set by the ngsolve pip build, which uploads netgen together with ngsolve
[ -n "$NETGEN_SKIP_UPLOAD" ] || python3 -m twine upload --skip-existing wheelhouse/*.whl
