$ErrorActionPreference = "Stop"

# Build and upload the Windows stable ABI wheel (cp312-abi3, runs on CPython >= 3.12).
#
# We build directly against the python.org installation (C:\Python312) rather
# than via cibuildwheel: Netgen's GUI needs Tcl/Tk + the tcl/tk stub libraries
# and tkinter, none of which ship in the nuget CPython packages cibuildwheel
# uses on Windows. The python.org installers include all of them. We still use
# scikit-build-core (PEP 517) for the build and delvewheel for the repair step.

# Run a native command and fail the whole script (and the CI job) if it returns
# a non-zero exit code. PowerShell's $ErrorActionPreference does NOT do this for
# external programs, so it has to be checked explicitly.
function Invoke-Step([scriptblock]$Block) {
    & $Block
    if ($LASTEXITCODE -ne 0) {
        throw "Command failed with exit code ${LASTEXITCODE}: $Block"
    }
}

if (test-path wheelhouse) {
    cmd.exe /c rd /s /q wheelhouse
}
if (test-path dist) { cmd.exe /c rd /s /q dist }

$env:NETGEN_CCACHE = "1"
$env:NETGEN_ARCH = "avx2"

# build with the oldest supported CPython, the wheel works with all newer ones
$pydir = "C:\Python312"
$python = Join-Path $pydir "python.exe"
Invoke-Step { & $python --version }
Invoke-Step { & $python -m pip install -U pip requests packaging }
# nothing to do if this version is already published on PyPI (non-zero = skip)
& $python tests\utils.py --check-pip
if ($LASTEXITCODE -ne 0) { exit 0 }

# The runner's system site-packages is shared and occasionally contains
# packages with broken/old metadata (e.g. 'bleach', 'requests-toolbelt')
# that newer pip/urllib3 refuse to process. Remove the known offenders so
# fresh, valid versions get pulled in below.
& $python -m pip uninstall -y bleach requests-toolbelt

# Build-critical deps only (twine is installed separately before upload, so a
# twine dependency hiccup can never block the build itself).
Invoke-Step { & $python -m pip install -U build delvewheel ninja cmake }
Invoke-Step { & $python tests\utils.py --install-build-requires }

# Point CMake at the Python prefix for Tcl/Tk discovery (as the old setup.py did)
$prefix = $pydir -replace '\\', '/'
$env:CMAKE_ARGS = "-DCMAKE_PREFIX_PATH=$prefix -DPython3_ROOT_DIR=$prefix"

Invoke-Step { & $python -m build --wheel --no-isolation --outdir dist . }

# Repair. OCC DLLs (TK*.dll) are shipped by the separate netgen-occt wheel and
# pre-loaded at run time, so exclude them from vendoring.
New-Item -ItemType Directory -Force -Path wheelhouse | Out-Null
Get-ChildItem dist\*.whl | ForEach-Object {
    Invoke-Step { & $python -m delvewheel repair --ignore-existing --exclude "TK*.dll" -w wheelhouse $_.FullName }
}

# the same wheel must work with every supported CPython
$wheel = (Get-ChildItem wheelhouse\netgen_mesher*-cp312-abi3-*.whl).FullName
foreach ($testdir in @("C:\Python312", "C:\Python313", "C:\Python314", "C:\Python315")) {
    $testpython = Join-Path $testdir "python.exe"
    if (-not (Test-Path $testpython)) { continue }
    Invoke-Step { & $testpython -m pip install --force-reinstall $wheel }
    Invoke-Step { & $testpython -c "import sys, netgen, netgen.occ, netgen.meshing; print(sys.version, netgen.__version__, netgen.config.PYTHON_STABLE_ABI)" }
}

# NETGEN_SKIP_UPLOAD: set by the ngsolve pip build, which uploads netgen together with ngsolve
if (-not $env:NETGEN_SKIP_UPLOAD) {
    # Upgrade twine together with the transitive deps that tend to be stale on the
    # runner (requests-toolbelt importing a urllib3 module removed in urllib3 2.x).
    Invoke-Step { & $python -m pip install -U twine requests-toolbelt urllib3 }
    Invoke-Step { & $python -m twine upload --skip-existing wheelhouse\*.whl }
}
