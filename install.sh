#!/usr/bin/env bash
# =============================================================================
# IARM-GeoGridInterface - build and install script for Linux
#
# Usage:
#   ./install.sh [options]
#
# Options:
#   --deps            install the system dependencies first (needs sudo;
#                     supports apt (Debian/Ubuntu) and dnf (Fedora/RHEL))
#   --prefix DIR      install the executable in DIR/bin (default: no install,
#                     the executable stays in ./build)
#   --debug           build with debug symbols instead of the optimised build
#   --test            run the quick regression test after the build
#   -h, --help        show this help
#
# Examples:
#   ./install.sh --deps --test                 # fresh Ubuntu machine
#   ./install.sh --prefix "$HOME/.local"       # puts IARM_TurbGrid in ~/.local/bin
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="$ROOT_DIR/build"

INSTALL_DEPS=0
PREFIX=""
BUILD_TYPE="Release"
RUN_TEST=0

usage() { sed -n '2,20p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        --deps)    INSTALL_DEPS=1 ;;
        --prefix)  PREFIX="${2:?--prefix needs a directory}"; shift ;;
        --debug)   BUILD_TYPE="Debug" ;;
        --test)    RUN_TEST=1 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage; exit 1 ;;
    esac
    shift
done

# -----------------------------------------------------------------------------
# 1. System dependencies: a C++17 compiler, CMake >= 3.10 and the gmsh
#    executable (gmsh is called at run time, its library is not needed).
# -----------------------------------------------------------------------------
if [[ $INSTALL_DEPS -eq 1 ]]; then
    echo "==> Installing dependencies"
    SUDO=""
    [[ $(id -u) -ne 0 ]] && SUDO="sudo"
    if command -v apt-get >/dev/null 2>&1; then
        $SUDO apt-get update
        $SUDO apt-get install -y build-essential cmake gmsh
    elif command -v dnf >/dev/null 2>&1; then
        $SUDO dnf install -y gcc-c++ make cmake gmsh
    else
        echo "Unsupported package manager: install a C++17 compiler, CMake and gmsh by hand." >&2
        echo "gmsh binaries are also available at https://gmsh.info" >&2
        exit 1
    fi
fi

# Check the tools we need
missing=0
for tool in cmake c++; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: '$tool' not found (run ./install.sh --deps or install it by hand)." >&2
        missing=1
    fi
done
[[ $missing -eq 1 ]] && exit 1

if command -v gmsh >/dev/null 2>&1; then
    echo "==> gmsh found: $(command -v gmsh) (version $(gmsh --version 2>&1 | tail -n 1))"
else
    echo "WARNING: gmsh not found in PATH. IARM_TurbGrid needs it at run time:"
    echo "         install it (./install.sh --deps) or set gmsh_executable in the config file."
fi

# -----------------------------------------------------------------------------
# 2. Configure and build
# -----------------------------------------------------------------------------
echo "==> Configuring ($BUILD_TYPE)"
CMAKE_ARGS=(-S "$ROOT_DIR" -B "$BUILD_DIR" -DCMAKE_BUILD_TYPE="$BUILD_TYPE")
[[ -n "$PREFIX" ]] && CMAKE_ARGS+=(-DCMAKE_INSTALL_PREFIX="$PREFIX")
cmake "${CMAKE_ARGS[@]}"

echo "==> Building"
cmake --build "$BUILD_DIR" --parallel "$(nproc 2>/dev/null || echo 2)"

# -----------------------------------------------------------------------------
# 3. Optional install
# -----------------------------------------------------------------------------
if [[ -n "$PREFIX" ]]; then
    echo "==> Installing in $PREFIX/bin"
    cmake --install "$BUILD_DIR"
    case ":$PATH:" in
        *":$PREFIX/bin:"*) ;;
        *) echo "NOTE: add $PREFIX/bin to your PATH, e.g. in ~/.bashrc:"
           echo "      export PATH=\"$PREFIX/bin:\$PATH\"" ;;
    esac
fi

echo "==> Done: $BUILD_DIR/IARM_TurbGrid"

# -----------------------------------------------------------------------------
# 4. Optional quick test
# -----------------------------------------------------------------------------
if [[ $RUN_TEST -eq 1 ]]; then
    echo "==> Running the quick test (about 2 minutes)"
    IARM_BIN="$BUILD_DIR/IARM_TurbGrid" "$ROOT_DIR/tutorials/run_tests.sh"
fi
