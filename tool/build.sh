#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="${SCRIPT_DIR}/bin"
mkdir -p "${BUILD_DIR}"

if [[ -x /opt/nbb-agent-env/bin/g++ ]]; then
    CXX=/opt/nbb-agent-env/bin/g++
elif command -v g++ >/dev/null 2>&1; then
    CXX="$(command -v g++)"
else
    echo "Error: g++ not found" >&2
    exit 1
fi

CXXFLAGS=(
    -std=c++17
    -O3
    -DNDEBUG
    -Wall
    -Wextra
    -pthread
)

"${CXX}" "${CXXFLAGS[@]}" \
    "${SCRIPT_DIR}/src/io.cpp" \
    "${SCRIPT_DIR}/src/align.cpp" \
    "${SCRIPT_DIR}/src/graph.cpp" \
    "${SCRIPT_DIR}/src/mcl.cpp" \
    "${SCRIPT_DIR}/src/phylo.cpp" \
    "${SCRIPT_DIR}/src/main.cpp" \
    -o "${BUILD_DIR}/ortholoom"
