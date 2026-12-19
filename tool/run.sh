#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <proteomes.tar> <out.tsv> <threads>" >&2
    exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="${SCRIPT_DIR}/bin/ortholoom"

if [[ ! -x "${BIN}" ]]; then
    echo "Error: binary not found at ${BIN}; run build.sh first." >&2
    exit 1
fi

exec "${BIN}" "$1" "$2" "$3"
