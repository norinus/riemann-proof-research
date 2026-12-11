#!/usr/bin/env bash
# Local verification only; never interpret absence of a compiler as success.
set -euo pipefail
cd "$(dirname "$0")"
command -v lake >/dev/null || { echo 'Lake/Elan missing' >&2; exit 127; }
lake --version
lake update
lake exe cache get
lake env lean --version
lake env lean ../../lean/Research039.lean
