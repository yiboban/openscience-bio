#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
sudo install -m 0755 "$SCRIPT_DIR/boltzgen.py" /usr/local/bin/boltzgen
sudo install -m 0755 "$SCRIPT_DIR/boltzgen_verify.py" /usr/local/bin/boltzgen-verify
sudo mkdir -p /usr/local/share/boltzgen-sim
echo "[OK] Installed /usr/local/bin/boltzgen and /usr/local/bin/boltzgen-verify"
echo "Note: Optionally place a reference PDB at /usr/local/share/boltzgen-sim/5JDS_template.pdb (or pass any target PDB in YAML)."
