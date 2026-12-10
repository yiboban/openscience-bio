# BoltzGen Local Drop-in Simulator & L0–L4 Verifier

Drop-in CLI compatible with [HannesStark/boltzgen](https://github.com/HannesStark/boltzgen) for closed-loop Science Agent verification on CPU-only machines.

- `boltzgen.py` → installs to `/usr/local/bin/boltzgen` (`boltzgen check` & `boltzgen run`)
- `boltzgen_verify.py` → installs to `/usr/local/bin/boltzgen-verify` (L0–L4 deterministic verifier + `roundN_diagnosis.json` + DPO `trajectory_pairs.jsonl`, compatible with **both** real GPU/Tamarind BoltzGen outputs and local simulator outputs)

## Install (Linux / WSL2)
```bash
bash tools/boltzgen-sim/install.sh
```

## Switching to Real GPU BoltzGen
Remove `/usr/local/bin/boltzgen` and install real `boltzgen` (or expose it via an out-of-sandbox MCP/HTTP server to prevent agent reward hacking). Keep `boltzgen-verify` and the `boltzgen-closed-loop` OpenScience skill unchanged.
