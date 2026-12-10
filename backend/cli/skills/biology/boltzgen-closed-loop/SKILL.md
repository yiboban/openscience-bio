---
name: boltzgen-closed-loop
description: Run a closed-loop multi-round BoltzGen binder design campaign (`boltzgen check` -> `boltzgen run` -> `boltzgen-verify`) with L0-L4 verification, deterministic failure-to-knob diagnosis, iterative YAML refinement, and standardized DPO/RFT trajectory logging. Works identically on real GPU BoltzGen and the local drop-in CPU simulator.
summary: "Closed-loop BoltzGen binder design: YAML -> check -> run -> L0-L4 verify & diagnose -> rewrite YAML -> converge + trajectory_pairs.jsonl."
category: biology
tags:
  - protein-design
  - antibody-design
  - boltzgen
  - closed-loop
  - verification
role: workflow
license: MIT
metadata:
  skill-author: Local Science Agent Extension
  version: 1.0.0
---

# BoltzGen Closed-Loop Binder Design

Use this workflow to run an autonomous multi-round **Design -> Verify -> Diagnose -> Rewrite YAML -> Redesign** campaign using the local `boltzgen` CLI and the `boltzgen-verify` L0–L4 diagnostic engine.

## Rules
1. **Transparency**: Inspect `run_metadata.json` (`engine` field) and explicitly report whether the run executed on `boltzgen-sim-v1` (local CPU drop-in simulator) or real GPU BoltzGen. Never claim simulated metrics are experimental validation.
2. **File-tool hygiene**: Always create/edit YAML specs and plotting scripts with `write` / `edit`, and inspect JSON/reports with `read`. Never use `bash` with `sed`/`cat <<EOF` to edit files.
3. **Decouple compute from plotting**: `boltzgen` and `boltzgen-verify` emit structured `.csv`, `round<N>_diagnosis.json`, and `trajectory_pairs.jsonl`. Write a lightweight separate script (`plot_campaign.py`) that reads only those JSON/JSONL/PAE files to draw figures (~1 s).

## Closed-Loop Protocol (2–3 Rounds)

### Step 0: Prepare clean target PDB
Ensure a clean target chain PDB (e.g. `PDL1_chainA.pdb`, ATOM records only, no water/HETATM) exists in the session workspace.

### Step 1: Author Round 1 YAML (`round1_spec.yaml`) and check
Write a valid BoltzGen YAML spec using `write`:
```yaml
entities:
  - file:
      path: PDL1_chainA.pdb
      include:
        - chain:
            id: A
      binding_types:
        - chain:
            id: A
            binding: 56,61,113,115,123
  - protein:
      id: B
      sequence: 70..110
```
Validate before running:
```bash
boltzgen check round1_spec.yaml
```

### Step 2: Execute BoltzGen + L0–L4 Verifier
```bash
boltzgen run round1_spec.yaml --output round1_out --protocol nanobody-anything --num_designs 6 --budget 2
boltzgen-verify round1_out --hotspots A:56,61,113,115,123 --round 1 --out round1_diagnosis.json --trajectory trajectory_pairs.jsonl
```

### Step 3: Read `round1_diagnosis.json` and apply targeted knobs
Use `read` to inspect `round1_diagnosis.json`. Look specifically at:
- `summary` (`pass_rate`, `best_reward_S`, `best_iptm`, `best_ipsae`, `best_chai1_iptm`, `best_hotspot_coverage`, `best_dev_score`)
- `failures` (each gives `dimension`, `evidence`, `physical_cause`, and concrete `candidate_knobs`)
- `batch_contrastive_diff` (what separates Top vs Bottom designs)

Translate the diagnosed failures into **Round 2 YAML (`round2_spec.yaml`) and CLI knobs**:
- If `epitope_targeting` failed (off-target decoy contacts reported at e.g. `A:90..98`): add `not_binding: 90..98` under `binding_types` AND pass `--filter_binding_site`.
- If `binding_confidence` failed: increase `--num_designs` (e.g. `24`–`48`), `--budget 5`, and consider `--protocol protein-anything` (with `sequence: 65..95`) or `scaffold: custom`.
- If `developability_ptm` failed: pass `--omit_aas C,M,N` (or `C,M`) to suppress CDR oxidation/glycosylation/deamidation liabilities.

Repeat `boltzgen check` -> `boltzgen run` -> `boltzgen-verify --round 2` (and Round 3 if needed until `all_gates_passed >= 1` or 3 rounds complete).

### Step 4: Visualize convergence & deliver final report
1. Write a lightweight script `plot_campaign.py` reading `round*_diagnosis.json`, `trajectory_pairs.jsonl`, and `round<best>/pae_matrices/<best_id>_pae.json` to render a crisp 2x2 figure `campaign_dashboard.png`:
   - Panel A: Round-over-round progression of `best_iptm`, `best_ipsae`, `best_chai1_iptm`, and `reward_S`
   - Panel B: Target hotspot minimum distances across rounds (comparing Round 1 vs Final winner)
   - Panel C: Best candidate Target x Binder PAE heatmap
   - Panel D: Multi-objective scatter (`ipSAE` vs `dev_score`, colored by round, highlighting L0–L4 passing winners)
2. Inspect `campaign_dashboard.png` with `read` (at most 2 passes; ensure dark-cell text contrast and no label overlap).
3. Write `campaign_report.md` summarizing: round-by-round causal table (`Failure -> Knob Applied -> Metric Delta`), winning candidate sequence/scores/PDB path for 3D Mol* viewing, and summary of preference pairs saved in `trajectory_pairs.jsonl`.
