# OpenScience Secondary Development (Protein/Antibody & BoltzGen Extension)

This fork extends `synthetic-sciences/openscience` (base commit `c3aacb5`) for **DeepSeek V4.1 Flash**, **WSL2 + `bubblewrap` sandboxing**, and **closed-loop BoltzGen protein/nanobody binder design**.

## Summary of Changes

1. **DeepSeek V4.1 Flash Support & Thinking-Mode Fix**
   - `frontend/workspace/src/context/model-catalog.ts`: exposed `deepseek/deepseek-flash` in `FRONTIER_MODELS`.
   - `.openscience/openscience.jsonc`: set default model to `deepseek/deepseek-flash`.
   - `backend/cli/src/provider/transform.ts`: added a guard in `normalizeMessages()` so synthetic `/skill` tool-call assistant messages include a `reasoning` part required by DeepSeek thinking-mode API (`HTTP 400 reasoning_content` fix).
2. **Sandbox & Network Reliability (Linux / WSL2)**
   - `backend/cli/src/tool/network-commands.ts`: strip surrounding single/double quotes in `hostOf()` so quoted `curl`/`wget`/`git` URLs resolve hostnames properly instead of failing with `Enter a fully qualified hostname`.
   - `backend/cli/src/sandbox/sandbox.ts`: mount `/etc/pip.conf` and `/etc/uv` read-only into `bubblewrap` for domestic PyPI mirror speed.
   - `backend/cli/src/science/kernel/environment-manager.ts`: mapped `conda-forge` and `bioconda` channels to Tsinghua TUNA mirrors.
   - `backend/cli/src/permission/shell-risk.ts`: allow sandbox-confined workspace `.venv/bin/python` (excluding `-m pip/uv/venv`), `boltzgen`, and `boltzgen-verify` as `contained` under `Ask risky` mode.
3. **Scientific Workflow Decoupling & Tool Discipline**
   - `backend/cli/src/agent/prompt/science.txt`: enforce decoupling heavy computation (`.json`/`.csv`) from lightweight plotting/report rendering, final numeric consistency, and bounded figure-polishing passes.
   - `backend/cli/src/agent/prompt/default.txt`: strictly enforce `read`/`edit`/`write`/`glob`/`grep` over `bash` (`sed`/`awk`/`cat`).
4. **3D Molecular Viewer (Mol\*) UI Fixes**
   - `frontend/workspace/src/science/renderers/molecular/ProteinStructure.tsx`: moved `molecular-selection` badge into the `molecular-controls` flex-wrap container to eliminate overlap with wrapped buttons, and stripped Mol\* HTML tags (`<small>`) from `stats.label`.
5. **BoltzGen Closed-Loop Skill & Local Verifier**
   - `backend/cli/skills/biology/boltzgen-closed-loop/SKILL.md`: end-to-end closed-loop YAML → `check` → `run` → `boltzgen-verify` → diagnose → rewrite YAML workflow.
   - `tools/boltzgen-sim/`: drop-in CPU `boltzgen` CLI simulator and L0–L4 `boltzgen-verify` diagnostic & DPO preference-pair logger.

## Setup (No Keys Committed)
- Configure your LLM API key locally in `~/.openscience/auth.json` (or via Settings → Models).
- Optionally connect Tamarind Bio MCP (`https://mcp.tamarind.bio/mcp` with `X-API-Key`) via Settings → Connectors for cloud GPU BoltzGen runs.
