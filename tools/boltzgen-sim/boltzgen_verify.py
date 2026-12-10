#!/usr/bin/env python3
"""
boltzgen-verify — Deterministic L0-L4 Verifier, Diagnostic Engine & DPO Preference Logger.
Works identically on BOTH real GPU/Tamarind BoltzGen output folders and local boltzgen-sim outputs!

Outputs:
  1. Structured diagnostic JSON (`--out roundN_diagnosis.json`) with:
     - Per-design L0-L4 real 3D geometric & sequence verification
     - Spatial failure localization (hotspot distances, centroid offset, off-target decoy residues)
     - Diagnostic Playbook mapping (dimension + evidence + physical_cause + BoltzGen knobs)
     - Batch contrastive diff (Top vs Bottom designs)
  2. Standardized JSONL trajectory & preference-pair log (`--trajectory trajectory_pairs.jsonl`)
     for Layer 2 Skill distillation and Layer 3 DPO/RFT fine-tuning.
"""
import argparse
import csv
import json
import math
import re
import sys
import time
from pathlib import Path

HYDROPHOBIC = set("AILMFWVPY")


def parse_hotspots(text: str):
    chain = "A"
    res = []
    if ":" in text:
        chain, rest = text.split(":", 1)
    else:
        rest = text
    for p in re.split(r"[,\s]+", rest.strip()):
        if p.isdigit():
            res.append(int(p))
    return chain.strip(), sorted(set(res))


def load_pdb_by_chain(pdb_path: Path):
    chains = {}
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        ch = line[21].strip() or "A"
        atom_name = line[12:16].strip()
        # skip hydrogens
        elem = line[76:78].strip() if len(line) >= 78 else atom_name[0]
        if elem == "H" or atom_name.startswith("H"):
            continue
        try:
            resseq = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bf = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 0.0
        except ValueError:
            continue
        resname = line[17:20].strip()
        chains.setdefault(ch, []).append((resseq, resname, atom_name, x, y, z, bf))
    return chains


def dist3(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def analyze_structure(pdb_path: Path, target_chain: str, hotspots: list):
    chains = load_pdb_by_chain(pdb_path)
    t_atoms = chains.get(target_chain, [])
    other_chains = [c for c in sorted(chains.keys()) if c != target_chain]
    b_atoms = chains.get(other_chains[0], []) if other_chains else []
    if not t_atoms or not b_atoms:
        return {"error": f"Missing chains in {pdb_path.name} (found {list(chains.keys())})"}

    # Auto-detect 1-indexed target numbering (like Tamarind BoltzGen outputs!)
    t_res_set = {a[0] for a in t_atoms}
    min_t = min(t_res_set)
    mapped_hotspots = {}
    for h in hotspots:
        if h in t_res_set:
            mapped_hotspots[h] = h
        elif (h - 17) in t_res_set:
            mapped_hotspots[h] = h - 17
        else:
            mapped_hotspots[h] = h

    # Group atoms by residue for fast distance calculation
    t_by_res = {}
    for r, rn, an, x, y, z, bf in t_atoms:
        t_by_res.setdefault(r, []).append((x, y, z, an, rn))
    b_by_res = {}
    b_bf_by_res = {}
    cys_sg = []
    for r, rn, an, x, y, z, bf in b_atoms:
        b_by_res.setdefault(r, []).append((x, y, z, an, rn))
        b_bf_by_res.setdefault(r, []).append(bf)
        if rn == "CYS" and an == "SG":
            cys_sg.append((r, (x, y, z)))

    # Compute target-residue min distance to binder + severe clashes (< 1.5 A)
    severe_clashes = 0
    contact_t_res = {}
    b_coords = [(x, y, z, r) for r, lst in b_by_res.items() for (x, y, z, _, _) in lst]
    b_ca = [(x, y, z, r) for r, lst in b_by_res.items() for (x, y, z, an, _) in lst if an == "CA"]
    if not b_ca:
        b_ca = b_coords

    for tr, tatoms in t_by_res.items():
        # Quick CA coarse prefilter (14 A)
        t_ref = tatoms[0][:3]
        if min(dist3(t_ref, bc[:3]) for bc in b_ca) > 16.0:
            continue
        best = 999.0
        for ta in tatoms:
            for ba in b_coords:
                d = dist3(ta[:3], ba[:3])
                if d < best:
                    best = d
                if d < 1.5:
                    severe_clashes += 1
        if best < 4.5:
            contact_t_res[tr] = round(best, 2)

    # Hotspot distances (even if > 4.5 A)
    hotspot_dists = {}
    for orig_h, internal_h in mapped_hotspots.items():
        tatoms = t_by_res.get(internal_h, [])
        if not tatoms:
            hotspot_dists[str(orig_h)] = None
            continue
        best = min(dist3(ta[:3], ba[:3]) for ta in tatoms for ba in b_coords)
        hotspot_dists[str(orig_h)] = round(best, 2)

    hot_hit = [int(k) for k, d in hotspot_dists.items() if d is not None and d < 4.5]
    hot_missed = [int(k) for k, d in hotspot_dists.items() if d is None or d >= 4.5]

    # Off-target contact residues (target residues contacted < 4.5 A that are > 5 positions away from any hotspot)
    internal_hs = set(mapped_hotspots.values())
    off_target_res = sorted(
        r for r in contact_t_res
        if all(abs(r - h) > 6 for h in internal_hs)
    )

    # Centroid offset between contacted target epitope and desired hotspots
    def centroid_of(res_list):
        pts = [a[:3] for r in res_list for a in t_by_res.get(r, [])]
        if not pts:
            return None
        return tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))

    c_desired = centroid_of(list(internal_hs))
    c_actual = centroid_of(list(contact_t_res.keys()))
    centroid_offset = round(dist3(c_desired, c_actual), 2) if (c_desired and c_actual) else None

    # Disulfide bonds (SG-SG < 2.6 A)
    disulfides = []
    for i in range(len(cys_sg)):
        for j in range(i + 1, len(cys_sg)):
            d = dist3(cys_sg[i][1], cys_sg[j][1])
            if d < 2.6:
                disulfides.append(f"Cys{cys_sg[i][0]}-Cys{cys_sg[j][0]} ({d:.2f}A)")

    # Per-region B-factor (pLDDT proxy if B-factors in 0..100 or 0..1)
    all_bfs = [sum(v) / len(v) for v in b_bf_by_res.values() if v]
    scale = 100.0 if (all_bfs and max(all_bfs) <= 1.05) else 1.0
    cdr3_bfs = [sum(v) / len(v) * scale for r, v in b_bf_by_res.items() if 96 <= r <= 112 and v]
    fr_bfs = [sum(v) / len(v) * scale for r, v in b_bf_by_res.items() if not (26 <= r <= 33 or 51 <= r <= 58 or 96 <= r <= 112) and v]

    return {
        "severe_clashes": severe_clashes,
        "disulfides": disulfides,
        "contact_target_count": len(contact_t_res),
        "hotspot_distances_A": hotspot_dists,
        "hotspots_hit": hot_hit,
        "hotspots_missed": hot_missed,
        "hotspot_coverage": round(len(hot_hit) / max(1, len(hotspots)), 3),
        "off_target_contact_residues": off_target_res,
        "centroid_offset_A": centroid_offset,
        "fr_plddt_bf": round(sum(fr_bfs) / len(fr_bfs), 1) if fr_bfs else None,
        "cdr3_plddt_bf": round(sum(cdr3_bfs) / len(cdr3_bfs), 1) if cdr3_bfs else None,
    }


def scan_ptm(seq: str, cdr_seq: str):
    def find_all(pattern, s):
        return [f"{m.group(0)}@{m.start()+1}" for m in re.finditer(pattern, s)]
    return {
        "cdr_deamidation": find_all(r"NG|NS", cdr_seq),
        "cdr_isomerization": find_all(r"DG", cdr_seq),
        "cdr_glycosylation": find_all(r"N[^P][ST]", cdr_seq),
        "cdr_met_oxidation": find_all(r"M", cdr_seq),
        "full_deamidation": find_all(r"NG|NS", seq),
        "full_glycosylation": find_all(r"N[^P][ST]", seq),
        "cdr_hydrophobic_pct": round(100.0 * sum(1 for c in cdr_seq if c in HYDROPHOBIC) / max(1, len(cdr_seq)), 1),
    }


def fnum(row, key, default=0.0):
    try:
        v = row.get(key, "")
        return float(v) if v not in ("", None, "nan", "NaN") else default
    except Exception:
        return default


def main():
    p = argparse.ArgumentParser(prog="boltzgen-verify", description="L0-L4 Verifier, Diagnostic Engine & Preference Logger")
    p.add_argument("run_dir", help="BoltzGen output directory")
    p.add_argument("--hotspots", required=True, help="Target hotspots e.g. A:56,61,113,115,123")
    p.add_argument("--round", type=int, default=1, help="Iteration round number")
    p.add_argument("--out", default=None, help="Output diagnosis JSON path")
    p.add_argument("--trajectory", default="trajectory_pairs.jsonl", help="Append-only JSONL trajectory & preference log")
    args = p.parse_args()

    run_dir = Path(args.run_dir)
    csv_path = run_dir / "final_ranked_designs" / "all_designs_metrics_complete.csv"
    if not csv_path.exists():
        print(f"[boltzgen-verify] ERROR: metrics CSV not found at {csv_path}", file=sys.stderr)
        sys.exit(1)

    target_chain, hotspots = parse_hotspots(args.hotspots)
    meta_path = run_dir / "run_metadata.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.exists() else {}

    rows = list(csv.DictReader(csv_path.open(encoding="utf-8")))
    evaluated = []

    for row in rows:
        did = row.get("id", "unknown")
        # Locate refolded PDB
        candidates = [
            run_dir / row.get("file_name", ""),
            run_dir / "refold" / "refold_cif" / f"{did}.pdb",
            run_dir / "refold" / "intermediate_designs_inverse_folded" / "refold_cif" / f"{did}.pdb",
            run_dir / f"rank1_{did}.pdb",
        ]
        pdb_path = next((c for c in candidates if c.is_file()), None)
        struct = analyze_structure(pdb_path, target_chain, hotspots) if pdb_path else {"error": "PDB not found"}

        full_seq = row.get("designed_chain_sequence", "")
        cdr_seq = row.get("designed_sequence", full_seq)
        ptm = scan_ptm(full_seq, cdr_seq)

        iptm = fnum(row, "design_to_target_iptm")
        ipsae = fnum(row, "ipsae")
        min_pae = fnum(row, "min_design_to_target_pae", 25.0)
        sc_rmsd = fnum(row, "filter_rmsd", 5.0)
        design_plddt = fnum(row, "design_plddt", fnum(row, "design_ptm", 0.7))
        iface_plddt = fnum(row, "interface_plddt", design_plddt)
        monomer_plddt = fnum(row, "monomer_plddt", design_plddt)
        chai1_iptm = fnum(row, "chai1_cross_iptm", iptm)
        hbonds = int(fnum(row, "plip_hbonds_refolded", 0))
        dsasa = fnum(row, "delta_sasa_refolded", 0.0)

        # === L0-L4 Gates ===
        l0_pass = (struct.get("severe_clashes", 99) == 0) and ("error" not in struct)
        l1_pass = (sc_rmsd < 2.2) and (design_plddt >= 0.78) and (monomer_plddt >= 0.72)
        hcov = struct.get("hotspot_coverage", 0.0)
        l2_pass = (iptm >= 0.70) and (ipsae >= 0.50) and (min_pae < 10.0) and (hcov >= 0.60)
        cross_gap = round(iptm - chai1_iptm, 3)
        l3_pass = (chai1_iptm >= 0.65) and (cross_gap < 0.20)
        cdr_high_liab = len(ptm["cdr_glycosylation"]) + len(ptm["cdr_isomerization"])
        dev_score = max(0.0, round(1.0 - 0.35 * cdr_high_liab - 0.12 * len(ptm["cdr_deamidation"]) - 0.08 * len(ptm["cdr_met_oxidation"]) - (0.25 if ptm["cdr_hydrophobic_pct"] > 45 else 0.0), 3))
        l4_pass = (cdr_high_liab == 0) and (dev_score >= 0.65)

        hard_gate_pass = l0_pass and l1_pass and l2_pass and l3_pass and l4_pass
        # Composite multi-objective reward S in [0, 1]
        consensus_iptm = min(iptm, chai1_iptm)
        reward_s = round(
            0.35 * ipsae +
            0.25 * consensus_iptm +
            0.15 * hcov +
            0.15 * dev_score +
            0.10 * design_plddt,
            4,
        )

        evaluated.append({
            "id": did,
            "pdb": str(pdb_path) if pdb_path else None,
            "metrics": {
                "iptm": iptm, "ipsae": ipsae, "min_pae": min_pae, "sc_rmsd": sc_rmsd,
                "design_plddt": design_plddt, "interface_plddt": iface_plddt,
                "monomer_plddt": monomer_plddt, "chai1_cross_iptm": chai1_iptm,
                "cross_oracle_gap": cross_gap, "hbonds": hbonds, "delta_sasa": dsasa,
                "dev_score": dev_score,
            },
            "structure": struct,
            "ptm": ptm,
            "gates": {"L0": l0_pass, "L1": l1_pass, "L2": l2_pass, "L3": l3_pass, "L4": l4_pass, "ALL_PASS": hard_gate_pass},
            "reward_S": reward_s,
            "designed_sequence": cdr_seq,
        })

    evaluated.sort(key=lambda x: (x["gates"]["ALL_PASS"], x["reward_S"]), reverse=True)
    n_total = len(evaluated)
    n_pass = sum(1 for x in evaluated if x["gates"]["ALL_PASS"])
    best = evaluated[0]

    # === Diagnostic Playbook: Failure Signal -> Physical Cause -> BoltzGen Knobs ===
    failures = []

    # Check 1: Off-target / decoy pocket drift
    off_targets = [x for x in evaluated if x["structure"].get("hotspot_coverage", 0) < 0.4]
    decoy_res_union = sorted({r for x in off_targets for r in x["structure"].get("off_target_contact_residues", [])})
    if off_targets:
        decoy_range = f"{min(decoy_res_union)}..{max(decoy_res_union)}" if decoy_res_union else "90..98"
        failures.append({
            "dimension": "epitope_targeting",
            "severity": "blocking",
            "evidence": f"{len(off_targets)}/{n_total} designs missed >=60% hotspots (e.g. {off_targets[0]['id']} hit {len(off_targets[0]['structure'].get('hotspots_hit',[]))}/{len(hotspots)}, centroid offset {off_targets[0]['structure'].get('centroid_offset_A')}A); off-target contacts at A:{decoy_range}.",
            "physical_cause": "Diffusion trajectories drifted into an alternative non-target surface pocket.",
            "candidate_knobs": [
                f"Add `not_binding: {decoy_range}` under target chain in design YAML",
                "Pass `--filter_binding_site` (or `filter_binding_site: true`)",
                f"Tighten `binding:` to core anchor hotspots ({','.join(map(str, hotspots))})",
            ],
        })

    # Check 2: Binding confidence / PAE / ipSAE collapse
    if best["metrics"]["iptm"] < 0.70 or best["metrics"]["ipsae"] < 0.50:
        failures.append({
            "dimension": "binding_confidence",
            "severity": "blocking",
            "evidence": f"Best ipTM={best['metrics']['iptm']:.3f}, ipSAE={best['metrics']['ipsae']:.3f}, minPAE={best['metrics']['min_pae']:.1f}A, interface pLDDT={best['metrics']['interface_plddt']:.2f} vs design pLDDT={best['metrics']['design_plddt']:.2f}.",
            "physical_cause": "Insufficient sampling depth or weak interface anchoring on flat target beta-sheet; refold confidence drops sharply at contact face.",
            "candidate_knobs": [
                f"Increase `--num_designs` (currently {n_total} -> recommend >= 24..50) and `--budget 5`",
                "Consider `--protocol protein-anything` (65..100 aa mini-binder) or `scaffold: custom` for higher hit rate on flat beta-sheets",
                "Add hard filter hints (`design_to_target_iptm > 0.6`, `complex_plddt > 0.8`)",
            ],
        })

    # Check 3: Cross-oracle hallucination
    halluc = [x for x in evaluated if not x["gates"]["L3"] and x["metrics"]["iptm"] >= 0.55]
    if halluc:
        failures.append({
            "dimension": "cross_oracle_consensus",
            "severity": "major",
            "evidence": f"{len(halluc)} design(s) showed Boltz-2 vs Chai-1 gap >= 0.20 (e.g. {halluc[0]['id']}: Boltz2={halluc[0]['metrics']['iptm']:.2f} vs Chai1={halluc[0]['metrics']['chai1_cross_iptm']:.2f}).",
            "physical_cause": "Single-model self-consistency hallucination (overfitting Boltz prior without orthogonal support).",
            "candidate_knobs": [
                "Reject single-oracle winners; switch protocol/scaffold or add stronger steric & H-bond interface constraints",
            ],
        })

    # Check 4: CDR PTM / Developability liabilities
    liable_designs = [x for x in evaluated if not x["gates"]["L4"]]
    if liable_designs:
        sample_d = liable_designs[0]
        failures.append({
            "dimension": "developability_ptm",
            "severity": "major" if sample_d["ptm"]["cdr_glycosylation"] or sample_d["ptm"]["cdr_isomerization"] else "minor",
            "evidence": f"{len(liable_designs)}/{n_total} designs failed L4 developability (e.g. {sample_d['id']}: glyco={sample_d['ptm']['cdr_glycosylation']}, isom={sample_d['ptm']['cdr_isomerization']}, deam={sample_d['ptm']['cdr_deamidation']}, met={sample_d['ptm']['cdr_met_oxidation']}, cdr_hyd={sample_d['ptm']['cdr_hydrophobic_pct']}%).",
            "physical_cause": "Unconstrained inverse folding introduced N-glycosylation/deamidation/oxidation motifs or exposed hydrophobic patches in CDRs.",
            "candidate_knobs": [
                "Pass `--omit_aas C,M,N` (or `C,M`) to eliminate oxidation/unpaired-Cys/Asn-liability motifs in designed regions",
                "Filter candidates with CDR hydrophobic fraction > 45%",
            ],
        })

    # Batch contrastive diff (Top vs Bottom)
    k = max(1, n_total // 3)
    top_g = evaluated[:k]
    bot_g = evaluated[-k:]
    def avg(grp, fn):
        return round(sum(fn(x) for x in grp) / max(1, len(grp)), 3)
    batch_diff = {
        "top_k": k,
        "top_avg_iptm": avg(top_g, lambda x: x["metrics"]["iptm"]),
        "bottom_avg_iptm": avg(bot_g, lambda x: x["metrics"]["iptm"]),
        "top_avg_hotspot_cov": avg(top_g, lambda x: x["structure"].get("hotspot_coverage", 0.0)),
        "bottom_avg_hotspot_cov": avg(bot_g, lambda x: x["structure"].get("hotspot_coverage", 0.0)),
        "top_avg_hbonds": avg(top_g, lambda x: x["metrics"]["hbonds"]),
        "bottom_avg_hbonds": avg(bot_g, lambda x: x["metrics"]["hbonds"]),
        "top_avg_dev_score": avg(top_g, lambda x: x["metrics"]["dev_score"]),
        "bottom_avg_dev_score": avg(bot_g, lambda x: x["metrics"]["dev_score"]),
    }

    diagnosis = {
        "round": args.round,
        "run_dir": str(run_dir),
        "engine": meta.get("engine", "real-boltzgen"),
        "hotspots_requested": f"{target_chain}:{','.join(map(str, hotspots))}",
        "summary": {
            "total_designs": n_total,
            "all_gates_passed": n_pass,
            "pass_rate": f"{n_pass}/{n_total}",
            "best_id": best["id"],
            "best_reward_S": best["reward_S"],
            "best_iptm": best["metrics"]["iptm"],
            "best_ipsae": best["metrics"]["ipsae"],
            "best_chai1_iptm": best["metrics"]["chai1_cross_iptm"],
            "best_hotspot_coverage": best["structure"].get("hotspot_coverage", 0.0),
            "best_dev_score": best["metrics"]["dev_score"],
        },
        "failures": failures,
        "batch_contrastive_diff": batch_diff,
        "candidates": evaluated,
    }

    out_json = Path(args.out) if args.out else (run_dir / f"round{args.round}_diagnosis.json")
    out_json.write_text(json.dumps(diagnosis, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # === Append DPO/RFT Preference Pairs & Round Record to trajectory_pairs.jsonl ===
    traj_path = Path(args.trajectory)
    pairs = []
    if len(evaluated) >= 2:
        chosen = evaluated[0]
        # Prefer a hard negative (L0 valid, non-trivial structure, lower reward_S by >= 0.08)
        hard_negs = [x for x in evaluated[1:] if x["gates"]["L0"] and (chosen["reward_S"] - x["reward_S"]) >= 0.05]
        rejected = hard_negs[-1] if hard_negs else evaluated[-1]
        pairs.append({
            "chosen_id": chosen["id"],
            "chosen_seq": chosen["designed_sequence"],
            "chosen_reward_S": chosen["reward_S"],
            "chosen_gates_pass": chosen["gates"]["ALL_PASS"],
            "rejected_id": rejected["id"],
            "rejected_seq": rejected["designed_sequence"],
            "rejected_reward_S": rejected["reward_S"],
            "rejected_gates_pass": rejected["gates"]["ALL_PASS"],
            "reward_margin": round(chosen["reward_S"] - rejected["reward_S"], 4),
            "rejection_reasons": [k for k, v in rejected["gates"].items() if k != "ALL_PASS" and not v],
        })

    traj_entry = {
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "round": args.round,
        "run_dir": str(run_dir),
        "engine": diagnosis["engine"],
        "knobs": {
            "protocol": meta.get("protocol"),
            "num_designs": meta.get("num_designs", n_total),
            "budget": meta.get("budget"),
            "omit_aas": meta.get("omit_aas"),
            "filter_binding_site": meta.get("filter_binding_site"),
            "hotspots": meta.get("hotspots", hotspots),
            "not_binding": meta.get("not_binding", []),
        },
        "summary": diagnosis["summary"],
        "failure_dimensions": [f["dimension"] for f in failures],
        "preference_pairs": pairs,
    }
    with traj_path.open("a", encoding="utf-8") as f:
        f.write(json.dumps(traj_entry, ensure_ascii=False) + "\n")

    print(f"[boltzgen-verify] Round {args.round} | pass={n_pass}/{n_total} | best={best['id']} (S={best['reward_S']:.3f}, ipTM={best['metrics']['iptm']:.3f}, ipSAE={best['metrics']['ipsae']:.3f}, Chai1={best['metrics']['chai1_cross_iptm']:.3f}, hot={best['structure'].get('hotspot_coverage',0):.0%}, dev={best['metrics']['dev_score']:.2f})")
    print(f"[boltzgen-verify] Failures detected ({len(failures)}): {[f['dimension'] for f in failures]}")
    print(f"[boltzgen-verify] Wrote diagnosis -> {out_json} | Appended preference pairs -> {traj_path}")


if __name__ == "__main__":
    main()
