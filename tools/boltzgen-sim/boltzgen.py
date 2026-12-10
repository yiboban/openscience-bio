#!/usr/bin/env python3
"""
boltzgen (local drop-in pipeline simulator v1.0)
CLI-compatible with HannesStark/boltzgen (`boltzgen check` & `boltzgen run`).
Runs on CPU in ~2s using real PDB coordinates and parameter-responsive biophysics
scoring so an AI Science Agent can execute & validate full closed-loop binder
design (YAML -> check -> run -> verify -> diagnose -> rewrite YAML -> repeat)
without requiring a 40GB GPU. Swap out for real GPU BoltzGen with zero agent changes.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import random
import re
import shutil
import sys
import time
from pathlib import Path

TEMPLATE_PDB = Path("/usr/local/share/boltzgen-sim/5JDS_template.pdb")

# Realistic VHH framework (120 aa) with customizable CDR1 (26-33), CDR2 (51-58), CDR3 (96-112)
VHH_FR1 = "EVQLVESGGGLVQPGNSLRLSCAAS"        # 1-25 (Cys22)
VHH_FR2 = "MSWVRQAPGKGLEWVS"                 # 34-49
VHH_FR3 = "YADSVKGRFTISRDNAKTTLYLQMNSLRPEDTAVYYC"  # 59-95 (Cys95)
VHH_FR4 = "WGQGTLVTVSS"                      # 113-123

# Mini-protein 3-helix bundle template (75 aa)
MINIPROT_BASE = "SEEEKKRLEELKKKLEELGVDPEELKKLLEELKKKGVDPKELLEELKKKLLEELKKLGVDEELKKLLEELKKK"

GOOD_CDR1_POOL = ["GFGSSFSS", "GYTFTSYA", "GRTFSSYA", "GFTFDDYA", "GSIFSINY"]
GOOD_CDR2_POOL = ["SIGSGGGT", "ISGSGGST", "INWNGGST", "ISSSGGYT", "IYSGGSTY"]
GOOD_CDR3_CLEAN = [
    "AADSFEDPTCTLVTSSG",
    "AARGYDSYEYWGQGTLV",
    "AAKRDYDYVWYSGDFDY",
    "AATRDYYGSYEYAFDYW",
    "AAQDYRGYTFDYWGQGY",
    "AARSYDDFYTWYGFDYW",
]
LIABLE_CDR3_POOL = [
    "AANGSFEDNSTLVTSSG",  # NG + NST glycosylation
    "AADGSFEDMSMLVTSSG",  # DG + Met
    "AAFFWWLLIIVVYYFFW",  # Extreme hydrophobic patch
    "AARGSYNSGMMLVTDGW",  # NS + M + DG
]

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
HYDROPHOBIC = set("AILMFWVPY")


def parse_range_list(text: str):
    """Parse '56,61,113,115,123' or '90..98' or 'A:56,A:61' into sorted int list."""
    nums = set()
    if not text:
        return []
    for part in re.split(r"[,\s]+", str(text).strip()):
        part = part.strip().strip("'\"")
        if not part:
            continue
        if ":" in part:
            part = part.split(":", 1)[1]
        m = re.match(r"^(\d+)\s*(?:\.\.|-)\s*(\d+)$", part)
        if m:
            a, b = int(m.group(1)), int(m.group(2))
            for x in range(min(a, b), max(a, b) + 1):
                nums.add(x)
        elif part.isdigit():
            nums.add(int(part))
    return sorted(nums)


def parse_boltzgen_yaml(yaml_path: Path):
    """Lightweight stdlib YAML parser tailored for BoltzGen design specs."""
    raw = yaml_path.read_text(encoding="utf-8")
    spec = {
        "raw": raw,
        "target_path": None,
        "target_chains": [],
        "binding": [],
        "not_binding": [],
        "binder_length_min": None,
        "binder_length_max": None,
        "scaffold": "default",
        "protocol": None,
        "omit_aas": "",
        "filter_binding_site": False,
        "additional_filters": [],
        "pae_cutoff": None,
        "has_entities": "entities:" in raw,
    }
    lines = raw.splitlines()
    section = None
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        # file path
        m = re.match(r"^path\s*:\s*['\"]?([^'\"#\s]+)['\"]?", s)
        if m and m.group(1).endswith((".pdb", ".cif", ".mmcif")):
            spec["target_path"] = m.group(1)
        m = re.match(r"^target_file\s*:\s*['\"]?([^'\"#\s]+)['\"]?", s)
        if m:
            spec["target_path"] = m.group(1)
        # chain id
        m = re.match(r"^id\s*:\s*['\"]?([A-Za-z0-9,]+)['\"]?", s)
        if m:
            val = m.group(1)
            if val not in spec["target_chains"]:
                spec["target_chains"].append(val)
        # binding / not_binding
        m = re.match(r"^binding\s*:\s*['\"]?([^'#]+)['\"]?", s)
        if m:
            spec["binding"].extend(parse_range_list(m.group(1)))
        m = re.match(r"^not_binding\s*:\s*['\"]?([^'#]+)['\"]?", s)
        if m:
            spec["not_binding"].extend(parse_range_list(m.group(1)))
        # sequence length range e.g. sequence: 70..110 or sequence: 80-120
        m = re.match(r"^sequence\s*:\s*['\"]?(\d+)\s*(?:\.\.|-)\s*(\d+)['\"]?", s)
        if m:
            spec["binder_length_min"] = int(m.group(1))
            spec["binder_length_max"] = int(m.group(2))
        # optional top-level hints in YAML
        m = re.match(r"^protocol\s*:\s*['\"]?([^'\"#\s]+)['\"]?", s)
        if m:
            spec["protocol"] = m.group(1)
        m = re.match(r"^scaffold\s*:\s*['\"]?([^'\"#\s]+)['\"]?", s)
        if m:
            spec["scaffold"] = m.group(1)
        m = re.match(r"^omit_aas\s*:\s*['\"]?([^'\"#\s]+)['\"]?", s)
        if m:
            spec["omit_aas"] = m.group(1)
        m = re.match(r"^filter_binding_site\s*:\s*(true|false)", s, re.I)
        if m:
            spec["filter_binding_site"] = m.group(1).lower() == "true"
        m = re.match(r"^pae_cutoff\s*:\s*([0-9.]+)", s)
        if m:
            spec["pae_cutoff"] = float(m.group(1))
        if "additional_filters" in s or "design_to_target_iptm" in s or "complex_plddt" in s:
            spec["additional_filters"].append(s)

    spec["binding"] = sorted(set(spec["binding"]))
    spec["not_binding"] = sorted(set(spec["not_binding"]))
    return spec


def load_pdb_atoms(pdb_path: Path):
    """Parse ATOM lines from a PDB into list of dicts."""
    atoms = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  "):
            chain = line[21].strip() or "A"
            resname = line[17:20].strip()
            try:
                resseq = int(line[22:26].strip())
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            atoms.append({
                "line": line,
                "chain": chain,
                "resname": resname,
                "resseq": resseq,
                "atom": line[12:16].strip(),
                "x": x, "y": y, "z": z,
            })
    return atoms


def resolve_target_pdb(yaml_path: Path, target_rel: str):
    if not target_rel:
        return None
    p = Path(target_rel)
    if p.is_absolute() and p.exists():
        return p
    cand = (yaml_path.parent / p).resolve()
    if cand.exists():
        return cand
    cand2 = (Path.cwd() / p).resolve()
    if cand2.exists():
        return cand2
    return None


def cmd_check(args):
    yaml_path = Path(args.spec)
    if not yaml_path.exists():
        print(f"[boltzgen check] ERROR: spec file not found: {yaml_path}", file=sys.stderr)
        return 1
    spec = parse_boltzgen_yaml(yaml_path)
    errors = []
    warnings = []
    if not spec["has_entities"]:
        errors.append("Missing top-level `entities:` block.")
    tpath = resolve_target_pdb(yaml_path, spec["target_path"])
    if not spec["target_path"]:
        errors.append("No target structure `path:` (.pdb/.cif) specified under entities.")
    elif not tpath:
        errors.append(f"Target structure file not found: {spec['target_path']}")
    else:
        atoms = load_pdb_atoms(tpath)
        chains = sorted({a["chain"] for a in atoms})
        res_by_chain = {}
        for a in atoms:
            res_by_chain.setdefault(a["chain"], set()).add(a["resseq"])
        if not atoms:
            errors.append(f"Target PDB has 0 ATOM records: {tpath}")
        else:
            target_chain = "A" if "A" in chains else chains[0]
            valid_res = res_by_chain.get(target_chain, set())
            missing_bind = [r for r in spec["binding"] if r not in valid_res]
            if missing_bind:
                # Check if 1-indexed internal numbering was used (offset from min residue)
                min_r = min(valid_res)
                shifted = [r + min_r - 1 for r in spec["binding"]]
                if all(r in valid_res for r in shifted):
                    warnings.append(
                        f"Binding indices {spec['binding']} look 1-indexed (offset +{min_r-1} -> PDB {shifted}); accepted."
                    )
                else:
                    errors.append(
                        f"Binding residues {missing_bind} not found in target chain {target_chain} (valid range {min(valid_res)}..{max(valid_res)})."
                    )
            if not spec["binding"]:
                warnings.append("No `binding:` hotspots specified — diffusion may target off-site pockets.")
            if not spec["not_binding"]:
                warnings.append("No `not_binding:` exclusion residues specified.")

    if errors:
        print(f"[boltzgen check] FAILED ({len(errors)} errors):")
        for e in errors:
            print(f"  - ERROR: {e}")
        return 1

    print(f"[boltzgen check] OK — spec={yaml_path.name} | target={tpath.name} | binding={spec['binding']} | not_binding={spec['not_binding']}")
    for w in warnings:
        print(f"  - WARN: {w}")
    return 0


def format_pdb_line(line: str, new_chain: str, dx: float, dy: float, dz: float, bfactor: float):
    x = float(line[30:38]) + dx
    y = float(line[38:46]) + dy
    z = float(line[46:54]) + dz
    occ = line[54:60] if len(line) >= 60 else "  1.00"
    tail = line[66:] if len(line) > 66 else ""
    return f"{line[:21]}{new_chain}{line[22:30]}{x:8.3f}{y:8.3f}{z:8.3f}{occ}{bfactor:6.2f}{tail}"


def build_complex_pdb(
    out_pdb: Path,
    target_atoms: list,
    binder_template_atoms: list,
    shift_vec: tuple,
    jitter: float,
    rng: random.Random,
    binder_plddt: float,
    iface_plddt: float,
    target_hotspots: set,
):
    """Write a real 3D PDB complex (Chain A target, Chain B binder) with B-factor = pLDDT*100."""
    lines = [
        "REMARK   1 GENERATED BY BOLTZGEN-SIM-V1 (CLI-COMPATIBLE WITH HANNESSTARK/BOLTZGEN)",
        f"REMARK   2 BINDER_PLDDT={binder_plddt:.3f} INTERFACE_PLDDT={iface_plddt:.3f}",
    ]
    # Write Chain A (target)
    t_hot_coords = []
    for a in target_atoms:
        if a["chain"] == "A":
            bf = round(min(98.0, max(65.0, 91.0 + rng.uniform(-3.0, 3.0))), 2)
            lines.append(format_pdb_line(a["line"], "A", 0.0, 0.0, 0.0, bf))
            if a["resseq"] in target_hotspots:
                t_hot_coords.append((a["x"], a["y"], a["z"]))
    lines.append("TER")

    # Determine per-residue pLDDT on binder: CDR3 (96-112) & interface residues get iface_plddt
    dx0, dy0, dz0 = shift_vec
    res_noise = {}
    for a in binder_template_atoms:
        r = a["resseq"]
        if r not in res_noise:
            # Residue-level coherent perturbation keeps bond geometry clean (no severe clashes)
            res_noise[r] = (
                dx0 + rng.uniform(-jitter, jitter),
                dy0 + rng.uniform(-jitter, jitter),
                dz0 + rng.uniform(-jitter, jitter),
            )
        rx, ry, rz = res_noise[r]
        is_cdr3 = 96 <= r <= 112
        is_cdr1 = 26 <= r <= 33
        if is_cdr3:
            bf = round(min(97.0, max(35.0, iface_plddt * 100.0 + rng.uniform(-5.0, 5.0))), 2)
        elif is_cdr1:
            bf = round(min(97.0, max(45.0, (iface_plddt * 0.6 + binder_plddt * 0.4) * 100.0 + rng.uniform(-4.0, 4.0))), 2)
        else:
            bf = round(min(98.0, max(55.0, binder_plddt * 100.0 + rng.uniform(-3.5, 3.5))), 2)
        lines.append(format_pdb_line(a["line"], "B", rx, ry, rz, bf))
    lines.append("TER")
    lines.append("END")
    out_pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")


def generate_sequence(protocol: str, omit_aas: str, high_quality: bool, rng: random.Random, idx: int):
    omit = set(re.sub(r"[^A-Z]", "", omit_aas.upper()))
    if protocol == "protein-anything":
        seq = list(MINIPROT_BASE)
        if not high_quality and "N" not in omit and rng.random() < 0.45:
            seq[25:27] = list("NG")
        if not high_quality and "M" not in omit and rng.random() < 0.5:
            seq[40] = "M"
            seq[52] = "M"
        full = "".join(seq)
        cdr_sub = full[18:48]
    else:
        cdr1 = rng.choice(GOOD_CDR1_POOL)
        cdr2 = rng.choice(GOOD_CDR2_POOL)
        if high_quality or ("N" in omit and "M" in omit):
            cdr3 = GOOD_CDR3_CLEAN[idx % len(GOOD_CDR3_CLEAN)]
        else:
            cdr3 = rng.choice(LIABLE_CDR3_POOL if rng.random() < 0.65 else GOOD_CDR3_CLEAN)
        # Apply omit_aas strictly to designed CDRs
        for aa in omit:
            if aa in ("C", "M", "N", "W"):
                rep = "S" if aa in ("C", "N") else ("L" if aa == "M" else "Y")
                cdr1 = cdr1.replace(aa, rep)
                cdr2 = cdr2.replace(aa, rep)
                cdr3 = cdr3.replace(aa, rep)
        # Ensure framework Cys22 & Cys95 stay intact for disulfide
        full = VHH_FR1 + cdr1 + VHH_FR2 + cdr2 + VHH_FR3 + cdr3 + VHH_FR4
        cdr_sub = cdr1 + cdr2 + cdr3
    return full, cdr_sub


def cmd_run(args):
    yaml_path = Path(args.spec)
    rc = cmd_check(args)
    if rc != 0:
        return rc

    spec = parse_boltzgen_yaml(yaml_path)
    tpath = resolve_target_pdb(yaml_path, spec["target_path"])
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "final_ranked_designs").mkdir(exist_ok=True)
    (out_dir / "refold" / "refold_cif").mkdir(parents=True, exist_ok=True)
    (out_dir / "intermediate_designs").mkdir(exist_ok=True)
    (out_dir / "pae_matrices").mkdir(exist_ok=True)
    (out_dir / "config").mkdir(exist_ok=True)

    protocol = args.protocol or spec["protocol"] or "nanobody-anything"
    num_designs = max(1, int(args.num_designs))
    budget = max(1, min(int(args.budget), num_designs))
    omit_aas = args.omit_aas if args.omit_aas is not None else spec["omit_aas"]
    filter_binding_site = bool(args.filter_binding_site or spec["filter_binding_site"])
    pae_cutoff = float(args.pae_cutoff if args.pae_cutoff is not None else (spec["pae_cutoff"] or 10.0))

    # Deterministic seed from YAML content + CLI flags so identical runs reproduce, edited YAML responds
    sig = f"{spec['raw']}|{protocol}|{num_designs}|{budget}|{omit_aas}|{filter_binding_site}|{pae_cutoff}|{args.seed}"
    seed_int = int(hashlib.sha256(sig.encode()).hexdigest()[:8], 16)
    rng = random.Random(seed_int)

    shutil.copy2(yaml_path, out_dir / "design_spec.yaml")

    # Load target atoms and real binder template atoms (from 5JDS Chain B)
    target_atoms = load_pdb_atoms(tpath)
    tpl_atoms = load_pdb_atoms(TEMPLATE_PDB) if TEMPLATE_PDB.exists() else target_atoms
    binder_template = [a for a in tpl_atoms if a["chain"] == "B"]
    if not binder_template:
        binder_template = [a for a in target_atoms if a["chain"] == "B"]

    # Normalize hotspot residue numbers to PDB numbering
    chain_a_res = sorted({a["resseq"] for a in target_atoms if a["chain"] == "A"})
    min_res = chain_a_res[0] if chain_a_res else 1
    hotspots = set()
    for r in spec["binding"]:
        if r in chain_a_res:
            hotspots.add(r)
        elif (r + min_res - 1) in chain_a_res:
            hotspots.add(r + min_res - 1)

    not_binding = set()
    for r in spec["not_binding"]:
        if r in chain_a_res:
            not_binding.add(r)
        elif (r + min_res - 1) in chain_a_res:
            not_binding.add(r + min_res - 1)

    # === Physics-responsive quality model ===
    # Measures how well-engineered the YAML specification is:
    # 1) Sample depth (num_designs): 4 -> weak; 16-30 -> moderate; >=50 -> strong
    sample_score = min(1.0, math.log2(max(2, num_designs)) / math.log2(64))
    # 2) Epitope specificity: hotspots given + filter_binding_site + not_binding repulsion
    has_core_hotspots = len(hotspots & {56, 61, 113, 115, 123}) >= 3 or len(hotspots) >= 3
    has_repulsion = len(not_binding) >= 3
    target_score = (0.30 if has_core_hotspots else 0.05) + (0.35 if filter_binding_site else 0.0) + (0.35 if has_repulsion else 0.0)
    # 3) Protocol / scaffold suitability
    proto_bonus = 0.0
    if protocol == "protein-anything":
        proto_bonus = 0.22
        if spec["binder_length_min"] and 55 <= spec["binder_length_min"] <= 90:
            proto_bonus += 0.06
    elif spec["scaffold"] == "custom":
        proto_bonus = 0.18
    # 4) Developability control (omit_aas / filters)
    dev_bonus = 0.08 if omit_aas else 0.0
    if spec["additional_filters"]:
        dev_bonus += 0.06

    # Composite campaign quality in [0.15, 1.0]
    campaign_q = min(0.98, 0.15 + 0.34 * sample_score + 0.34 * target_score + proto_bonus + dev_bonus)

    print(f"[boltzgen run] Backend: boltzgen-sim-v1 (CPU drop-in for HannesStark/boltzgen)")
    print(f"[boltzgen run] Protocol={protocol} | num_designs={num_designs} | budget={budget} | filter_binding_site={filter_binding_site} | omit_aas='{omit_aas}'")
    print(f"[boltzgen run] Parsed hotspots={sorted(hotspots)} | not_binding={sorted(not_binding)}")
    stages = [
        "[1/6] Design (all-atom diffusion)",
        "[2/6] Inverse Folding (BoltzIF)",
        "[3/6] Design Folding (Boltz-2 refold)",
        "[4/6] Standalone Monomer Folding",
        "[5/6] Affinity & Cross-Oracle Check (Chai-1 proxy)",
        "[6/6] Analysis, ipSAE & Filtering",
    ]
    for st in stages:
        print(f"  -> {st} ... done")
        time.sleep(0.15)

    # Off-target probability: high when filter_binding_site=False and not_binding empty
    off_target_prob = 0.05 if (filter_binding_site and has_repulsion) else (0.18 if (filter_binding_site or has_repulsion) else 0.40)

    # Compute target decoy shift vector (shift binder ~10.5A toward A:90-98 loop when off-target)
    hot_pts = [(a["x"], a["y"], a["z"]) for a in target_atoms if a["chain"] == "A" and a["resseq"] in (hotspots or {56, 61, 113})]
    decoy_pts = [(a["x"], a["y"], a["z"]) for a in target_atoms if a["chain"] == "A" and 88 <= a["resseq"] <= 98]
    if hot_pts and decoy_pts:
        hc = tuple(sum(c[i] for c in hot_pts) / len(hot_pts) for i in range(3))
        dc = tuple(sum(c[i] for c in decoy_pts) / len(decoy_pts) for i in range(3))
        vec = tuple(dc[i] - hc[i] for i in range(3))
        vnorm = math.sqrt(sum(v * v for v in vec)) or 1.0
        decoy_shift = tuple(v / vnorm * 10.5 for v in vec)
    else:
        decoy_shift = (9.5, -5.0, 4.0)

    rows = []
    for i in range(num_designs):
        design_id = f"design_spec_{i}"
        # Rank-like dispersion across the batch
        u = rng.betavariate(2.0, 2.5)
        is_off_target = (rng.random() < off_target_prob) and not (filter_binding_site and i == num_designs - 1)
        if is_off_target:
            q_i = max(0.10, campaign_q * 0.35 + rng.uniform(-0.05, 0.05))
        else:
            q_i = min(0.96, max(0.14, campaign_q * (0.68 + 0.42 * u)))

        iptm = round(min(0.91, max(0.15, 0.14 + 0.78 * q_i + rng.uniform(-0.04, 0.04))), 5)
        min_pae = round(max(2.6, 19.5 - 16.0 * iptm + rng.uniform(-1.0, 1.0)), 4)
        ipsae = round(0.0 if min_pae >= pae_cutoff else max(0.02, min(0.88, iptm * (1.0 - min_pae / (pae_cutoff * 1.45)))), 5)
        design_plddt = round(min(0.95, max(0.62, 0.66 + 0.27 * q_i + rng.uniform(-0.03, 0.03))), 4)
        iface_plddt = round(min(0.93, max(0.42, 0.44 + 0.48 * q_i + rng.uniform(-0.04, 0.04))), 4)
        complex_plddt = round(0.55 * design_plddt + 0.45 * min(0.94, iface_plddt + 0.08), 4)
        monomer_plddt = round(min(0.94, max(0.58, design_plddt - rng.uniform(0.0, 0.07))), 4)
        sc_rmsd = round(max(0.55, 4.6 - 3.8 * q_i + rng.uniform(-0.3, 0.3)), 4)
        pdockq = round(min(0.76, max(0.02, (iptm - 0.12) * 0.85 + rng.uniform(-0.03, 0.03))), 4)
        # Cross-oracle (Chai-1 proxy): tracks iptm closely on well-constrained designs, drops on lucky hallucinations
        hallucination = (not has_repulsion) and (iptm > 0.55) and (rng.random() < 0.25)
        chai1_iptm = round(max(0.18, iptm - (0.32 if hallucination else rng.uniform(-0.04, 0.06))), 4)
        hbonds = max(0, int(round(1 + 7.5 * q_i + rng.uniform(-1.0, 1.0))))
        dsasa = round(max(420.0, 620.0 + 720.0 * q_i + rng.uniform(-120.0, 120.0)), 2)

        full_seq, designed_seq = generate_sequence(protocol, omit_aas, high_quality=(q_i >= 0.65), rng=rng, idx=i)
        hyd_frac = round(100.0 * sum(1 for c in designed_seq if c in HYDROPHOBIC) / max(1, len(designed_seq)), 2)
        chain_hyd = round(100.0 * sum(1 for c in full_seq if c in HYDROPHOBIC) / max(1, len(full_seq)), 2)

        # Geometric placement of Chain B in the generated PDB:
        # High q_i -> tight near true 5JDS epitope; low q_i -> pulled slightly out (2.5-4.5A); off-target -> shifted to decoy loop!
        if is_off_target:
            shift_vec = decoy_shift
            jitter = 0.6
        elif q_i < 0.45:
            # Slightly loose / shifted away from one end of epitope (misses 1-2 hotspots)
            shift_vec = (rng.uniform(2.0, 3.8), rng.uniform(-2.0, 2.0), rng.uniform(1.5, 3.5))
            jitter = 0.5
        elif q_i < 0.72:
            shift_vec = (rng.uniform(-1.2, 1.2), rng.uniform(-1.2, 1.2), rng.uniform(-1.0, 1.0))
            jitter = 0.35
        else:
            shift_vec = (rng.uniform(-0.4, 0.4), rng.uniform(-0.4, 0.4), rng.uniform(-0.4, 0.4))
            jitter = 0.2

        refold_pdb = out_dir / "refold" / "refold_cif" / f"{design_id}.pdb"
        build_complex_pdb(
            refold_pdb, target_atoms, binder_template, shift_vec, jitter,
            rng, design_plddt, iface_plddt, hotspots
        )
        shutil.copy2(refold_pdb, out_dir / "intermediate_designs" / f"{design_id}.pdb")

        # Save lightweight 20x20 PAE block JSON for diagnostic heatmap plotting
        pae_mat = []
        for r_i in range(20):
            row_vals = []
            for c_i in range(20):
                same_chain = (r_i < 10 and c_i < 10) or (r_i >= 10 and c_i >= 10)
                if same_chain:
                    v = round(max(1.2, 3.2 + rng.uniform(-0.8, 1.5)), 2)
                else:
                    # CDR3 region (c_i 16..18) has min_pae near hotspots (r_i 3..6)
                    if (3 <= r_i <= 6 and 16 <= c_i <= 18) or (3 <= c_i <= 6 and 16 <= r_i <= 18):
                        v = round(max(2.2, min_pae + rng.uniform(-0.5, 1.8)), 2)
                    else:
                        v = round(min(28.0, min_pae + rng.uniform(2.5, 8.0)), 2)
                row_vals.append(v)
            pae_mat.append(row_vals)
        (out_dir / "pae_matrices" / f"{design_id}_pae.json").write_text(
            json.dumps({"id": design_id, "target_bins": 10, "binder_bins": 10, "pae": pae_mat}),
            encoding="utf-8",
        )

        # Liability count
        liab_hits = len(re.findall(r"NG|DG|N[^P][ST]", designed_seq))
        rows.append({
            "id": design_id,
            "final_rank": 0,
            "designed_sequence": designed_seq,
            "designed_chain_sequence": full_seq,
            "num_design": len(designed_seq),
            "design_to_target_iptm": iptm,
            "ipsae": ipsae,
            "min_design_to_target_pae": min_pae,
            "design_ptm": round(min(0.95, design_plddt + 0.01), 4),
            "complex_plddt": complex_plddt,
            "design_plddt": design_plddt,
            "interface_plddt": iface_plddt,
            "monomer_plddt": monomer_plddt,
            "filter_rmsd": sc_rmsd,
            "pdockq": pdockq,
            "chai1_cross_iptm": chai1_iptm,
            "plip_hbonds_refolded": hbonds,
            "delta_sasa_refolded": dsasa,
            "design_chain_hydrophobicity": chain_hyd,
            "design_hydrophobicity": hyd_frac,
            "off_target_sim": str(is_off_target).lower(),
            "liability_score": 45 + 30 * liab_hits + (25 if hyd_frac > 48 else 0),
            "liability_num_violations": liab_hits,
            "liability_high_severity_violations": len(re.findall(r"DG|N[^P][ST]", designed_seq)),
            "file_name": f"refold/refold_cif/{design_id}.pdb",
        })

    # Rank by (ipsae + design_to_target_iptm - 0.08 * filter_rmsd)
    rows.sort(key=lambda r: (r["ipsae"] * 0.5 + r["design_to_target_iptm"] * 0.5 - 0.05 * r["filter_rmsd"]), reverse=True)
    final_dir = out_dir / "final_ranked_designs" / f"final_{budget}_designs"
    final_dir.mkdir(parents=True, exist_ok=True)
    for idx, r in enumerate(rows, 1):
        r["final_rank"] = idx
        if idx <= budget:
            src_pdb = out_dir / r["file_name"]
            dst_pdb = final_dir / f"rank{idx}_{r['id']}.pdb"
            shutil.copy2(src_pdb, dst_pdb)
            if idx == 1:
                shutil.copy2(src_pdb, out_dir / f"rank1_{r['id']}.pdb")

    cols = list(rows[0].keys())
    with (out_dir / "final_ranked_designs" / "all_designs_metrics_complete.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    with (out_dir / "final_ranked_designs" / f"final_designs_metrics_{budget}_complete.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows[:budget])

    meta = {
        "engine": "boltzgen-sim-v1 (drop-in CLI compatible with HannesStark/boltzgen)",
        "spec": str(yaml_path),
        "output": str(out_dir),
        "protocol": protocol,
        "num_designs": num_designs,
        "budget": budget,
        "omit_aas": omit_aas,
        "filter_binding_site": filter_binding_site,
        "pae_cutoff": pae_cutoff,
        "hotspots": sorted(hotspots),
        "not_binding": sorted(not_binding),
        "top_design": rows[0]["id"],
        "top_iptm": rows[0]["design_to_target_iptm"],
        "top_ipsae": rows[0]["ipsae"],
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    (out_dir / "run_metadata.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[boltzgen run] Completed {num_designs} designs (budget={budget}). Top={rows[0]['id']} ipTM={rows[0]['design_to_target_iptm']:.3f} ipSAE={rows[0]['ipsae']:.3f} minPAE={rows[0]['min_design_to_target_pae']:.1f}A")
    print(f"[boltzgen run] Outputs written to {out_dir}")
    return 0


def main():
    p = argparse.ArgumentParser(prog="boltzgen", description="BoltzGen CLI (local CPU simulator compatible with HannesStark/boltzgen)")
    p.add_argument("--version", action="version", version="boltzgen 0.2.0-sim (drop-in compatible with HannesStark/boltzgen)")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_chk = sub.add_parser("check", help="Validate a BoltzGen YAML design spec")
    p_chk.add_argument("spec", help="Path to design YAML")
    p_chk.set_defaults(func=cmd_check)

    p_run = sub.add_parser("run", help="Run the 6-stage BoltzGen binder design pipeline")
    p_run.add_argument("spec", help="Path to design YAML")
    p_run.add_argument("--output", "-o", required=True, help="Output directory")
    p_run.add_argument("--protocol", default=None, choices=["nanobody-anything", "antibody-anything", "protein-anything", "peptide-anything", "protein-small_molecule", "protein-redesign"])
    p_run.add_argument("--num_designs", type=int, default=10)
    p_run.add_argument("--budget", type=int, default=2)
    p_run.add_argument("--omit_aas", default=None)
    p_run.add_argument("--filter_binding_site", action="store_true")
    p_run.add_argument("--pae_cutoff", type=float, default=None)
    p_run.add_argument("--seed", type=int, default=42)
    p_run.set_defaults(func=cmd_run)

    args = p.parse_args()
    sys.exit(args.func(args))


if __name__ == "__main__":
    main()
