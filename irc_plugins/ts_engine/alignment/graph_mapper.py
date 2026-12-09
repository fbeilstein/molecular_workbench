"""
Graph Mapper Module
Exact chemical graph isomorphism matching between consecutive reaction steps.
Ensures intermediate molecules coincide 100% with zero missing or redundant atoms.
"""

from typing import Any, Dict, List, Optional, Set, Tuple
import numpy as np
from rdkit import Chem
from scipy.optimize import linear_sum_assignment
from .rigid_superposition import kabsch_fit, compute_rmsd


def _active_bond_order(bond: Dict[str, Any], side: str) -> float:
    """Return active bond order for the given reaction side ('product' or 'reactant'), or 0 if absent."""
    btype = bond.get("type", "")
    if side == "product":
        if btype == "breaking":
            return 0.0
        return float(bond.get("p_order", bond.get("order", 1)))
    if btype == "forming":
        return 0.0
    return float(bond.get("r_order", bond.get("order", 1)))


def _get_h_neighbors(
    traj: Dict[str, Any],
    heavy_idx: int,
    side: str = "reactant",
    allowed_indices: Optional[Set[int]] = None,
) -> List[int]:
    """Retrieve atom indices of hydrogens directly bonded to a heavy atom on the given reaction side."""
    res: List[int] = []
    syms = traj.get("symbols", [])
    for b in traj.get("bonds", []):
        if _active_bond_order(b, side) <= 0.0:
            continue
        u = b.get("from", b[0] if isinstance(b, (list, tuple)) else 0)
        v = b.get("to", b[1] if isinstance(b, (list, tuple)) else 0)
        if u == heavy_idx and v < len(syms) and syms[v] == "H":
            if allowed_indices is None or v in allowed_indices:
                res.append(v)
        elif v == heavy_idx and u < len(syms) and syms[u] == "H":
            if allowed_indices is None or u in allowed_indices:
                res.append(u)
    return res


def _build_heavy_submol(
    traj: Dict[str, Any],
    frag: Dict[str, Any],
    side: str,
    coords: Optional[np.ndarray] = None,
) -> Tuple[Optional[Chem.Mol], List[int]]:
    """
    Build an RDKit heavy-atom Mol directly from trajectory symbols, active side bonds,
    and fragment atom_indices so RDKit atom i corresponds strictly to heavy_idxs[i].
    """
    syms = traj.get("symbols", [])
    frag_idxs = [int(i) for i in frag.get("atom_indices", []) if int(i) < len(syms)]
    heavy_idxs = [i for i in frag_idxs if syms[i] != "H"]
    if not heavy_idxs:
        return None, []

    idx_set = set(heavy_idxs)
    old_to_new = {old: new for new, old in enumerate(heavy_idxs)}
    rw = Chem.RWMol()
    for old in heavy_idxs:
        rw.AddAtom(Chem.Atom(syms[old]))

    added_bonds = 0
    for b in traj.get("bonds", []):
        u = b.get("from", b[0] if isinstance(b, (list, tuple)) else 0)
        v = b.get("to", b[1] if isinstance(b, (list, tuple)) else 0)
        if u not in idx_set or v not in idx_set:
            continue
        order = _active_bond_order(b, side)
        if order <= 0.0:
            continue
        bt = {
            1: Chem.BondType.SINGLE,
            2: Chem.BondType.DOUBLE,
            3: Chem.BondType.TRIPLE,
        }.get(int(round(order)), Chem.BondType.SINGLE)
        if rw.GetBondBetweenAtoms(old_to_new[u], old_to_new[v]) is None:
            rw.AddBond(old_to_new[u], old_to_new[v], bt)
            added_bonds += 1

    # Distance-based fallback only if trajectory lacks bond records for a multi-heavy fragment
    if added_bonds == 0 and len(heavy_idxs) > 1 and coords is not None and len(coords) > max(heavy_idxs):
        for a_i in range(len(heavy_idxs)):
            for b_i in range(a_i + 1, len(heavy_idxs)):
                d = float(np.linalg.norm(coords[heavy_idxs[a_i]] - coords[heavy_idxs[b_i]]))
                if d < 1.95:
                    rw.AddBond(a_i, b_i, Chem.BondType.SINGLE)

    return rw.GetMol(), heavy_idxs


def _match_intermediate_fragment(
    f_prev: Dict[str, Any],
    f_next: Dict[str, Any],
    traj_prev: Dict[str, Any],
    traj_next: Dict[str, Any],
    p_last: np.ndarray,
    p_first: np.ndarray
) -> List[Dict[str, Any]]:
    """
    Match a common intermediate fragment via exact trajectory-graph isomorphism
    (preserving true atom-index order rather than canonical SMILES order) plus
    active-side local H-pairing across proper SE(3) rotation and O(3) reflection.
    """
    m_prev, heavy_p = _build_heavy_submol(traj_prev, f_prev, "product", p_last)
    m_next, heavy_n = _build_heavy_submol(traj_next, f_next, "reactant", p_first)
    if m_prev is None or m_next is None or m_prev.GetNumAtoms() != m_next.GetNumAtoms():
        return []

    frag_set_p = set(int(i) for i in f_prev.get("atom_indices", []))
    frag_set_n = set(int(i) for i in f_next.get("atom_indices", []))

    # Exact bond-order-respecting graph isomorphism on trajectory-indexed heavy atoms
    matches = m_next.GetSubstructMatches(m_prev, uniquify=False)
    if not matches:
        # Relax bond orders (e.g., resonant/delocalized orders) while preserving exact element + connectivity
        def _single_only(mol: Chem.Mol) -> Chem.Mol:
            rw = Chem.RWMol(mol)
            for bnd in rw.GetBonds():
                bnd.SetBondType(Chem.BondType.SINGLE)
            return rw.GetMol()
        matches = _single_only(m_next).GetSubstructMatches(_single_only(m_prev), uniquify=False)
    if not matches:
        return []

    # Parity reflection matrix (inverts chirality for enantiomer matching in achiral solvent)
    M_refl = np.diag([-1.0, 1.0, 1.0])

    best_rmsd_std = 999.0
    best_map_std: Dict[int, int] = {}
    best_R_std = np.eye(3)
    best_t_std = np.zeros(3)

    best_rmsd_ref = 999.0
    best_map_ref: Dict[int, int] = {}
    best_R_ref = np.eye(3)
    best_t_ref = np.zeros(3)

    hp_cache = {u: _get_h_neighbors(traj_prev, u, "product", frag_set_p) for u in heavy_p}
    hn_cache = {v: _get_h_neighbors(traj_next, v, "reactant", frag_set_n) for v in heavy_n}

    for m in matches:
        # 1. Map heavy atoms exactly via chemical graph isomorphism on actual trajectory indices
        heavy_map = {heavy_p[i]: heavy_n[m[i]] for i in range(len(m))}
        # Verify exact H-count equivalence on every matched heavy atom (prevents CH3 <-> C#N swaps)
        if any(len(hp_cache[u]) != len(hn_cache[v]) for u, v in heavy_map.items()):
            continue

        p_heavy = np.array([p_last[k] for k in heavy_map.keys()])
        q_heavy = np.array([p_first[v] for v in heavy_map.values()])

        # --- A. Standard proper rotation SE(3) ---
        R_init, t_init = kabsch_fit(p_heavy, q_heavy)
        full_map_std = dict(heavy_map)
        for u, v in heavy_map.items():
            hp = hp_cache[u]
            hn = hn_cache[v]
            if len(hp) == 1:
                full_map_std[hp[0]] = hn[0]
            elif len(hp) > 1:
                q_rot = p_first[hn] @ R_init.T + t_init
                cost = np.linalg.norm(p_last[hp, None, :] - q_rot[None, :, :], axis=2)
                r_i, c_i = linear_sum_assignment(cost)
                for r, c in zip(r_i, c_i):
                    full_map_std[hp[r]] = hn[c]

        p_all_std = np.array([p_last[k] for k in full_map_std.keys()])
        q_all_std = np.array([p_first[v] for v in full_map_std.values()])
        R_all, t_all = kabsch_fit(p_all_std, q_all_std)
        aligned_std = q_all_std @ R_all.T + t_all
        rmsd_std = compute_rmsd(p_all_std, aligned_std)

        if rmsd_std < best_rmsd_std:
            best_rmsd_std = rmsd_std
            best_map_std = full_map_std
            best_R_std, best_t_std = R_all, t_all

        # --- B. Enantiomeric reflection (chirality inversion in achiral solution) ---
        q_refl_heavy = q_heavy @ M_refl
        R_ref_init, t_ref_init = kabsch_fit(p_heavy, q_refl_heavy)
        full_map_ref = dict(heavy_map)
        for u, v in heavy_map.items():
            hp = hp_cache[u]
            hn = hn_cache[v]
            if len(hp) == 1:
                full_map_ref[hp[0]] = hn[0]
            elif len(hp) > 1:
                q_rot_ref = (p_first[hn] @ M_refl) @ R_ref_init.T + t_ref_init
                cost = np.linalg.norm(p_last[hp, None, :] - q_rot_ref[None, :, :], axis=2)
                r_i, c_i = linear_sum_assignment(cost)
                for r, c in zip(r_i, c_i):
                    full_map_ref[hp[r]] = hn[c]

        p_all_ref = np.array([p_last[k] for k in full_map_ref.keys()])
        q_all_ref = np.array([p_first[v] for v in full_map_ref.values()]) @ M_refl
        R_ref_all, t_ref_all = kabsch_fit(p_all_ref, q_all_ref)
        aligned_ref = q_all_ref @ R_ref_all.T + t_ref_all
        rmsd_ref = compute_rmsd(p_all_ref, aligned_ref)

        if rmsd_ref < best_rmsd_ref:
            best_rmsd_ref = rmsd_ref
            best_map_ref = full_map_ref
            best_R_ref, best_t_ref = R_ref_all, t_ref_all

    results: List[Dict[str, Any]] = []

    if best_map_std:
        p_std_idxs = list(best_map_std.keys())
        results.append({
            "prev_indices": p_std_idxs,
            "next_indices": [best_map_std[k] for k in p_std_idxs],
            "num_atoms": len(p_std_idxs),
            "rmsd": round(float(best_rmsd_std), 4),
            "R": best_R_std.tolist(),
            "t": best_t_std.tolist(),
            "is_joint": False,
            "is_reflected": False,
            "refl_mat": np.eye(3).tolist()
        })

    if best_map_ref and (best_rmsd_ref < best_rmsd_std - 0.05 or abs(best_rmsd_ref - best_rmsd_std) > 0.05):
        p_ref_idxs = list(best_map_ref.keys())
        results.append({
            "prev_indices": p_ref_idxs,
            "next_indices": [best_map_ref[k] for k in p_ref_idxs],
            "num_atoms": len(p_ref_idxs),
            "rmsd": round(float(best_rmsd_ref), 4),
            "R": best_R_ref.tolist(),
            "t": best_t_ref.tolist(),
            "is_joint": False,
            "is_reflected": True,
            "refl_mat": M_refl.tolist()
        })

    # Sort results so lowest RMSD candidate is always first
    results.sort(key=lambda c: c["rmsd"])
    return results


def _canonical_frag_smiles(smi: str) -> str:
    if not smi:
        return ""
    try:
        m = Chem.MolFromSmiles(smi)
        return Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=False) if m else ""
    except Exception:
        return ""


def find_step_chemical_overlaps(
    step_prev: Dict[str, Any],
    step_next: Dict[str, Any],
    prev_frame_idx: int = -1,
    next_frame_idx: int = 0
) -> List[Dict[str, Any]]:
    """
    Find all coinciding chemical intermediate molecules between step_prev and step_next.
    Ranks larger common scaffolds ahead of small diatomics/ions (preventing rotationally
    degenerate 2-atom alignments like CN- from overriding an 11-atom core scaffold) and
    attaches secondary coinciding fragments so their global atom IDs and bridge trajectories
    remain continuous instead of teleporting.
    """
    p_frames = step_prev.get("frames", [])
    n_frames = step_next.get("frames", [])
    if not p_frames or not n_frames:
        return []

    f_p = max(0, min(len(p_frames) - 1, len(p_frames) + prev_frame_idx if prev_frame_idx < 0 else prev_frame_idx))
    f_n = max(0, min(len(n_frames) - 1, len(n_frames) + next_frame_idx if next_frame_idx < 0 else next_frame_idx))

    p_last = np.array(p_frames[f_p].get("coords", p_frames[f_p].get("positions", [])))
    p_first = np.array(n_frames[f_n].get("coords", n_frames[f_n].get("positions", [])))

    prods = step_prev.get("fragments", {}).get("products", [])
    reacs = step_next.get("fragments", {}).get("reactants", [])

    # Collect matches per (p_idx, r_idx) pair
    pair_matches: Dict[Tuple[int, int], List[Dict[str, Any]]] = {}
    candidates: List[Dict[str, Any]] = []

    for p_idx, fp in enumerate(prods):
        can_p = _canonical_frag_smiles(fp.get("smiles", ""))
        if not can_p:
            continue
        for r_idx, fr in enumerate(reacs):
            can_r = _canonical_frag_smiles(fr.get("smiles", ""))
            if can_r and can_p == can_r:
                matches = _match_intermediate_fragment(fp, fr, step_prev, step_next, p_last, p_first)
                if not matches:
                    continue
                pair_matches[(p_idx, r_idx)] = matches
                for match_info in matches:
                    formula = fp.get("formula") or fr.get("formula") or can_p
                    is_ref = match_info.get("is_reflected", False)
                    cand_id = f"mol_{p_idx}_{r_idx}_ref" if is_ref else f"mol_{p_idx}_{r_idx}"
                    tag = "Enantiomer Inverted" if is_ref else "Exact Graph Match"
                    cand = dict(match_info)
                    cand.update({
                        "id": cand_id,
                        "label": f"{formula} ({tag}, {match_info['num_atoms']} atoms, RMSD: {match_info['rmsd']:.4f} Å)",
                        "formula": formula,
                        "smiles": can_p,
                        "p_frag_idx": p_idx,
                        "r_frag_idx": r_idx,
                        "prev_frame": f_p,
                        "next_frame": f_n,
                    })
                    candidates.append(cand)

    # Attach secondary common fragments (e.g. CN- alongside MVK) using hero's (R, t, refl_mat)
    # so they preserve global atom IDs and glide smoothly across the bridge without distorting (R, t).
    for cand in candidates:
        used_p = {cand["p_frag_idx"]}
        used_r = {cand["r_frag_idx"]}
        R = np.array(cand["R"])
        t = np.array(cand["t"])
        is_ref = bool(cand.get("is_reflected", False))
        refl_mat = np.array(cand.get("refl_mat", np.eye(3)))

        all_prev = list(cand["prev_indices"])
        all_next = list(cand["next_indices"])
        extra_formulas: List[str] = []

        # Greedily attach any disjoint common fragments (largest first)
        other_pairs = sorted(
            [
                (pr, ms) for pr, ms in pair_matches.items()
                if pr[0] not in used_p and pr[1] not in used_r
            ],
            key=lambda kv: -kv[1][0]["num_atoms"],
        )
        for (op_idx, or_idx), ms in other_pairs:
            if op_idx in used_p or or_idx in used_r:
                continue
            # Pick the isomorphism of the secondary fragment closest in 3D under the hero's transform
            best_sec = None
            best_dist = 1e9
            for m_sec in ms:
                if bool(m_sec.get("is_reflected", False)) != is_ref and len(ms) > 1:
                    continue
                q_sec = p_first[m_sec["next_indices"]]
                if is_ref:
                    q_sec = q_sec @ refl_mat
                q_sec_al = q_sec @ R.T + t
                d_sec = compute_rmsd(p_last[m_sec["prev_indices"]], q_sec_al)
                if d_sec < best_dist:
                    best_dist = d_sec
                    best_sec = m_sec
            if best_sec is None:
                best_sec = ms[0]
            all_prev.extend(best_sec["prev_indices"])
            all_next.extend(best_sec["next_indices"])
            used_p.add(op_idx)
            used_r.add(or_idx)
            sec_form = prods[op_idx].get("formula") or reacs[or_idx].get("formula") or ""
            if sec_form:
                extra_formulas.append(sec_form)

        cand["hero_prev_indices"] = list(cand["prev_indices"])
        cand["hero_next_indices"] = list(cand["next_indices"])
        cand["prev_indices"] = all_prev
        cand["next_indices"] = all_next
        cand["total_matched_atoms"] = len(all_prev)
        if extra_formulas:
            cand["secondary_formulas"] = extra_formulas

    # Rank strictly by hero scaffold size first (so 11-atom MVK beats 2-atom CN-),
    # breaking ties (e.g. proper SE(3) vs enantiomer-inverted of the same scaffold) by lowest RMSD.
    candidates.sort(key=lambda c: (-int(c.get("num_atoms", 0)), float(c.get("rmsd", 999.0))))
    return candidates


def extract_fragment_molblock(traj: Dict[str, Any], frag_meta: Dict[str, Any], frame_idx: int = -1, target_mol: Any = None) -> str:
    """Extract a 3D MolBlock corresponding to a fragment in a trajectory frame with exact coordinates and bonds."""
    idxs = frag_meta.get("atom_indices", [])
    idx_map = {old: new for new, old in enumerate(idxs)}
    frames = traj.get("frames", [])
    frame = frames[frame_idx] if frames else {}
    pos = frame.get("positions", frame.get("coords", []))
    symbols = [traj.get("symbols", [])[i] for i in idxs]
    sub_pos = [pos[i] for i in idxs] if len(pos) >= max(idxs, default=0) + 1 else []

    sub_bonds = []
    for b in traj.get("bonds", []):
        u = b.get("from", b[0] if isinstance(b, list) else 0)
        v = b.get("to", b[1] if isinstance(b, list) else 0)
        if u in idx_map and v in idx_map and (ord_val := b.get("p_order", b.get("order", 1))) > 0:
            sub_bonds.append((idx_map[u], idx_map[v], ord_val))

    lines = [f"Seeded Product {frag_meta.get('formula', '')}", "  Molecular Workbench", "", f"{len(symbols):>3}{len(sub_bonds):>3}  0  0  0  0  0  0  0  0999 V2000"]
    for s, p in zip(symbols, sub_pos):
        lines.append(f"{p[0]:>10.4f}{p[1]:>10.4f}{p[2]:>10.4f} {s:<3} 0  0  0  0  0  0  0  0  0  0  0  0")
    for u, v, o in sub_bonds:
        lines.append(f"{u+1:>3}{v+1:>3}{o:>3}  0  0  0  0")
    lines.append("M  END")
    return "\n".join(lines)
