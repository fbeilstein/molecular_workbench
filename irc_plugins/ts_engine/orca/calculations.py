"""
ORCA Calculations Module
High-level computational workflows: OptTS, IRC, NEB-CI, Thermochemistry, and Energy Profiling.
"""

import os
import shutil
import subprocess
import tempfile
from typing import Any, Dict, List, Optional
import numpy as np

from .executor import ORCA_BIN, run_orca_calc, format_orca_cpcm
from .parser import parse_orca_trj_file, build_trajectory_result


from .dft_ts import run_orca_dft_ts, eval_orca_dft_profile

try:
    from ...constants import EV_TO_KCAL, HARTREE_TO_KCAL
except (ImportError, ValueError):
    from irc_plugins.constants import EV_TO_KCAL, HARTREE_TO_KCAL


def run_orca_native_irc(atoms: Any, model: Any, solvent: str, log: Any, max_points: int = 25, nprocs: int = 4) -> Optional[Dict[str, Any]]:
    """Run native ab initio ORCA 6.1 IRC downhill integration from Transition State."""
    log(f"\n=== Native ORCA 6.1 IRC Calculation (r2SCAN-3c, solvent={solvent.upper() if solvent else 'GAS'}) ===")
    if not os.path.exists(ORCA_BIN):
        log(f"  ERROR: ORCA binary not found at {ORCA_BIN}")
        return None

    tmpdir = tempfile.mkdtemp(prefix="orca_native_irc_")
    inp_file = os.path.join(tmpdir, "orca_irc.inp")
    out_file = os.path.join(tmpdir, "orca_irc.out")
    solv_spec = format_orca_cpcm(solvent)

    symbols = atoms.get_chemical_symbols()
    positions = atoms.get_positions()

    with open(inp_file, "w") as f:
        f.write(f"! r2SCAN-3c {solv_spec} IRC\n")
        f.write(f"%pal nprocs {nprocs} end\n")
        f.write("%irc\n")
        f.write("  Direction Both\n")
        f.write(f"  MaxIter {max_points}\n")
        f.write("end\n")
        f.write(f"* xyz {model.charge} {model.multiplicity}\n")
        for sym, pos in zip(symbols, positions):
            f.write(f"  {sym:<2} {pos[0]:12.6f} {pos[1]:12.6f} {pos[2]:12.6f}\n")
        f.write("*\n")

    log(f"  Step 1: Launching native ORCA IRC (MaxIter={max_points}, {nprocs} CPU cores)...")
    with open(out_file, "w") as out_fh:
        subprocess.run([ORCA_BIN, inp_file], stdout=out_fh, stderr=subprocess.STDOUT, cwd=tmpdir)

    trj_file = os.path.join(tmpdir, "orca_irc_IRC_Full_trj.xyz")
    if not os.path.exists(trj_file):
        f_trj = os.path.join(tmpdir, "orca_irc_IRC_F_trj.xyz")
        b_trj = os.path.join(tmpdir, "orca_irc_IRC_B_trj.xyz")
        if os.path.exists(f_trj) or os.path.exists(b_trj):
            b_frames = parse_orca_trj_file(b_trj)[::-1] if os.path.exists(b_trj) else []
            f_frames = parse_orca_trj_file(f_trj) if os.path.exists(f_trj) else []
            raw_frames = b_frames + f_frames
        else:
            log("  ❌ ORCA IRC trajectory was not generated.")
            shutil.rmtree(tmpdir, ignore_errors=True)
            return None
    else:
        raw_frames = parse_orca_trj_file(trj_file)

    if not raw_frames:
        shutil.rmtree(tmpdir, ignore_errors=True)
        return None

    log(f"  ✓ Native ORCA IRC completed: {len(raw_frames)} frames along reaction path.")
    # Ensure trajectory runs Reactants -> TS -> Products rather than Products -> TS -> Reactants
    if len(raw_frames) >= 2:
        from ..irc_runner import _branch_progress
        p_first = np.array(raw_frames[0]["positions"])
        p_last = np.array(raw_frames[-1]["positions"])
        p_mid = np.array(raw_frames[int(np.argmax([f["energy_ev"] for f in raw_frames]))]["positions"])
        if _branch_progress(p_mid, p_last, model) < _branch_progress(p_mid, p_first, model):
            raw_frames = raw_frames[::-1]
            log("  ↺ Reoriented Native ORCA IRC direction to match Reactants -> Products.")
    energies = [f["energy_ev"] for f in raw_frames]
    ts_idx = int(np.argmax(energies))

    res_traj = build_trajectory_result(raw_frames, ts_idx, model, atoms, log, energy_type="electronic_dft")
    shutil.rmtree(tmpdir, ignore_errors=True)
    return res_traj


def run_orca_neb_ci(atoms: Any, model: Any, solvent: str, log: Any, n_images: int = 16, nprocs: int = 4, r_pos: Any = None, p_pos: Any = None) -> Optional[Dict[str, Any]]:
    """Run native ab initio ORCA 6.1 Climbing Image NEB (NEB-CI) for MEP optimization."""
    log(f"\n=== Overnight ORCA 6.1 NEB-CI Calculation (r2SCAN-3c, solvent={solvent.upper() if solvent else 'GAS'}) ===")
    if not os.path.exists(ORCA_BIN):
        log(f"  ERROR: ORCA binary not found at {ORCA_BIN}")
        return None

    if r_pos is None or p_pos is None:
        try:
            from ..irc_runner import run_irc_path
            base_traj = run_irc_path(atoms.copy(), model, log, max_steps=15, relax_fragments=True)
            b_frames = base_traj.get("frames", []) if base_traj else []
            r_pos = np.array(b_frames[0]["positions"]) if b_frames else atoms.get_positions()
            p_pos = np.array(b_frames[-1]["positions"]) if b_frames else atoms.get_positions()
        except Exception:
            r_pos = atoms.get_positions()
            p_pos = atoms.get_positions()

    tmpdir = tempfile.mkdtemp(prefix="orca_neb_ci_")
    inp_file = os.path.join(tmpdir, "orca_neb.inp")
    out_file = os.path.join(tmpdir, "orca_neb.out")
    prod_file = os.path.join(tmpdir, "product.xyz")
    solv_spec = format_orca_cpcm(solvent)

    symbols = atoms.get_chemical_symbols()
    with open(prod_file, "w") as pf:
        pf.write(f"{len(symbols)}\nProduct Endpoint\n")
        for sym, pos in zip(symbols, p_pos):
            pf.write(f"  {sym:<2} {pos[0]:12.6f} {pos[1]:12.6f} {pos[2]:12.6f}\n")

    with open(inp_file, "w") as f:
        f.write(f"! r2SCAN-3c {solv_spec} NEB-CI\n")
        f.write(f"%pal nprocs {nprocs} end\n")
        f.write(f"%neb\n  NImages {n_images}\n  product \"{prod_file}\"\nend\n")
        f.write(f"* xyz {model.charge} {model.multiplicity}\n")
        for sym, pos in zip(symbols, r_pos):
            f.write(f"  {sym:<2} {pos[0]:12.6f} {pos[1]:12.6f} {pos[2]:12.6f}\n")
        f.write("*\n")

    with open(out_file, "w") as out_fh:
        subprocess.run([ORCA_BIN, inp_file], stdout=out_fh, stderr=subprocess.STDOUT, cwd=tmpdir)

    trj_file = os.path.join(tmpdir, "orca_neb_MEP_trj.xyz")
    if not os.path.exists(trj_file):
        shutil.rmtree(tmpdir, ignore_errors=True)
        return None

    raw_frames = parse_orca_trj_file(trj_file)
    if not raw_frames:
        shutil.rmtree(tmpdir, ignore_errors=True)
        return None

    energies = [f["energy_ev"] for f in raw_frames]
    ts_idx = int(np.argmax(energies))
    res_traj = build_trajectory_result(raw_frames, ts_idx, model, atoms, log, energy_type="neb_ci")
    shutil.rmtree(tmpdir, ignore_errors=True)
    return res_traj


def run_orca_thermo_profile(atoms: Any, model: Any, solvent: str, log: Any, max_steps: int = 30, dx: float = 0.08, nprocs: int = 4) -> Optional[Dict[str, Any]]:
    """Run ORCA 6.1 Freq calculation on TS and endpoints to yield standard-state Gibbs free energy ΔG‡."""
    log(f"\n=== ORCA 6.1 Thermochemical ΔG Profile (r2SCAN-3c Freq, solvent={solvent.upper() if solvent else 'GAS'}) ===")
    if not os.path.exists(ORCA_BIN):
        log(f"  ERROR: ORCA binary not found at {ORCA_BIN}")
        return None

    from ..irc_runner import run_irc_path
    base_traj = run_irc_path(atoms, model, log, max_steps=max_steps, dx=dx, relax_fragments=True, engine="xtb")
    if not base_traj or not base_traj.get("frames"):
        return None

    ts_idx = base_traj.get("ts_frame_index", len(base_traj["frames"]) // 2)
    pos_ts = np.array(base_traj["frames"][ts_idx]["positions"])
    pos_r = np.array(base_traj["frames"][0]["positions"])
    pos_p = np.array(base_traj["frames"][-1]["positions"])

    ts_res = run_orca_calc(model.symbols, pos_ts, model.charge, model.multiplicity, solvent,
                           "Freq", log=log, name="ts_freq", nprocs=nprocs)

    if ts_res.get("gibbs_eh") is None:
        eval_orca_dft_profile(base_traj["frames"], model, solvent, log, ts_index=ts_idx, nprocs=nprocs)
        return base_traj

    g_ts = ts_res["gibbs_eh"]
    e_ts_orca = ts_res.get("energy_eh")
    imag_freqs = ts_res.get("imaginary_freqs", [])
    std_comp_kcal = 1.894  # 1 atm -> 1 M standard state per translating solute molecule

    def _run_endpoint_frags(mols_list, idx_fn, pos_end, prefix):
        g_sum, corr_sum, ok = 0.0, 0.0, True
        if len(mols_list) > 1:
            for fi, pm in enumerate(mols_list):
                f_idxs = idx_fn(fi)
                if not f_idxs:
                    continue
                chg = int(sum(a.GetFormalCharge() for a in pm.GetAtoms()))
                mult = int(sum(a.GetNumRadicalElectrons() for a in pm.GetAtoms())) + 1
                syms = [model.symbols[k] for k in f_idxs]
                f_res = run_orca_calc(
                    syms, pos_end[f_idxs], chg, mult, solvent, "Freq",
                    log=log, name=f"{prefix}_frag_{fi+1}", nprocs=nprocs,
                )
                if f_res.get("gibbs_eh") is not None and f_res.get("energy_eh") is not None:
                    g_sum += f_res["gibbs_eh"] + (std_comp_kcal / HARTREE_TO_KCAL)
                    corr_sum += (f_res["gibbs_eh"] - f_res["energy_eh"]) * HARTREE_TO_KCAL + std_comp_kcal
                else:
                    ok = False
        else:
            f_res = run_orca_calc(
                model.symbols, pos_end, model.charge, model.multiplicity, solvent, "Freq",
                log=log, name=f"{prefix}_freq", nprocs=nprocs,
            )
            if f_res.get("gibbs_eh") is not None and f_res.get("energy_eh") is not None:
                g_sum = f_res["gibbs_eh"] + (std_comp_kcal / HARTREE_TO_KCAL)
                corr_sum = (f_res["gibbs_eh"] - f_res["energy_eh"]) * HARTREE_TO_KCAL + std_comp_kcal
            else:
                ok = False
        return g_sum, corr_sum, ok

    g_reac, g_corr_r_orca, ok_r = _run_endpoint_frags(
        model.r_mols,
        lambda fi: [k for k in range(model.n_atoms) if model.frag_of[k] == fi],
        pos_r,
        "reactant",
    )
    g_prod, g_corr_p_orca, ok_p = _run_endpoint_frags(
        model.p_mols,
        lambda fi: [k for k in range(model.n_atoms) if model.r2p.get(k, (-1, -1))[0] == fi],
        pos_p,
        "product",
    )
    g_ts_soln = g_ts + (std_comp_kcal / HARTREE_TO_KCAL)
    g_corr_override = None
    if ok_r and ok_p and e_ts_orca is not None:
        g_corr_ts_orca = (g_ts - e_ts_orca) * HARTREE_TO_KCAL + std_comp_kcal
        g_corr_override = (g_corr_r_orca, g_corr_ts_orca, g_corr_p_orca)

    barrier_fwd_kcal = (g_ts_soln - g_reac) * HARTREE_TO_KCAL if ok_r else 0.0
    barrier_rev_kcal = (g_ts_soln - g_prod) * HARTREE_TO_KCAL if ok_p else 0.0
    delta_g_rxn_kcal = (g_prod - g_reac) * HARTREE_TO_KCAL if (ok_r and ok_p) else 0.0

    # Evaluate true DFT electronic energies across the IRC frames instead of synthesizing smoothstep curves
    eval_orca_dft_profile(base_traj["frames"], model, solvent, log, ts_index=ts_idx, nprocs=nprocs)
    from ..free_energy_engine import compute_pathway_free_energy
    base_traj = compute_pathway_free_energy(
        base_traj, model, solvent=solvent, log_fn=log, g_corr_override=g_corr_override
    )

    thermo_info = {
        "source": "orca_freq",
        "energy_type": "gibbs",
        "forward_barrier_kcal": round(float(base_traj["barriers"].get("forward_barrier_kcal", barrier_fwd_kcal)), 2),
        "reverse_barrier_kcal": round(float(base_traj["barriers"].get("reverse_barrier_kcal", barrier_rev_kcal)), 2),
        "reaction_energy_kcal": round(float(base_traj["barriers"].get("reaction_energy_kcal", delta_g_rxn_kcal)), 2),
        "g_ts_eh": round(float(g_ts_soln), 6),
        "g_reactant_eh": round(float(g_reac), 6) if ok_r else None,
        "g_product_eh": round(float(g_prod), 6) if ok_p else None,
        "imaginary_freq_cm": imag_freqs,
        "n_imag": len(imag_freqs)
    }
    base_traj["barriers"].update(thermo_info)
    base_traj["thermo_data"] = thermo_info
    return base_traj
