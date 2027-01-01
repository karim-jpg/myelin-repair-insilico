"""
Experiment 1c: Peripheral Nerve / Guillain-Barre Syndrome (GBS) Cable Simulator
Adapts the implicit Hines double-cable model from Experiment 1/1b to a typical
large myelinated peripheral motor axon (Schwann-cell myelin):
  - Axon diameter: 8.0 um (2x CNS Exp 1)
  - Internode length: 800 um (2x CNS Exp 1)
  - Node length: 1.5 um
  - Healthy Schwann myelin thickness: 1200 nm

Compares the same 4 leaky-edge rescue strategies across (thickness, seal_factor):
  1. Baseline NanoWrap (no edge fix)
  2. + Local 4-AP bridge (blocks 85% exposed Kv1)
  3. + NodeLock sealing collar (+0.35 seal recovery)
  4. Combined: Collar + 4-AP (hybrid rescue)
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
EXP1_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "myelin-lab")
sys.path.insert(0, EXP1_DIR)
import exp1_myelin_cable_sim as sim

# Override geometry to peripheral nerve / GBS motor axon (Schwann cell)
sim.D_AXON = 8.0e-4                # 8.0 um axon diameter
sim.L_NODE = 1.5e-4                # 1.5 um node length
sim.L_INT = 800.0e-4               # 800 um internode length
sim.D_MYELIN_HEALTHY_NM = 1200.0   # 1.2 um Schwann-cell myelin sheath
sim.G_MYELIN_HEALTHY = 0.001       # slightly tighter baseline Schwann wrap


def run_pns_fix(d_nm, seal_factor, collar_boost=0.0, kv_block_frac=0.0):
    eff_seal = min(1.0, seal_factor + collar_boost * (1.0 - seal_factor))
    eff_kv = 0.85 * (1.0 - eff_seal) * (1.0 - kv_block_frac)
    res = sim.simulate_axon(
        lesion_d_nm=float(d_nm),
        lesion_eps_r=2.5,
        lesion_g_wrap=0.001,
        lesion_kv_exposure=float(eff_kv),
        lesion_seal_factor=float(eff_seal),
        t_end_ms=3.0,
        dt_ms=0.005,
    )
    return res["conduction_velocity_ms"]


def main():
    out_dir = os.environ.get("MYELIN_OUT_DIR", ".")
    os.makedirs(out_dir, exist_ok=True)

    # First check healthy PNS & bare GBS lesion baselines
    healthy_res = sim.simulate_axon(
        lesion_d_nm=1200.0, lesion_eps_r=2.5, lesion_g_wrap=0.001,
        lesion_kv_exposure=0.0, lesion_seal_factor=1.0, t_end_ms=3.0, dt_ms=0.005,
    )
    bare_res = sim.simulate_axon(
        lesion_d_nm=0.0, lesion_eps_r=2.5, lesion_g_wrap=100.0,
        lesion_kv_exposure=1.0, lesion_seal_factor=0.0, t_end_ms=3.0, dt_ms=0.005,
    )
    print(f"=== Experiment 1c: Peripheral Nerve / GBS Motor Axon (8 um, 800 um internode) ===", flush=True)
    print(f"  Healthy Schwann myelin (1200 nm): {healthy_res['status']:10s} | CV = {healthy_res['conduction_velocity_ms']:.2f} m/s", flush=True)
    print(f"  Bare GBS lesion (5 internodes)  : {bare_res['status']:10s} | CV = {bare_res['conduction_velocity_ms']:.2f} m/s", flush=True)

    d_grid = np.array([20, 40, 70, 100, 150, 200, 300, 400, 600, 800])
    seal_grid = np.linspace(0.0, 1.0, 11)
    strategies = [
        ("1. Baseline NanoWrap\n(no edge fix)", dict(collar_boost=0.0, kv_block_frac=0.0)),
        ("2. + Local 4-AP bridge\n(blocks 85% exposed Kv1)", dict(collar_boost=0.0, kv_block_frac=0.85)),
        ("3. + NodeLock sealing collar\n(+0.35 seal recovery)", dict(collar_boost=0.35, kv_block_frac=0.0)),
        ("4. Combined: Collar + 4-AP\n(hybrid rescue)", dict(collar_boost=0.35, kv_block_frac=0.85)),
    ]

    summary = {
        "geometry": {"axon_um": 8.0, "internode_um": 800.0, "node_um": 1.5, "healthy_myelin_nm": 1200.0},
        "healthy_cv_ms": healthy_res["conduction_velocity_ms"],
        "bare_lesion_status": bare_res["status"],
        "thickness_nm": d_grid.tolist(),
        "seal_factor": [round(float(x), 2) for x in seal_grid],
        "strategies": {},
    }
    matrices = []
    idx_200 = int(np.where(d_grid == 200)[0][0])

    for label, kw in strategies:
        mat = np.zeros((len(seal_grid), len(d_grid)))
        for i, sf in enumerate(seal_grid):
            for j, d_nm in enumerate(d_grid):
                mat[i, j] = run_pns_fix(d_nm, sf, **kw)
        matrices.append((label, mat))
        pct_pass = 100.0 * np.mean(mat > 0.0)
        pass_seals = [float(seal_grid[i]) for i in range(len(seal_grid)) if mat[i, idx_200] > 0]
        min_seal_200 = round(min(pass_seals), 2) if pass_seals else None
        key = label.replace("\n", " ")
        summary["strategies"][key] = {
            "pct_design_space_propagating": round(float(pct_pass), 1),
            "min_seal_at_200nm": min_seal_200,
            "cv_at_200nm_seal_0.5": round(float(mat[5, idx_200]), 2),
            "cv_matrix_ms": np.round(mat, 3).tolist(),
        }
        print(f"  {key:46s} | pass={pct_pass:5.1f}% | min_seal@200nm={min_seal_200} | CV@0.5={mat[5, idx_200]:5.2f} m/s", flush=True)

    cmap = LinearSegmentedColormap.from_list("pns", ["#7f1d1d", "#f59e0b", "#10b981", "#0f766e"])
    vmax = max(m.max() for _, m in matrices)
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5), sharex=True, sharey=True)
    for ax, (label, mat) in zip(axes.flat, matrices):
        im = ax.imshow(mat, origin="lower", aspect="auto", cmap=cmap, vmin=0, vmax=max(vmax, 1.0))
        ax.set_xticks(range(len(d_grid)))
        ax.set_xticklabels([str(d) for d in d_grid], fontsize=8.5)
        ax.set_yticks(range(len(seal_grid)))
        ax.set_yticklabels([f"{s:.1f}" for s in seal_grid], fontsize=8.5)
        pct = 100.0 * np.mean(mat > 0.0)
        ax.set_title(f"{label}  [Works in {pct:.0f}% of space]", fontsize=10.5, fontweight="bold")
        for i in range(len(seal_grid)):
            for j in range(len(d_grid)):
                val = mat[i, j]
                txt = "X" if val == 0 else f"{val:.1f}"
                ax.text(j, i, txt, ha="center", va="center", fontsize=6.5, fontweight="bold",
                        color="white" if val < 0.65 * vmax else "black")

    fig.text(0.5, 0.02, "Synthetic Wrap Thickness d_wrap (nm)  [εr = 2.5]", ha="center", fontsize=11, fontweight="bold")
    fig.text(0.02, 0.5, "Initial Paranodal Seal Quality (0 = leaky, 1 = tight)", va="center", rotation="vertical", fontsize=11, fontweight="bold")
    plt.subplots_adjust(left=0.07, right=0.83, bottom=0.08, top=0.90, wspace=0.08, hspace=0.22)
    cax = fig.add_axes([0.855, 0.16, 0.022, 0.66])
    cbar = fig.colorbar(im, cax=cax)
    cbar.set_label("Conduction Velocity (m/s)  [X = BLOCKED]", fontsize=10)
    fig.suptitle(
        f"Experiment 1c: Peripheral Nerve / GBS Motor Axon (Healthy CV = {healthy_res['conduction_velocity_ms']:.1f} m/s)",
        fontsize=13.5, fontweight="bold", y=0.97,
    )
    fig.savefig(os.path.join(out_dir, "exp1c_pns_gbs_comparison.png"), dpi=160)
    plt.close(fig)

    with open(os.path.join(out_dir, "exp1c_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"=== Saved Exp 1c outputs to {out_dir} ===", flush=True)


if __name__ == "__main__":
    main()
