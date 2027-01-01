"""
Experiment 1d: Sensitivity Sweep over Assumed Collar Strength & 4-AP Kv1 Block Fraction
Addresses peer-review question: "collar_boost = 0.35 and kv_block_frac = 0.85 are inputs.
How much does the simulated benefit depend on those assumptions?"

Sweeps:
  - collar_boost in {0.0, 0.1, 0.2, 0.35, 0.5}
  - kv_block_frac in {0.0, 0.5, 0.7, 0.85}
For both:
  - CNS / MS axon (4 um, 400 um internode, healthy CV = 22.62 m/s)
  - PNS / GBS motor axon (8 um, 800 um internode, healthy CV = 39.18 m/s)

Reports fraction of the sampled grid (d in [20, 800] nm, initial seal in [0.0, 1.0], eps_r = 2.5)
meeting BOTH:
  - Strict threshold: CV >= 50% of healthy velocity
  - Weak threshold:   CV > 0 (any propagated spike >= 0 mV at post-lesion node 13)
Plus exact incremental gain over 4-AP alone (collar_boost = 0.0) at each block fraction.
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import exp1_myelin_cable_sim as sim

D_GRID = np.array([20, 40, 70, 100, 150, 200, 300, 400, 600, 800], dtype=float)
SEAL_GRID = np.linspace(0.0, 1.0, 11)
COLLAR_VALS = [0.0, 0.1, 0.2, 0.35, 0.5]
BLOCK_VALS = [0.0, 0.5, 0.7, 0.85]


def configure_model(mode):
    if mode == "CNS":
        sim.D_AXON = 4.0e-4
        sim.L_NODE = 1.0e-4
        sim.L_INT = 400.0e-4
        sim.D_MYELIN_HEALTHY_NM = 800.0
        sim.G_MYELIN_HEALTHY = 0.0015
    elif mode == "PNS":
        sim.D_AXON = 8.0e-4
        sim.L_NODE = 1.5e-4
        sim.L_INT = 800.0e-4
        sim.D_MYELIN_HEALTHY_NM = 1200.0
        sim.G_MYELIN_HEALTHY = 0.001
    h = sim.simulate_axon(
        lesion_d_nm=sim.D_MYELIN_HEALTHY_NM,
        lesion_eps_r=2.5,
        lesion_g_wrap=sim.G_MYELIN_HEALTHY,
        lesion_kv_exposure=0.0,
        lesion_seal_factor=1.0,
        t_end_ms=3.0 if mode == "PNS" else 2.5,
        dt_ms=0.005,
    )
    return h["conduction_velocity_ms"]


def eval_combo(collar_boost, kv_block_frac, healthy_cv, t_end_ms):
    cvs = []
    for sf in SEAL_GRID:
        eff_seal = min(1.0, sf + collar_boost * (1.0 - sf))
        eff_kv = 0.85 * (1.0 - eff_seal) * (1.0 - kv_block_frac)
        for d_nm in D_GRID:
            r = sim.simulate_axon(
                lesion_d_nm=float(d_nm),
                lesion_eps_r=2.5,
                lesion_g_wrap=0.001,
                lesion_kv_exposure=float(eff_kv),
                lesion_seal_factor=float(eff_seal),
                t_end_ms=t_end_ms,
                dt_ms=0.005,
            )
            cvs.append(r["conduction_velocity_ms"])
    arr = np.array(cvs)
    return (
        round(float(100.0 * np.mean(arr >= 0.50 * healthy_cv)), 1),
        round(float(100.0 * np.mean(arr > 0.0)), 1),
    )


def main():
    out_dir = os.environ.get("MYELIN_OUT_DIR", ".")
    os.makedirs(out_dir, exist_ok=True)

    results = {
        "parameter_box": {"thickness_nm": D_GRID.tolist(), "initial_seal_factor": [round(float(x), 2) for x in SEAL_GRID], "eps_r": 2.5},
        "collar_boost_vals": COLLAR_VALS,
        "kv_block_frac_vals": BLOCK_VALS,
        "models": {},
    }

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.8))
    for row_i, mode in enumerate(("CNS", "PNS")):
        h_cv = configure_model(mode)
        t_end = 3.0 if mode == "PNS" else 2.5
        mat50 = np.zeros((len(COLLAR_VALS), len(BLOCK_VALS)))
        mat0 = np.zeros((len(COLLAR_VALS), len(BLOCK_VALS)))
        print(f"=== {mode} (healthy CV = {h_cv:.2f} m/s) ===", flush=True)
        for ci, cb in enumerate(COLLAR_VALS):
            for bi, bf in enumerate(BLOCK_VALS):
                p50, p0 = eval_combo(cb, bf, h_cv, t_end)
                mat50[ci, bi] = p50
                mat0[ci, bi] = p0
                print(f"  collar={cb:.2f} block={bf:.2f} -> >=50%={p50:5.1f}% | >0={p0:5.1f}%", flush=True)

        delta50 = mat50 - mat50[0:1, :]  # incremental pp over 4-AP alone (collar=0)
        results["models"][mode] = {
            "healthy_cv_ms": h_cv,
            "pct_ge_50pct_healthy": mat50.tolist(),
            "pct_gt_0": mat0.tolist(),
            "delta_ge_50pct_over_4ap_alone": np.round(delta50, 1).tolist(),
        }

        for col_i, (mat, ttl, cmap) in enumerate([
            (mat50, f"{mode}: % reaching ≥50% healthy CV", "viridis"),
            (delta50, f"{mode}: Δ pp vs 4-AP alone (collar=0)", "YlGnBu"),
        ]):
            ax = axes[row_i, col_i]
            ax.imshow(mat, origin="lower", aspect="auto", cmap=cmap)
            ax.set_xticks(range(len(BLOCK_VALS)))
            ax.set_xticklabels([f"{b:.2f}" for b in BLOCK_VALS])
            ax.set_yticks(range(len(COLLAR_VALS)))
            ax.set_yticklabels([f"{c:.2f}" for c in COLLAR_VALS])
            ax.set_xlabel("Assumed 4-AP Kv1 Block Fraction")
            ax.set_ylabel("Assumed Collar Boost")
            ax.set_title(ttl, fontsize=10.5, fontweight="bold")
            for ci in range(len(COLLAR_VALS)):
                for bi in range(len(BLOCK_VALS)):
                    v = mat[ci, bi]
                    fmt = f"+{v:.1f}" if (col_i == 1 and v > 0) else f"{v:.1f}"
                    mid = 0.5 * (mat.min() + mat.max())
                    ax.text(bi, ci, fmt, ha="center", va="center", fontsize=8.5, fontweight="bold",
                            color="white" if (v < mid and col_i == 0) or (v > mid and col_i == 1) else "black")

    fig.suptitle("Experiment 1d: Sensitivity Sweep over Assumed Collar Boost & 4-AP Kv1 Block", fontsize=13, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "exp1d_sensitivity_sweep.png"), dpi=160)
    plt.close(fig)

    with open(os.path.join(out_dir, "exp1d_sensitivity.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"=== Saved Exp 1d outputs to {out_dir} ===", flush=True)


if __name__ == "__main__":
    main()
