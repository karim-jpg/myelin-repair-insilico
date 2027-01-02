"""
Experiment 1e: Independent Biophysical Validation & 4-AP Local-Concentration (Hill) Model
CPU-only validation of Exp 1-1d (implicit Hines double-cable simulator):

  1. Hursh (1939) scaling: CV vs outer fiber diameter D (m/s per um, linearity R^2)
  2. Rushton (1951) g-ratio optimum: CV vs g = d/D at fixed outer diameter D = 8.0 um
  3. Lesion-length block threshold: CV & propagation across 1, 2, 3, 4, 5 bare internodes
  4. Hill-equation local 4-AP concentration model replacing assumed "85% block":
       block([4-AP]) = [4-AP]^n / ([4-AP]^n + IC50^n)
     with published recombinant Kv1.1/Kv1.2 midpoint IC50 = 200 uM (170-242 uM Kv1.1;
     230-399 uM Kv1.2), Hill n = 1.0, comparing:
       - Systemic oral dalfampridine CSF (~0.25 uM; ~0.12% block)
       - Low local elution (10 uM, 50 uM)
       - Therapeutic local cuff target (200 uM = 50% block, 500 uM = 71% block, 1.13 mM = 85% block)

NOTE: Exploratory biophysical modeling only - not dosing or clinical advice.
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

OUT_DIR = os.environ.get("MYELIN_OUT_DIR", ".")
os.makedirs(OUT_DIR, exist_ok=True)


def set_geom(d_axon_um, l_int_um, l_node_um, d_myelin_nm):
    sim.D_AXON = d_axon_um * 1e-4
    sim.L_INT = l_int_um * 1e-4
    sim.L_NODE = l_node_um * 1e-4
    sim.D_MYELIN_HEALTHY_NM = float(d_myelin_nm)
    sim.G_MYELIN_HEALTHY = 0.0015


def hursh_benchmark():
    """CV vs outer fiber diameter D with constant g = 0.7 and L_int = 100 * d_axon."""
    D_vals = [2.0, 4.0, 6.0, 8.0, 10.0, 12.0]  # um
    g = 0.7
    cvs = []
    for D in D_vals:
        d_ax = g * D
        d_myelin_nm = 0.5 * (D - d_ax) * 1000.0
        l_int = 100.0 * d_ax
        set_geom(d_ax, l_int, 1.0, d_myelin_nm)
        r = sim.simulate_axon(
            lesion_d_nm=d_myelin_nm, lesion_eps_r=2.5, lesion_g_wrap=0.0015,
            lesion_kv_exposure=0.0, lesion_seal_factor=1.0, t_end_ms=4.0, dt_ms=0.005,
        )
        cvs.append(r["conduction_velocity_ms"])
    D_arr, cv_arr = np.array(D_vals), np.array(cvs)
    slope, intercept = np.polyfit(D_arr, cv_arr, 1)
    pred = slope * D_arr + intercept
    r2 = 1.0 - np.sum((cv_arr - pred) ** 2) / np.sum((cv_arr - cv_arr.mean()) ** 2)
    return {
        "D_outer_um": D_vals,
        "cv_ms": [round(float(x), 3) for x in cvs],
        "linear_slope_ms_per_um": round(float(slope), 3),
        "intercept_ms": round(float(intercept), 3),
        "R2": round(float(r2), 4),
        "hursh_reference_slope": "4.5-6.0 m/s per um (mammalian A-fibers at 37 C)",
    }


def rushton_gratio_benchmark():
    """Fixed outer diameter D = 8.0 um, varying g = d/D from 0.35 to 0.90."""
    D_fixed = 8.0
    g_vals = [0.35, 0.45, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]
    cvs = []
    for g in g_vals:
        d_ax = g * D_fixed
        d_myelin_nm = 0.5 * (D_fixed - d_ax) * 1000.0
        l_int = 100.0 * d_ax
        set_geom(d_ax, l_int, 1.2, d_myelin_nm)
        r = sim.simulate_axon(
            lesion_d_nm=d_myelin_nm, lesion_eps_r=2.5, lesion_g_wrap=0.0015,
            lesion_kv_exposure=0.0, lesion_seal_factor=1.0, t_end_ms=4.0, dt_ms=0.005,
        )
        cvs.append(r["conduction_velocity_ms"])
    best_idx = int(np.argmax(cvs))
    return {
        "D_outer_um": D_fixed,
        "g_ratios": g_vals,
        "cv_ms": [round(float(x), 3) for x in cvs],
        "optimal_g": g_vals[best_idx],
        "peak_cv_ms": round(float(cvs[best_idx]), 3),
        "rushton_reference_optimum": "0.60-0.70 (Rushton 1951)",
    }


def lesion_length_benchmark():
    """Propagation vs consecutive bare demyelinated internodes (CNS 4 um, 400 um internode)."""
    set_geom(4.0, 400.0, 1.0, 800.0)
    out = []
    for k in (0, 1, 2, 3, 4, 5):
        r = sim.simulate_axon(
            lesion_d_nm=0.0 if k > 0 else 800.0,
            lesion_eps_r=2.5,
            lesion_g_wrap=100.0 if k > 0 else 0.0015,
            lesion_kv_exposure=1.0 if k > 0 else 0.0,
            lesion_seal_factor=0.0 if k > 0 else 1.0,
            lesion_start=5,
            lesion_end=5 + k,
            t_end_ms=3.0,
            dt_ms=0.005,
        )
        out.append({"n_bare_internodes": k, "status": r["status"], "cv_ms": r["conduction_velocity_ms"]})
    return out


def hill_block(conc_uM, ic50_uM=200.0, n_hill=1.0):
    return (conc_uM ** n_hill) / (conc_uM ** n_hill + ic50_uM ** n_hill)


def local_4ap_hill_model():
    """Replace assumed 85% block with Hill equation [4-AP] curve (IC50 = 200 uM, Kv1.1/1.2)."""
    concs_uM = [0.0, 0.25, 1.0, 10.0, 50.0, 200.0, 500.0, 1133.0]
    collars = [0.0, 0.20, 0.35, 0.50]
    d_grid = np.array([20, 40, 70, 100, 150, 200, 300, 400, 600, 800], dtype=float)
    seal_grid = np.linspace(0.0, 1.0, 11)

    set_geom(4.0, 400.0, 1.0, 800.0)
    h_cv = sim.simulate_axon(
        lesion_d_nm=800.0, lesion_eps_r=2.5, lesion_g_wrap=0.0015,
        lesion_kv_exposure=0.0, lesion_seal_factor=1.0, t_end_ms=2.5, dt_ms=0.005,
    )["conduction_velocity_ms"]

    mat50 = np.zeros((len(collars), len(concs_uM)))
    blocks = [round(hill_block(c), 4) for c in concs_uM]
    for ci, cb in enumerate(collars):
        for bi, bf in enumerate(blocks):
            cvs = []
            for sf in seal_grid:
                eff_seal = min(1.0, sf + cb * (1.0 - sf))
                eff_kv = 0.85 * (1.0 - eff_seal) * (1.0 - bf)
                for d_nm in d_grid:
                    r = sim.simulate_axon(
                        lesion_d_nm=float(d_nm), lesion_eps_r=2.5, lesion_g_wrap=0.001,
                        lesion_kv_exposure=float(eff_kv), lesion_seal_factor=float(eff_seal),
                        t_end_ms=2.5, dt_ms=0.005,
                    )
                    cvs.append(r["conduction_velocity_ms"])
            mat50[ci, bi] = round(float(100.0 * np.mean(np.array(cvs) >= 0.50 * h_cv)), 1)

    return {
        "assumptions": {
            "IC50_uM": 200.0,
            "IC50_range_literature": "Kv1.1: 170-242 uM; Kv1.2: 230-399 uM (recombinant human channels)",
            "Hill_n": 1.0,
            "systemic_dalfampridine_CSF_uM": 0.25,
            "note": "0.25 uM oral CSF yields only ~0.12% block under simple Hill equation; 85% block requires ~1.13 mM local concentration (~4,500x systemic CSF), reinforcing strict local delivery.",
        },
        "concentrations_uM": concs_uM,
        "hill_block_fraction": blocks,
        "collar_boost_vals": collars,
        "healthy_cv_ms": h_cv,
        "pct_ge_50pct_healthy_cns": mat50.tolist(),
    }


def main():
    print("=== Experiment 1e: Textbook Benchmarks & 4-AP Hill Model ===", flush=True)
    hursh = hursh_benchmark()
    print(f"Hursh scaling: slope={hursh['linear_slope_ms_per_um']} m/s/um, R2={hursh['R2']}", flush=True)
    rushton = rushton_gratio_benchmark()
    print(f"Rushton g-ratio: optimal g={rushton['optimal_g']}, peak CV={rushton['peak_cv_ms']} m/s", flush=True)
    lesion = lesion_length_benchmark()
    print("Lesion-length block threshold:", lesion, flush=True)
    hill = local_4ap_hill_model()
    print("Hill [4-AP] CNS (>=50% healthy) blocks:", hill["hill_block_fraction"], flush=True)
    for c, row in zip(hill["collar_boost_vals"], hill["pct_ge_50pct_healthy_cns"]):
        print(f"  collar={c:.2f}: {row}", flush=True)

    out = {"hursh": hursh, "rushton": rushton, "lesion_length": lesion, "hill_4ap": hill}
    with open(os.path.join(OUT_DIR, "exp1e_validation.json"), "w") as f:
        json.dump(out, f, indent=2)

    # 2x2 publication-grade validation figure
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.0))

    # 1. Hursh
    ax = axes[0, 0]
    D = np.array(hursh["D_outer_um"])
    ax.plot(D, hursh["cv_ms"], "o-", color="#0d9488", lw=2, ms=7, label="Our Hines model")
    ax.plot(D, hursh["linear_slope_ms_per_um"] * D + hursh["intercept_ms"], "--", color="#334155",
            label=f"Fit: {hursh['linear_slope_ms_per_um']:.2f} m/s/µm (R²={hursh['R2']:.3f})")
    ax.set_xlabel("Outer fiber diameter D (µm)")
    ax.set_ylabel("Conduction velocity (m/s)")
    ax.set_title("1. Hursh (1939) Scaling: CV vs Diameter", fontweight="bold")
    ax.grid(alpha=0.25); ax.legend(fontsize=8.5)

    # 2. Rushton
    ax = axes[0, 1]
    ax.plot(rushton["g_ratios"], rushton["cv_ms"], "s-", color="#2563eb", lw=2, ms=6.5)
    ax.axvspan(0.60, 0.70, color="#fef08a", alpha=0.45, label="Rushton (1951) optimum (0.6–0.7)")
    ax.axvline(rushton["optimal_g"], color="#dc2626", ls="--", label=f"Model peak g = {rushton['optimal_g']}")
    ax.set_xlabel("g-ratio (d_axon / D_outer) at fixed D = 8 µm")
    ax.set_ylabel("Conduction velocity (m/s)")
    ax.set_title("2. Rushton (1951) Optimal g-Ratio", fontweight="bold")
    ax.grid(alpha=0.25); ax.legend(fontsize=8.5)

    # 3. Lesion length
    ax = axes[1, 0]
    ks = [x["n_bare_internodes"] for x in lesion]
    cvs = [x["cv_ms"] for x in lesion]
    cols = ["#0d9488" if c > 0 else "#dc2626" for c in cvs]
    ax.bar(ks, cvs, color=cols, width=0.6)
    for k, c in zip(ks, cvs):
        ax.text(k, c + 0.5, "BLOCK" if c == 0 else f"{c:.1f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(ks)
    ax.set_xlabel("Consecutive bare demyelinated internodes (CNS 4 µm)")
    ax.set_ylabel("Conduction velocity (m/s)")
    ax.set_title("3. Demyelination Block Threshold", fontweight="bold")
    ax.set_ylim(0, max(cvs) * 1.2 + 1)
    ax.grid(axis="y", alpha=0.25)

    # 4. Hill [4-AP]
    ax = axes[1, 1]
    x_pos = np.arange(len(hill["concentrations_uM"]))
    for c, row, col in zip(hill["collar_boost_vals"], hill["pct_ge_50pct_healthy_cns"], ["#64748b", "#d97706", "#2563eb", "#0d9488"]):
        ax.plot(x_pos, row, "o-", lw=2, color=col, label=f"Collar boost = {c:.2f}")
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"{c:g}" for c in hill["concentrations_uM"]], fontsize=8)
    ax.axvline(1.0, color="#dc2626", ls=":", lw=1.5, label="Systemic CSF (~0.25 µM)")
    ax.set_xlabel("Local [4-AP] concentration (µM)  [IC50 = 200 µM, Hill n = 1]")
    ax.set_ylabel("% of grid ≥ 50% healthy CV (CNS)")
    ax.set_title("4. Hill-Equation Local [4-AP] Model", fontweight="bold")
    ax.grid(alpha=0.25); ax.legend(fontsize=8)

    plt.suptitle("Experiment 1e: Textbook Biophysical Benchmarks & 4-AP Concentration Model", fontsize=13, fontweight="bold")
    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "exp1e_validation.png"), dpi=160)
    plt.close(fig)
    print(f"=== Saved Exp 1e outputs to {OUT_DIR} ===", flush=True)


if __name__ == "__main__":
    main()
