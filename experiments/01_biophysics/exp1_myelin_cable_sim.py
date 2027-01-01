"""
Experiment 1: Biophysical Double-Cable Simulator for Natural Myelin,
Demyelination, Partial Remyelination, and Synthetic "Myelin Tape" (NanoWrap).

Key physics tested:
- Explicit periaxonal/paranodal seal resistance (R_seal) between axon and sheath
- Internodal wrap capacitance C_wrap = eps0 * eps_r / d_wrap and resistance
- Exposed/hidden fast K+ (Kv1-like) conductance in the internode
- Saltatory conduction velocity (m/s), conduction failure/block, and spike attenuation

Compares:
  1. Healthy natural myelin
  2. Demyelinated bare lesion (MS / GBS-like)
  3. Thin/partial biological remyelination
  4. Synthetic NanoWrap with sealed paranodes
  5. Synthetic NanoWrap with leaky paranodes
Plus a 2D phase diagram over (thickness d_wrap, paranodal seal factor).
"""

import json
import os
import numpy as np
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Physical constants
EPS0 = 8.854187817e-14  # F/cm

# Geometry (representative large CNS/PNS myelinated axon, um -> cm)
N_NODES = 16
LESION_START = 5       # First affected internode index (0..N_NODES-2)
LESION_END = 10        # Exclusive: 5 consecutive internodes affected
D_AXON = 4.0e-4        # 4.0 um inner axon diameter (cm)
L_NODE = 1.0e-4        # 1.0 um node of Ranvier length (cm)
L_INT = 400.0e-4       # 400 um internode length (cm)
N_INT_SEG = 2          # Internodal sub-segments per internode (keeps ODE fast & stable)

# Electrical baseline parameters (cm-based units: mS/cm^2, uF/cm^2, ohm*cm, mV, ms)
R_A = 70.0             # Axoplasmic resistivity (ohm*cm)
C_M_NODE = 1.0         # Nodal membrane capacitance (uF/cm^2)
C_M_INT = 1.0          # Bare internodal axolemma capacitance (uF/cm^2)
G_L_NODE = 7.0         # Nodal leak (mS/cm^2) -> fast recovery
G_L_INT = 0.1          # Internodal axolemma leak (mS/cm^2)
G_NA_NODE = 1200.0     # High density Nav1.6 at Node of Ranvier (mS/cm^2)
G_K_NODE = 80.0        # Nodal K+ conductance (mS/cm^2)
G_KV_INT_BARE = 25.0   # Exposed Kv1.x conductance under demyelination (mS/cm^2)

# Reversal potentials (mV)
E_NA = 55.0
E_K = -82.0
E_L = -72.0
V_REST = -72.0

# Natural healthy myelin baseline (~80 bilayer wraps, ~1.2 um total thickness)
D_MYELIN_HEALTHY_NM = 800.0
EPS_R_MYELIN = 2.5
G_MYELIN_HEALTHY = 0.0015  # mS/cm^2 (very high resistance across intact sheath)

# Periaxonal longitudinal resistance (ohm) representing tight vs leaky paranodal seal.
# A healthy tight paranodal seal prevents nodal current from shunting into the internode.
G_SEAL_HEALTHY_MS = 1.0e-7   # mS (tight paranodal seal -> ~10 Gohm effective shunt)
G_SEAL_LEAKY_MS = 1.5e-4     # mS (severely leaky edge -> current shunts freely under wrap)


def hh_rates(v):
    """Fast mammalian-like nodal Na+ (m, h) and K+ (n) gating kinetics (T ~ 37 C)."""
    # Scaled Hodgkin-Huxley kinetics shifted for mammalian threshold & 37C speed
    q10 = 3.0
    vs = v + 7.0  # shift rest ~ -72 mV to HH -65 mV frame

    # alpha_m, beta_m
    dm = vs + 40.0
    if abs(dm) < 1e-6:
        am = 1.0
    else:
        am = 0.1 * dm / (1.0 - np.exp(-dm / 10.0))
    bm = 4.0 * np.exp(-(vs + 65.0) / 18.0)

    # alpha_h, beta_h
    ah = 0.07 * np.exp(-(vs + 65.0) / 20.0)
    bh = 1.0 / (1.0 + np.exp(-(vs + 35.0) / 10.0))

    # alpha_n, beta_n
    dn = vs + 55.0
    if abs(dn) < 1e-6:
        an = 0.1
    else:
        an = 0.01 * dn / (1.0 - np.exp(-dn / 10.0))
    bn = 0.125 * np.exp(-(vs + 65.0) / 80.0)

    return q10 * am, q10 * bm, q10 * ah, q10 * bh, q10 * an, q10 * bn


def hh_rates_vec(v):
    """Vectorized HH kinetics at ~37 C for fast simulation."""
    q10 = 3.0
    vs = v + 7.0

    dm = vs + 40.0
    am = np.where(np.abs(dm) < 1e-5, 1.0, 0.1 * dm / (1.0 - np.exp(-np.clip(dm, -50, 50) / 10.0)))
    bm = 4.0 * np.exp(-np.clip((vs + 65.0) / 18.0, -50, 50))

    ah = 0.07 * np.exp(-np.clip((vs + 65.0) / 20.0, -50, 50))
    bh = 1.0 / (1.0 + np.exp(-np.clip((vs + 35.0) / 10.0, -50, 50)))

    dn = vs + 55.0
    an = np.where(np.abs(dn) < 1e-5, 0.1, 0.01 * dn / (1.0 - np.exp(-np.clip(dn, -50, 50) / 10.0)))
    bn = 0.125 * np.exp(-np.clip((vs + 65.0) / 80.0, -50, 50))

    return q10 * am, q10 * bm, q10 * ah, q10 * bh, q10 * an, q10 * bn


def wrap_capacitance_uF_cm2(d_nm, eps_r):
    """Parallel-plate approximation for dielectric insulation capacitance (uF/cm^2)."""
    d_cm = d_nm * 1e-7
    return (EPS0 * eps_r / d_cm) * 1e6


def effective_internode_params(d_nm, eps_r, g_wrap_mS_cm2, kv_exposure_frac, seal_factor):
    """
    Effective series capacitance and conductance of the internodal axon + myelin/tape.
    Also incorporates the paranodal seal shunt conductance.

    seal_factor in [0, 1]:
      1.0 -> tight healthy paranodal seal (log-interpolated)
      0.0 -> completely leaky paranodal edge (current shunts freely beneath sheath)
    """
    if d_nm <= 0.0:
        # Bare demyelinated axon
        c_eff = C_M_INT
        g_eff = G_L_INT + G_KV_INT_BARE
        kv_frac = 1.0
        g_shunt = 0.0
    else:
        c_wrap = wrap_capacitance_uF_cm2(d_nm, eps_r)
        # Series combination: axolemma + insulating wrap
        c_eff = (C_M_INT * c_wrap) / (C_M_INT + c_wrap)
        # Shunt conductance across sheath itself
        g_eff = (G_L_INT * g_wrap_mS_cm2) / (G_L_INT + g_wrap_mS_cm2) if g_wrap_mS_cm2 > 0 else G_L_INT
        kv_frac = kv_exposure_frac
        # Log-interpolate paranodal shunt conductance
        log_g = np.log10(G_SEAL_LEAKY_MS) * (1.0 - seal_factor) + np.log10(G_SEAL_HEALTHY_MS) * seal_factor
        g_shunt = 10.0 ** log_g
    return c_eff, g_eff, kv_frac, g_shunt


def simulate_axon(
    lesion_d_nm=0.0,
    lesion_eps_r=2.5,
    lesion_g_wrap=0.002,
    lesion_kv_exposure=1.0,
    lesion_seal_factor=0.0,
    lesion_start=LESION_START,
    lesion_end=LESION_END,
    t_end_ms=2.5,
    dt_ms=0.005,
    record_traces=False,
):
    """
    Simulate saltatory action potential propagation along a myelinated axon
    with a focal lesion from internode [lesion_start, lesion_end).

    Returns a dict with conduction velocity (m/s), peak amplitudes,
    status ('propagated' | 'blocked'), and optional voltage traces.
    """
    # Compartment geometry: node, int_seg_0, int_seg_1, node, ...
    # Total compartments = N_NODES + (N_NODES - 1) * N_INT_SEG
    n_int = N_NODES - 1
    n_comp = N_NODES + n_int * N_INT_SEG

    is_node = np.zeros(n_comp, dtype=bool)
    comp_len = np.zeros(n_comp)
    c_m_area = np.zeros(n_comp)      # uF/cm^2
    g_l_area = np.zeros(n_comp)      # mS/cm^2
    g_kv_area = np.zeros(n_comp)     # mS/cm^2 (exposed Kv1.x)
    g_seal_shunt = np.zeros(n_comp)  # mS (extra paranodal leak to extracellular ground)

    # Healthy baseline internode
    c_h, g_h, _, gs_h = effective_internode_params(
        D_MYELIN_HEALTHY_NM, EPS_R_MYELIN, G_MYELIN_HEALTHY, 0.0, 1.0
    )
    # Lesion internode
    c_les, g_les, kv_f, gs_les = effective_internode_params(
        lesion_d_nm, lesion_eps_r, lesion_g_wrap, lesion_kv_exposure, lesion_seal_factor
    )

    node_indices = []
    idx = 0
    for i in range(N_NODES):
        is_node[idx] = True
        comp_len[idx] = L_NODE
        c_m_area[idx] = C_M_NODE
        g_l_area[idx] = G_L_NODE
        g_kv_area[idx] = 0.0
        g_seal_shunt[idx] = 0.0
        node_indices.append(idx)
        idx += 1

        if i < n_int:
            in_lesion = (lesion_start <= i < lesion_end)
            seg_len = L_INT / N_INT_SEG
            for _ in range(N_INT_SEG):
                is_node[idx] = False
                comp_len[idx] = seg_len
                if in_lesion:
                    c_m_area[idx] = c_les
                    g_l_area[idx] = g_les
                    g_kv_area[idx] = G_KV_INT_BARE * kv_f
                    # When paranode is leaky, axial/periaxonal shunt drains current out
                    # of the internode & unmasks Kv1 underneath the sheath.
                    g_seal_shunt[idx] = gs_les
                else:
                    c_m_area[idx] = c_h
                    g_l_area[idx] = g_h
                    g_kv_area[idx] = 0.0
                    g_seal_shunt[idx] = gs_h
                idx += 1

    node_indices = np.array(node_indices)
    area = np.pi * D_AXON * comp_len  # cm^2
    c_total = c_m_area * area         # uF

    # Axial conductance between adjacent compartments (mS)
    cross_area = np.pi * (D_AXON / 2.0) ** 2
    g_axial = np.zeros(n_comp - 1)
    for k in range(n_comp - 1):
        dist = 0.5 * (comp_len[k] + comp_len[k + 1])
        r_ax_ohm = R_A * dist / cross_area
        g_axial[k] = 1000.0 / r_ax_ohm  # mS

    # State variables
    v = np.full(n_comp, V_REST)
    am, bm, ah, bh, an, bn = hh_rates_vec(v)
    m = am / (am + bm)
    h = ah / (ah + bh)
    n = an / (an + bn)

    # Stimulation at node 0 (suprathreshold intracellular pulse)
    stim_i_nA = 0.8  # nA
    stim_i_uA = stim_i_nA * 1e-3  # uA -> with uF & mS: dV/dt (mV/ms) = I(uA) / C(uF)

    n_steps = int(t_end_ms / dt_ms)
    t_cross = np.full(N_NODES, np.nan)
    v_peak_node = np.full(N_NODES, V_REST)

    # Precompute constant axial tridiagonal contributions (Hines / Backward Euler)
    # Equation per compartment k:
    #   (C_k/dt + sum(g_ax) + g_tot_k) * V_new_k - g_ax_{k-1}*V_new_{k-1} - g_ax_k*V_new_{k+1}
    #     = (C_k/dt) * V_old_k + sum(g_chan * E_chan) + I_stim_k
    c_over_dt = c_total / dt_ms
    diag_ax = np.zeros(n_comp)
    diag_ax[:-1] += g_axial
    diag_ax[1:] += g_axial
    ab = np.zeros((3, n_comp))
    ab[0, 1:] = -g_axial   # superdiagonal
    ab[2, :-1] = -g_axial  # subdiagonal

    int_mask = ~is_node
    g_l_total = g_l_area * area  # mS
    an_area = area[is_node]
    ai = area[int_mask]
    g_kv_i_max = g_kv_area[int_mask] * ai
    g_shunt_i = g_seal_shunt[int_mask]

    save_every = 4
    traces_t = []
    traces_v = []

    for step in range(n_steps):
        t = step * dt_ms

        # Active conductances (mS) at current gating state
        g_na = G_NA_NODE * (m[is_node] ** 3) * h[is_node] * an_area
        g_k = G_K_NODE * (n[is_node] ** 4) * an_area
        g_kv = g_kv_i_max * (n[int_mask] ** 4)

        g_tot = g_l_total.copy()
        g_tot[is_node] += g_na + g_k
        g_tot[int_mask] += g_kv + g_shunt_i

        rhs = c_over_dt * v + g_l_total * E_L
        rhs[is_node] += g_na * E_NA + g_k * E_K
        rhs[int_mask] += g_kv * E_K + g_shunt_i * E_L

        if 0.1 <= t <= 0.35:
            rhs[node_indices[0]] += stim_i_uA

        ab[1, :] = c_over_dt + diag_ax + g_tot
        v = solve_banded((1, 1), ab, rhs, overwrite_ab=False, overwrite_b=True, check_finite=False)

        # Update gating variables (Rush-Larsen exponential integration)
        am, bm, ah, bh, an, bn = hh_rates_vec(v)
        m = m + (1.0 - np.exp(-(am + bm) * dt_ms)) * (am / (am + bm) - m)
        h = h + (1.0 - np.exp(-(ah + bh) * dt_ms)) * (ah / (ah + bh) - h)
        n = n + (1.0 - np.exp(-(an + bn) * dt_ms)) * (an / (an + bn) - n)

        # Record metrics at nodes
        vn_now = v[node_indices]
        v_peak_node = np.maximum(v_peak_node, vn_now)
        crossed = np.isnan(t_cross) & (vn_now >= -10.0)
        t_cross[crossed] = t

        if record_traces and (step % save_every == 0):
            traces_t.append(t)
            traces_v.append(vn_now.copy())

    # Evaluate conduction across the lesion (node 2 -> node 13)
    start_node = 2
    end_node = 13
    propagated = (
        not np.isnan(t_cross[start_node])
        and not np.isnan(t_cross[end_node])
        and (t_cross[end_node] > t_cross[start_node])
        and (v_peak_node[end_node] >= 0.0)
    )

    if propagated:
        dist_m = (end_node - start_node) * (L_INT + L_NODE) * 1e-2  # cm -> m
        dt_s = (t_cross[end_node] - t_cross[start_node]) * 1e-3    # ms -> s
        cv_ms = float(dist_m / dt_s)
        status = "propagated"
    else:
        cv_ms = 0.0
        status = "blocked"

    result = {
        "status": status,
        "conduction_velocity_ms": round(cv_ms, 3),
        "peak_post_lesion_mV": round(float(v_peak_node[end_node]), 2),
        "t_cross_ms": [None if np.isnan(x) else round(float(x), 4) for x in t_cross],
        "wrap_capacitance_nF_cm2": round(float(wrap_capacitance_uF_cm2(lesion_d_nm, lesion_eps_r) * 1e3), 2) if lesion_d_nm > 0 else None,
    }
    if record_traces:
        result["traces_t"] = np.array(traces_t)
        result["traces_v"] = np.array(traces_v)
    return result


def main():
    out_dir = os.environ.get("MYELIN_OUT_DIR", ".")
    os.makedirs(out_dir, exist_ok=True)

    print("=== Experiment 1: Biophysical Myelin & Synthetic Tape Simulation ===")

    # 1. Core 5-scenario benchmark
    scenarios = {
        "Healthy natural myelin": dict(
            lesion_d_nm=D_MYELIN_HEALTHY_NM, lesion_eps_r=2.5,
            lesion_g_wrap=G_MYELIN_HEALTHY, lesion_kv_exposure=0.0, lesion_seal_factor=1.0,
        ),
        "Demyelinated bare axon (MS/GBS)": dict(
            lesion_d_nm=0.0, lesion_eps_r=2.5,
            lesion_g_wrap=100.0, lesion_kv_exposure=1.0, lesion_seal_factor=0.0,
        ),
        "Thin biological remyelination (150 nm)": dict(
            lesion_d_nm=150.0, lesion_eps_r=2.5,
            lesion_g_wrap=0.005, lesion_kv_exposure=0.1, lesion_seal_factor=0.85,
        ),
        "Synthetic NanoWrap — sealed paranode": dict(
            lesion_d_nm=200.0, lesion_eps_r=2.5,
            lesion_g_wrap=0.001, lesion_kv_exposure=0.05, lesion_seal_factor=0.95,
        ),
        "Synthetic NanoWrap — leaky paranode": dict(
            lesion_d_nm=200.0, lesion_eps_r=2.5,
            lesion_g_wrap=0.001, lesion_kv_exposure=0.8, lesion_seal_factor=0.05,
        ),
    }

    summary = {"scenarios": {}}
    trace_store = {}
    for name, params in scenarios.items():
        res = simulate_axon(record_traces=True, **params)
        trace_store[name] = (res.pop("traces_t"), res.pop("traces_v"))
        summary["scenarios"][name] = res
        print(f"  [{res['status']:10s}] {name:42s} | CV = {res['conduction_velocity_ms']:6.2f} m/s | Peak = {res['peak_post_lesion_mV']:6.1f} mV")

    # 2. Plot voltage traces at pre-lesion (node 3), mid-lesion (node 7), post-lesion (node 12)
    fig, axes = plt.subplots(len(scenarios), 1, figsize=(10, 11), sharex=True)
    colors = ["#2563eb", "#dc2626", "#16a34a", "#0d9488", "#d97706"]
    for ax, (name, (t, v)), col in zip(axes, trace_store.items(), colors):
        ax.plot(t, v[:, 3], color="#64748b", lw=1.4, label="Node 3 (pre-lesion)")
        ax.plot(t, v[:, 7], color=col, lw=1.8, label="Node 7 (mid-lesion)")
        ax.plot(t, v[:, 12], color="#0f172a", lw=1.8, ls="--", label="Node 12 (post-lesion)")
        res = summary["scenarios"][name]
        cv_txt = f"CV = {res['conduction_velocity_ms']:.2f} m/s" if res["status"] == "propagated" else "CONDUCTION BLOCK"
        ax.set_title(f"{name}  —  {cv_txt}", fontsize=10.5, fontweight="bold", loc="left")
        ax.set_ylim(-95, 65)
        ax.set_xlim(0, 1.5)
        ax.set_ylabel("mV", fontsize=9)
        ax.grid(alpha=0.25)
        if ax is axes[0]:
            ax.legend(loc="upper right", fontsize=8, ncol=3)
    axes[-1].set_xlabel("Time (ms)", fontsize=10)
    fig.suptitle("Saltatory Action Potential Propagation Across a 5-Internode Lesion", fontsize=13, fontweight="bold", y=0.995)
    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "voltage_traces.png"), dpi=160)
    plt.close(fig)

    # 3. 2D Phase Diagram: Thickness (d_wrap) vs. Paranodal Seal Quality
    d_grid = np.array([20, 40, 70, 100, 150, 200, 300, 400, 600, 800])  # nm
    seal_grid = np.linspace(0.0, 1.0, 11)
    cv_matrix = np.zeros((len(seal_grid), len(d_grid)))
    for i, sf in enumerate(seal_grid):
        kv_exp = 0.85 * (1.0 - sf)  # leaky edges expose Kv1.x underneath
        for j, d_nm in enumerate(d_grid):
            res = simulate_axon(
                lesion_d_nm=float(d_nm),
                lesion_eps_r=2.5,
                lesion_g_wrap=0.001,
                lesion_kv_exposure=float(kv_exp),
                lesion_seal_factor=float(sf),
            )
            cv_matrix[i, j] = res["conduction_velocity_ms"]

    summary["phase_diagram"] = {
        "thickness_nm": d_grid.tolist(),
        "seal_factor": [round(float(x), 2) for x in seal_grid],
        "cv_matrix_ms": np.round(cv_matrix, 3).tolist(),
    }

    fig, ax = plt.subplots(figsize=(9, 6))
    cmap = LinearSegmentedColormap.from_list("myelin", ["#7f1d1d", "#f59e0b", "#10b981", "#0f766e"])
    im = ax.imshow(
        cv_matrix,
        origin="lower",
        aspect="auto",
        extent=[0, len(d_grid) - 1, 0, len(seal_grid) - 1],
        cmap=cmap,
        vmin=0,
        vmax=max(cv_matrix.max(), 1.0),
    )
    ax.set_xticks(range(len(d_grid)))
    ax.set_xticklabels([str(d) for d in d_grid])
    ax.set_yticks(range(len(seal_grid)))
    ax.set_yticklabels([f"{s:.1f}" for s in seal_grid])
    ax.set_xlabel("Synthetic Wrap Thickness d_wrap (nm)  [εr = 2.5]", fontsize=10.5)
    ax.set_ylabel("Paranodal Seal Quality (0 = leaky, 1 = tight)", fontsize=10.5)
    ax.set_title("Conduction Velocity Phase Diagram: Thickness vs. Paranodal Seal", fontsize=12, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Conduction Velocity (m/s)  [0 = BLOCKED]", fontsize=10)

    # Annotate cells
    for i in range(len(seal_grid)):
        for j in range(len(d_grid)):
            val = cv_matrix[i, j]
            txt = "X" if val == 0 else f"{val:.1f}"
            ax.text(j, i, txt, ha="center", va="center", color="white" if val < 0.65 * cv_matrix.max() else "black", fontsize=7.5, fontweight="bold")

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "paranodal_phase_diagram.png"), dpi=160)
    plt.close(fig)

    # 4. Dielectric permittivity sweep (at tight seal vs moderate seal, d = 200 nm)
    eps_vals = [2.0, 2.5, 3.0, 4.0, 5.5, 7.0, 10.0]
    cv_tight = []
    cv_mid = []
    cap_vals = []
    for er in eps_vals:
        r_t = simulate_axon(lesion_d_nm=200.0, lesion_eps_r=er, lesion_g_wrap=0.001, lesion_kv_exposure=0.05, lesion_seal_factor=0.95)
        r_m = simulate_axon(lesion_d_nm=200.0, lesion_eps_r=er, lesion_g_wrap=0.001, lesion_kv_exposure=0.25, lesion_seal_factor=0.55)
        cv_tight.append(r_t["conduction_velocity_ms"])
        cv_mid.append(r_m["conduction_velocity_ms"])
        cap_vals.append(r_t["wrap_capacitance_nF_cm2"])

    summary["permittivity_sweep"] = {
        "eps_r": eps_vals,
        "capacitance_nF_cm2": cap_vals,
        "cv_tight_seal_ms": cv_tight,
        "cv_mid_seal_ms": cv_mid,
    }

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.5))
    ax1.plot(eps_vals, cv_tight, "o-", color="#0d9488", lw=2, label="Tight seal (0.95)")
    ax1.plot(eps_vals, cv_mid, "s--", color="#d97706", lw=2, label="Moderate seal (0.55)")
    ax1.axhline(summary["scenarios"]["Healthy natural myelin"]["conduction_velocity_ms"], color="#2563eb", ls=":", label="Healthy baseline")
    ax1.set_xlabel("Relative Permittivity εr (at d = 200 nm)", fontsize=10)
    ax1.set_ylabel("Conduction Velocity (m/s)", fontsize=10)
    ax1.set_title("Effect of Polymer Dielectric Constant", fontsize=11, fontweight="bold")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=8.5)

    # Healthy baseline vs scenarios bar chart
    short_labels = ["Healthy\nmyelin", "Bare\nlesion", "Thin bio\n150 nm", "NanoWrap\nsealed", "NanoWrap\nleaky"]
    cvs = [summary["scenarios"][k]["conduction_velocity_ms"] for k in scenarios.keys()]
    bars = ax2.bar(short_labels, cvs, color=colors, width=0.6)
    for b, val in zip(bars, cvs):
        ax2.text(b.get_x() + b.get_width() / 2, val + 0.25, "BLOCK" if val == 0 else f"{val:.1f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax2.set_ylabel("Conduction Velocity (m/s)", fontsize=10)
    ax2.set_title("Benchmark Summary (5-Internode Lesion)", fontsize=11, fontweight="bold")
    ax2.set_ylim(0, max(cvs) * 1.2 + 0.5)
    ax2.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "dielectric_and_benchmark.png"), dpi=160)
    plt.close(fig)

    with open(os.path.join(out_dir, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\nSaved outputs to {out_dir}")


if __name__ == "__main__":
    main()
