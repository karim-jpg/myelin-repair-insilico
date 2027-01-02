"""
Experiment 1f: Independent NEURON Simulator Cross-Check (runs on Kaggle CPU)
Installs standard `neuron` simulator and compares:
  1. The user's `proto.py` CNS (4 um, 400 um) & PNS (8 um, 800 um) sweep over n_lam & gna_scale.
  2. Matched CNS (4 um, 400 um) and PNS (8 um, 800 um) myelinated axons using the same
     geometry, Ra=70 ohm*cm, 37 C, and myelin capacitance as our custom Hines solver (Exp 1).
"""
import json
import os
import subprocess
import sys

print("=== Installing NEURON simulator ===", flush=True)
subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "neuron"])

import numpy as np
from neuron import h

h.load_file("stdrun.hoc")
h.celsius = 37.0

OUT_DIR = os.environ.get("MYELIN_OUT_DIR", ".")
os.makedirs(OUT_DIR, exist_ok=True)


def build(d_ax, L_int, n_nodes=21, L_node=1.0, L_para=3.0, n_lam=60, gna_scale=1.0, Ra=70.0):
    secs = {"node": [], "int": [], "para": []}
    prev = None
    for i in range(n_nodes):
        nd = h.Section(name=f"node{i}")
        nd.L = L_node; nd.diam = d_ax; nd.nseg = 1; nd.Ra = Ra; nd.cm = 1.0
        nd.insert("hh")
        nd.gnabar_hh = 0.12 * gna_scale
        nd.gkbar_hh = 0.036
        nd.gl_hh = 0.0003
        nd.el_hh = -54.3
        if prev is not None:
            nd.connect(prev(1), 0)
        secs["node"].append(nd)
        prev = nd
        if i < n_nodes - 1:
            p1 = h.Section(name=f"p1_{i}")
            p1.L = L_para; p1.diam = d_ax; p1.nseg = 1; p1.Ra = Ra
            p1.insert("pas"); p1.connect(prev(1), 0); prev = p1
            it = h.Section(name=f"int{i}")
            it.L = L_int; it.diam = d_ax; it.nseg = max(1, int(L_int / 20) | 1); it.Ra = Ra
            it.insert("pas"); it.connect(prev(1), 0); prev = it
            p2 = h.Section(name=f"p2_{i}")
            p2.L = L_para; p2.diam = d_ax; p2.nseg = 1; p2.Ra = Ra
            p2.insert("pas"); p2.connect(prev(1), 0); prev = p2
            for s in (p1, it, p2):
                s.cm = 1.0 / n_lam
                s.g_pas = 5e-5 / n_lam
                s.e_pas = -65.0
            secs["para"] += [p1, p2]
            secs["int"].append(it)
    return secs


def run(secs, d_ax, L_int, L_node=1.0, L_para=3.0, amp=1.0, dur=0.1, tstop=4.0, ia=4, ib=13):
    stim = h.IClamp(secs["node"][0](0.5))
    stim.delay = 0.3; stim.dur = dur; stim.amp = amp
    t = h.Vector().record(h._ref_t)
    va = h.Vector().record(secs["node"][ia](0.5)._ref_v)
    vb = h.Vector().record(secs["node"][ib](0.5)._ref_v)
    h.dt = 0.005; h.tstop = tstop; h.v_init = -65.0
    h.finitialize(-65.0)
    h.continuerun(tstop)
    T, A, B = np.array(t), np.array(va), np.array(vb)

    def cross(V, th=-20.0):
        idx = np.where((V[:-1] < th) & (V[1:] >= th))[0]
        if len(idx) == 0:
            return None
        i = idx[0]
        return float(T[i] + (th - V[i]) / (V[i + 1] - V[i]) * (T[i + 1] - T[i]))

    ta, tb = cross(A), cross(B)
    dist = (ib - ia) * (L_int + L_node + 2 * L_para) * 1e-6
    cv = float(dist / ((tb - ta) * 1e-3)) if (ta is not None and tb is not None and B.max() >= 0) else 0.0
    return cv, float(A.max()), float(B.max())


def main():
    print("=== Running NEURON proto.py sweep (CNS & PNS) ===", flush=True)
    proto_rows = []
    for name, (d, L) in {"CNS": (4.0, 400.0), "PNS": (8.0, 800.0)}.items():
        for n_lam in (30, 60, 100):
            for gs in (0.5, 1.0, 2.0):
                for k in list(h.allsec()):
                    h.delete_section(sec=k)
                s = build(d, L, n_lam=n_lam, gna_scale=gs)
                cv, pa, pb = run(s, d, L, amp=1.0)
                proto_rows.append({
                    "model": name, "d_ax_um": d, "L_int_um": L,
                    "n_lam": n_lam, "gna_scale": gs,
                    "cv_ms": round(cv, 3), "peakA_mV": round(pa, 2), "peakB_mV": round(pb, 2),
                })
                print(f"{name:3s} n_lam={n_lam:3d} gna={gs:.1f} -> CV={cv:6.2f} m/s | peakA={pa:6.2f} | peakB={pb:6.2f}", flush=True)

    # Side-by-side comparison against Exp 1 Hines solver baselines
    # Exp 1 CNS healthy: d=4.0, L=400, G_NA=1200 mS/cm2 (gna_scale=10x default HH 0.12 S/cm2), d_myelin=800 nm -> cm ~ 2.77 nF/cm2
    # Exp 1 PNS healthy: d=8.0, L=800, G_NA=1200 mS/cm2, d_myelin=1200 nm -> cm ~ 1.84 nF/cm2
    comparison = []
    for name, d, L, l_node, gna_s, cm_eff, hines_cv in [
        ("CNS (Exp 1 matched)", 4.0, 400.0, 1.0, 10.0, 0.00277, 22.621),
        ("PNS (Exp 1 matched)", 8.0, 800.0, 1.5, 10.0, 0.00184, 39.184),
    ]:
        for k in list(h.allsec()):
            h.delete_section(sec=k)
        s = build(d, L, n_nodes=16, L_node=l_node, L_para=0.01, n_lam=100, gna_scale=gna_s, Ra=70.0)
        for sec in s["int"] + s["para"]:
            sec.cm = cm_eff
            sec.g_pas = 1.5e-6 if "CNS" in name else 1.0e-6
            sec.e_pas = -72.0
        for nd in s["node"]:
            nd.gkbar_hh = 0.08
            nd.gl_hh = 0.007
            nd.el_hh = -72.0
        cv_n, pa, pb = run(s, d, L, L_node=l_node, L_para=0.01, amp=1.5, dur=0.25, tstop=3.0, ia=2, ib=13)
        pct_diff = round(100.0 * (cv_n - hines_cv) / hines_cv, 2) if cv_n > 0 else None
        comparison.append({
            "model": name,
            "hines_cv_ms": hines_cv,
            "neuron_cv_ms": round(cv_n, 3),
            "pct_diff": pct_diff,
            "peakA_mV": round(pa, 2),
            "peakB_mV": round(pb, 2),
        })
        print(f"MATCH {name}: Hines={hines_cv:.2f} m/s | NEURON={cv_n:.2f} m/s | diff={pct_diff}%", flush=True)

    out = {"proto_sweep": proto_rows, "hines_vs_neuron": comparison}
    with open(os.path.join(OUT_DIR, "exp1f_neuron_crosscheck.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("=== Experiment 1f COMPLETE ===", flush=True)


if __name__ == "__main__":
    main()
