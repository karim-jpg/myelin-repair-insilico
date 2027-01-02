"""
Experiment 1g: Independent NEURON cross-check of the LESION results (collar + local 4-AP)

Exp 1f compared only HEALTHY velocities and found a ~70% mismatch. This script cross-checks the
claims that matter: how a demyelinated internode with a leaky paranodal seal behaves, and whether
a sealing collar and 4-AP are complementary. It re-implements the axon from scratch in NEURON
(standard `hh` + `pas` sections, 41 nodes) and runs the same (thickness x seal) grid and the same
four strategies as Exp 1b (CNS) and Exp 1c (PNS/GBS).

PARAMETER MAPPING (nothing is fitted to the repo's results)
  geometry            CNS: 4 um axon, 400 um internode; PNS: 8 um axon, 800 um internode;
                      1 um nodes, 3 um paranodes (repo: Exp 1/1e/1c)
  healthy myelin      800 nm dielectric slab, eps_r = 2.5 -> cm = eps0*eps_r/d in series with 1 uF/cm2;
                      g = 0.0015 mS/cm2 (repo: exp1e set_geom)
  lesion wrap         cm = eps0*eps_r/d_wrap (same series rule), g_wrap = 0.001 mS/cm2 (repo: exp1b)
  paranodal seal      shunt conductance per paranode, log-interpolated between
                      G_LEAKY = 1.5e-4 mS and G_HEALTHY = 1.0e-7 mS (repo: LIMITATIONS.md)
  collar              eff_seal = seal + 0.35*(1 - seal)                 (repo: exp1b)
  4-AP                internodal Kv exposure = 0.85*(1 - eff_seal)*(1 - block)   (repo: exp1b)
  channel kinetics    NEURON hh rates scale as 3^((celsius-6.3)/10). The repo's Hines solver fixes
                      q10 = 3.0, i.e. rate factor 3.0, which equals celsius = 6.3 + 10*log3(3.0) = 16.3.
                      We set celsius = 16.3 so gating speed matches; no velocity fitting is done.
  nodal gNa           1.2 S/cm2 (10x squid hh, as in Exp 1f; squid density does not propagate in a 1 um node)

ASSUMPTIONS NOT FIXED BY THE REPO
  lesion length       The repo does not state how many internodes its lesion spans (Exp 1e uses lesion_start=5,
                      lesion_end=5+k). A literal 1-internode lesion is much milder in NEURON than in the Hines
                      model (200 nm sealed keeps ~95% of healthy velocity here vs 67% in Hines), so the grid
                      saturates and cannot discriminate strategies. We therefore SEVERITY-MATCH using the
                      BASELINE ONLY: lesion length (1-8 internodes) is chosen so that the baseline
                      "% of grid >= 50% of healthy CV" is closest to the Hines baseline (CNS 21.8%, PNS 14.5%).
                      The effects of 4-AP, collar and their combination are then genuine predictions.
                      The literal 1-internode result is reported as well.
  max internodal gK   0.02 S/cm2 at exposure = 1; also 0.005 and 0.05 (hh delayed-rectifier kinetics stand
                      in for Kv1; this is a simplification)
  seal shunt location per paranode section of the lesioned internode(s)

PRE-SPECIFIED READ-OUT (fixed before the first run; do not change after seeing results)
  R1 healthy plausibility : NEURON healthy CV within +/-25% of the repo value (22.62 CNS, 39.18 PNS)
  R2 block-map agreement  : in the severity-matched configuration, fraction of (thickness, seal, strategy)
                            cells where NEURON and the Hines model agree on propagate/block >= 0.75
                            (only if the repo matrices exp1b_summary.json / exp1c_summary.json are found)
  R3 complementarity      : at >= 50% of the model's own healthy CV, combined >= max(collar alone, 4-AP alone) + 5 pp
                            SUPPORTED       if true in the severity-matched configuration AND in >= 2/3 of the
                                            9 robustness configs (matched lesion length -1/0/+1 x gK 0.005/0.02/0.05)
                            PARTIAL         if true in the matched configuration only
                            NOT REPRODUCED  otherwise
  R4 ordering (reported, not graded): is 4-AP alone >= collar alone at the >= 50% threshold?

Usage
  python exp1g_neuron_lesion_crosscheck.py              (about 10-15 min on one CPU core)
  FAST=1 python exp1g_neuron_lesion_crosscheck.py       (coarse grids, about 2 min; logic check only)
Optional environment
  MYELIN_OUT_DIR   output directory (default ".")
  REF_DIR          folder holding exp1b_summary.json / exp1c_summary.json (default: ./results, ../../results, .)

Requires: pip install neuron numpy matplotlib
NOTE: exploratory biophysical modelling only - not clinical advice.
"""

import csv
import json
import math
import os
import time

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from neuron import h

h.load_file("stdrun.hoc")

# --------------------------------------------------------------------------------------
# Constants (provenance in the module docstring)
# --------------------------------------------------------------------------------------
FAST = os.environ.get("FAST", "0") == "1"
OUT_DIR = os.environ.get("MYELIN_OUT_DIR", ".")
os.makedirs(OUT_DIR, exist_ok=True)

EPS0 = 8.854e-12
HINES_Q10 = 3.0
CELSIUS_MATCHED = 6.3 + 10.0 * math.log(HINES_Q10) / math.log(3.0)  # = 16.3
G_LEAKY_S = 1.5e-4 * 1e-3    # mS -> S
G_HEALTHY_S = 1.0e-7 * 1e-3  # mS -> S
HEALTHY_MYELIN_NM = 800.0
G_INT_HEALTHY = 1.5e-6       # S/cm2  (0.0015 mS/cm2)
G_WRAP = 1.0e-6              # S/cm2  (0.001 mS/cm2)
EPS_R = 2.5
GNA_NODE = 1.2               # S/cm2
COLLAR_BOOST = 0.35
KV_EXPOSURE_MAX = 0.85
KV_BLOCK = 0.85
N_NODES = 41
LESION_START = 18
IA, IB = 10, 34              # upstroke-timing nodes (measured across the lesion)
STIM_MULT = 4.0              # stimulus = 4 x healthy threshold

GEOMETRY = {
    "CNS": {"d_ax": 4.0, "L_int": 400.0, "repo_healthy_cv": 22.62},
    "PNS": {"d_ax": 8.0, "L_int": 800.0, "repo_healthy_cv": 39.18},
}
D_GRID = np.array([20, 40, 70, 100, 150, 200, 300, 400, 600, 800], dtype=float)
SEAL_GRID = np.round(np.linspace(0.0, 1.0, 11), 2)
if FAST:
    D_GRID = np.array([40, 100, 200, 400, 800], dtype=float)
    SEAL_GRID = np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
STRATEGIES = [
    ("baseline", 0.0, 0.0),
    ("4AP_alone", 0.0, KV_BLOCK),
    ("collar_alone", COLLAR_BOOST, 0.0),
    ("combined", COLLAR_BOOST, KV_BLOCK),
]
GK_MAIN = 0.02
SEVERITY_SCAN = list(range(1, 9))
SENS_GK_MAX = [0.005, 0.02, 0.05]
if FAST:
    SEVERITY_SCAN = list(range(1, 6))
    SENS_GK_MAX = [0.005, 0.05]

# Reference fractions reported by the repo's Hines model (README / LIMITATIONS, v2.2.0)
REPO_FRACTIONS = {
    "CNS": {"ge50": {"baseline": 21.8, "4AP_alone": 34.5, "collar_alone": 30.9, "combined": 50.0},
            "gt0": {"baseline": 44.5, "4AP_alone": 63.6, "collar_alone": 70.9, "combined": 90.9}},
    "PNS": {"ge50": {"baseline": 14.5, "4AP_alone": 33.6, "collar_alone": 20.9, "combined": 49.1},
            "gt0": {"baseline": 40.9, "4AP_alone": 71.8, "collar_alone": 58.2, "combined": 100.0}},
}


# --------------------------------------------------------------------------------------
# Model
# --------------------------------------------------------------------------------------
def cm_wrap(d_nm, eps_r=EPS_R):
    """Dielectric-slab capacitance in uF/cm2."""
    return EPS0 * eps_r / (d_nm * 1e-9) * 100.0


def series(a, b):
    return 1.0 / (1.0 / a + 1.0 / b)


def g_seal(eff_seal):
    return math.exp(math.log(G_LEAKY_S) + eff_seal * (math.log(G_HEALTHY_S) - math.log(G_LEAKY_S)))


class Fiber:
    def __init__(self, d_ax, L_int, lesion_n=1, gk_max=0.02, L_node=1.0, L_para=3.0, Ra=70.0):
        for sec in list(h.allsec()):
            h.delete_section(sec=sec)
        h.celsius = CELSIUS_MATCHED
        self.d_ax, self.L_int, self.L_node, self.L_para = d_ax, L_int, L_node, L_para
        self.cm_h = series(1.0, cm_wrap(HEALTHY_MYELIN_NM))
        self.nodes, self.ints, self.p1, self.p2 = [], [], [], []
        prev = None
        for i in range(N_NODES):
            nd = h.Section(name=f"node{i}")
            nd.L, nd.diam, nd.nseg, nd.Ra, nd.cm = L_node, d_ax, 1, Ra, 1.0
            nd.insert("hh")
            nd.gnabar_hh, nd.gkbar_hh, nd.gl_hh, nd.el_hh = GNA_NODE, 0.036, 0.0003, -54.3
            if prev is not None:
                nd.connect(prev(1), 0)
            self.nodes.append(nd)
            prev = nd
            if i < N_NODES - 1:
                for tag, L, ns, lst in (("p1", L_para, 1, self.p1),
                                        ("int", L_int, max(1, int(L_int / 20) | 1), self.ints),
                                        ("p2", L_para, 1, self.p2)):
                    sec = h.Section(name=f"{tag}_{i}")
                    sec.L, sec.diam, sec.nseg, sec.Ra = L, d_ax, ns, Ra
                    sec.insert("pas")
                    sec.cm, sec.g_pas, sec.e_pas = self.cm_h, G_INT_HEALTHY, -65.0
                    sec.connect(prev(1), 0)
                    prev = sec
                    lst.append(sec)  # keeps a Python reference (sections are deleted otherwise)
        self.lesion = list(range(LESION_START, LESION_START + lesion_n))
        self.gk_max = gk_max
        for i in self.lesion:
            sec = self.ints[i]
            sec.insert("hh")
            sec.gnabar_hh, sec.gl_hh, sec.gkbar_hh = 0.0, 0.0, 0.0
        self._equilibrate()

    def _equilibrate(self, v0=-65.0):
        h.finitialize(v0)
        for nd in self.nodes:
            g = nd(0.5)
            nd.el_hh = v0 + (g.ina + g.ik) / nd.gl_hh
        h.finitialize(v0)

    def healthy(self):
        for i in self.lesion:
            self.ints[i].cm, self.ints[i].g_pas, self.ints[i].gkbar_hh = self.cm_h, G_INT_HEALTHY, 0.0
            for p in (self.p1[i], self.p2[i]):
                p.cm, p.g_pas = self.cm_h, G_INT_HEALTHY

    def set_condition(self, d_nm, seal, collar=0.0, kv_block=0.0):
        eff = min(1.0, seal + collar * (1.0 - seal))
        cm = series(1.0, cm_wrap(d_nm)) if d_nm > 0 else 1.0
        kv = KV_EXPOSURE_MAX * (1.0 - eff) * (1.0 - kv_block)
        for i in self.lesion:
            sec = self.ints[i]
            sec.cm, sec.g_pas, sec.gkbar_hh = cm, G_WRAP, kv * self.gk_max
            for p in (self.p1[i], self.p2[i]):
                area = math.pi * p.diam * 1e-4 * p.L * 1e-4  # cm2
                p.cm, p.g_pas = cm, g_seal(eff) / area

    def run(self, amp, tstop=3.0, dur=0.05, delay=0.5):
        stim = h.IClamp(self.nodes[0](0.5))
        stim.delay, stim.dur, stim.amp = delay, dur, amp
        t = h.Vector().record(h._ref_t)
        va = h.Vector().record(self.nodes[IA](0.5)._ref_v)
        vb = h.Vector().record(self.nodes[IB](0.5)._ref_v)
        h.dt, h.tstop = 0.005, tstop
        h.finitialize(-65.0)
        h.continuerun(tstop)
        T, A, B = np.array(t), np.array(va), np.array(vb)

        def upstroke(V):
            if V.max() < 0.0:
                return None
            dv = np.diff(V) / np.diff(T)
            i = int(np.argmax(dv))
            return 0.5 * (T[i] + T[i + 1])

        ta, tb = upstroke(A), upstroke(B)
        dist = (IB - IA) * (self.L_int + self.L_node + 2 * self.L_para) * 1e-6
        ok = ta is not None and tb is not None and tb > ta
        del stim
        return float(dist / ((tb - ta) * 1e-3)) if ok else 0.0

    def threshold(self, lo=0.005, hi=2.0):
        self.healthy()
        for _ in range(14):
            mid = math.sqrt(lo * hi)
            if self.run(mid) > 0:
                hi = mid
            else:
                lo = mid
        return hi


# --------------------------------------------------------------------------------------
# Grids and statistics
# --------------------------------------------------------------------------------------
def sweep(fiber, amp):
    mats = {}
    for name, collar, block in STRATEGIES:
        m = np.zeros((len(SEAL_GRID), len(D_GRID)))
        for i, sf in enumerate(SEAL_GRID):
            for j, d in enumerate(D_GRID):
                fiber.set_condition(float(d), float(sf), collar, block)
                m[i, j] = fiber.run(amp)
        mats[name] = m
    fiber.healthy()
    return mats


def fractions(mats, healthy):
    return {
        "gt0": {k: round(float(100.0 * np.mean(m > 0)), 1) for k, m in mats.items()},
        "ge50": {k: round(float(100.0 * np.mean(m >= 0.5 * healthy)), 1) for k, m in mats.items()},
    }


def complementarity(ge50):
    best_single = max(ge50["collar_alone"], ge50["4AP_alone"])
    return {"combined": ge50["combined"], "best_single": best_single,
            "gain_pp": round(ge50["combined"] - best_single, 1),
            "holds": bool(ge50["combined"] >= best_single + 5.0)}


def critical_seal(mat, d_target=200.0):
    j = int(np.where(D_GRID == d_target)[0][0]) if d_target in D_GRID else int(np.argmin(np.abs(D_GRID - d_target)))
    ok = [float(SEAL_GRID[i]) for i in range(len(SEAL_GRID)) if mat[i, j] > 0]
    return min(ok) if ok else None


def rank_corr(a, b):
    if len(a) < 3:
        return None
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    if ra.std() == 0 or rb.std() == 0:
        return None
    return float(np.corrcoef(ra, rb)[0, 1])


def find_reference(model):
    fname = "exp1b_summary.json" if model == "CNS" else "exp1c_summary.json"
    folders = [os.environ.get("REF_DIR"), "results", os.path.join("..", "..", "results"), "."]
    for fo in folders:
        if fo and os.path.exists(os.path.join(fo, fname)):
            return os.path.join(fo, fname)
    return None


def classify_strategy(label):
    s = label.lower()
    if "combined" in s:
        return "combined"
    if "baseline" in s:
        return "baseline"
    if "4-ap" in s or "4ap" in s:
        return "4AP_alone"
    if "collar" in s or "nodelock" in s:
        return "collar_alone"
    return None


def compare_to_reference(model, mats, healthy):
    path = find_reference(model)
    if path is None:
        return {"available": False}
    with open(path) as f:
        ref = json.load(f)
    repo_h = GEOMETRY[model]["repo_healthy_cv"]
    same_grid = (len(ref.get("thickness_nm", [])) == len(D_GRID)
                 and len(ref.get("seal_factor", [])) == len(SEAL_GRID))
    if not same_grid:
        return {"available": True, "path": path, "note": "reference grid differs (FAST mode?); skipped"}
    agree, total, per_strategy = 0, 0, {}
    rel_n, rel_r = [], []
    for label, entry in ref["strategies"].items():
        key = classify_strategy(label)
        if key is None or key not in mats or "cv_matrix_ms" not in entry:
            continue
        R = np.array(entry["cv_matrix_ms"], dtype=float)
        N = mats[key]
        a = int(np.sum((R > 0) == (N > 0)))
        agree += a
        total += R.size
        per_strategy[key] = round(a / R.size, 3)
        both = (R > 0) & (N > 0)
        rel_n += list((N[both] / healthy))
        rel_r += list((R[both] / repo_h))
    return {"available": True, "path": path,
            "block_map_agreement": round(agree / total, 3) if total else None,
            "per_strategy_agreement": per_strategy,
            "spearman_relative_cv_where_both_propagate": rank_corr(np.array(rel_n), np.array(rel_r)),
            "n_cells_both_propagate": len(rel_n)}


# --------------------------------------------------------------------------------------
# Plot
# --------------------------------------------------------------------------------------
def make_figure(results, path):
    labels = ["baseline", "4AP_alone", "collar_alone", "combined"]
    nice = ["Baseline", "4-AP alone", "Collar alone", "Collar + 4-AP"]
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.6))
    for r, model in enumerate(("CNS", "PNS")):
        res = results[model]
        for c, (thr, title) in enumerate((("ge50", ">= 50% of healthy CV"), ("gt0", "CV > 0 (any propagation)"))):
            ax = axes[r, c]
            x = np.arange(4)
            neu = [res["matched"]["fractions"][thr][k] for k in labels]
            hin = [REPO_FRACTIONS[model][thr][k] for k in labels]
            ax.bar(x - 0.2, hin, 0.38, color="#64748b", label="Hines model (repo)")
            ax.bar(x + 0.2, neu, 0.38, color="#0d9488", label="NEURON (this script)")
            for xi, v in zip(x - 0.2, hin):
                ax.text(xi, v + 1, f"{v:.0f}", ha="center", fontsize=8)
            for xi, v in zip(x + 0.2, neu):
                ax.text(xi, v + 1, f"{v:.0f}", ha="center", fontsize=8)
            ax.set_xticks(x)
            ax.set_xticklabels(nice, fontsize=9)
            ax.set_ylim(0, 112)
            ax.set_ylabel("% of (thickness x seal) grid")
            ax.set_title(f"{model}, lesion = {res['matched']['lesion_n']} internodes: {title}", fontweight="bold", fontsize=10.5)
            ax.grid(axis="y", alpha=0.25)
            if r == 0 and c == 0:
                ax.legend(fontsize=8.5)
    fig.suptitle("Experiment 1g: NEURON vs Hines lesion cross-check (severity-matched on baseline; collar 0.35, 4-AP block 0.85)",
                 fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


# --------------------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------------------
def run_config(geo, lesion_n, gk_max):
    fib = Fiber(geo["d_ax"], geo["L_int"], lesion_n=lesion_n, gk_max=gk_max)
    thr = fib.threshold()
    amp = STIM_MULT * thr
    healthy = fib.run(amp)
    refpts = {}
    for label, d_nm, seal in (("200 nm sealed", 200.0, 1.0), ("200 nm leaky", 200.0, 0.0), ("bare internode", 0.0, 0.0)):
        fib.set_condition(d_nm, seal, 0.0, 0.0)
        cv = fib.run(amp)
        refpts[label] = {"cv_ms": round(cv, 2), "relative_to_healthy": round(cv / healthy, 3)}
    fib.healthy()
    mats = sweep(fib, amp)
    fr = fractions(mats, healthy)
    return {"lesion_n": lesion_n, "gk_max": gk_max, "healthy": healthy, "amp": amp, "refpts": refpts,
            "mats": mats, "fractions": fr, "complementarity": complementarity(fr["ge50"]),
            "critical_seal_200nm_baseline": critical_seal(mats["baseline"])}


def summary(cfg, with_matrices=False):
    out = {k: cfg[k] for k in ("lesion_n", "gk_max", "fractions", "complementarity", "critical_seal_200nm_baseline", "refpts")}
    out["healthy_cv_ms"] = round(cfg["healthy"], 2)
    out["stimulus_nA"] = round(cfg["amp"], 4)
    if with_matrices:
        out["matrices_ms"] = {k: np.round(v, 3).tolist() for k, v in cfg["mats"].items()}
    return out


def main():
    t0 = time.time()
    print(f"=== Experiment 1g: NEURON lesion cross-check (celsius = {CELSIUS_MATCHED:.1f} matches Hines q10 = {HINES_Q10}) ===",
          flush=True)
    results = {}
    for model, geo in GEOMETRY.items():
        print(f"\n##### {model}: d_ax={geo['d_ax']} um, L_int={geo['L_int']} um #####", flush=True)
        target_base = REPO_FRACTIONS[model]["ge50"]["baseline"]

        scan = {}
        for ln in SEVERITY_SCAN:
            scan[ln] = run_config(geo, ln, GK_MAIN)
            b = scan[ln]["fractions"]["ge50"]["baseline"]
            print(f"  severity scan lesion_n={ln}: healthy {scan[ln]['healthy']:.2f} m/s | baseline >=50% = {b}% "
                  f"(Hines {target_base}%) | 200nm sealed = {scan[ln]['refpts']['200 nm sealed']['relative_to_healthy']} x healthy   "
                  f"[{time.time() - t0:.0f}s]", flush=True)
        matched_ln = min(scan, key=lambda ln: abs(scan[ln]["fractions"]["ge50"]["baseline"] - target_base))
        matched, literal = scan[matched_ln], scan[1]
        healthy = matched["healthy"]
        rel_err = healthy / geo["repo_healthy_cv"] - 1.0
        print(f"  -> severity-matched lesion length = {matched_ln} internodes (chosen from the baseline only)", flush=True)
        print(f"  healthy CV {healthy:.2f} m/s (repo {geo['repo_healthy_cv']}, {100 * rel_err:+.1f}%)", flush=True)
        print(f"  MATCHED  >=50%: {matched['fractions']['ge50']} | >0: {matched['fractions']['gt0']}", flush=True)
        print(f"  Hines    >=50%: {REPO_FRACTIONS[model]['ge50']} | >0: {REPO_FRACTIONS[model]['gt0']}", flush=True)
        c = matched["complementarity"]
        print(f"  complementarity (matched): combined {c['combined']} vs best single {c['best_single']} -> "
              f"{c['gain_pp']:+.1f} pp, holds={c['holds']}", flush=True)
        print(f"  LITERAL 1-internode >=50%: {literal['fractions']['ge50']} (saturated: cannot discriminate)", flush=True)

        ref_cmp = compare_to_reference(model, matched["mats"], healthy)

        sens = []
        ln_set = sorted({max(min(SEVERITY_SCAN), matched_ln - 1), matched_ln, min(max(SEVERITY_SCAN), matched_ln + 1)})
        for ln in ln_set:
            for gk in SENS_GK_MAX:
                cfg = scan[ln] if (ln in scan and abs(gk - GK_MAIN) < 1e-12) else run_config(geo, ln, gk)
                sens.append(summary(cfg))
                print(f"  robustness lesion_n={ln} gk_max={gk}: ge50={cfg['fractions']['ge50']} "
                      f"gain={cfg['complementarity']['gain_pp']:+.1f} pp holds={cfg['complementarity']['holds']}   "
                      f"[{time.time() - t0:.0f}s]", flush=True)

        results[model] = {
            "healthy_cv_ms": round(healthy, 2), "repo_healthy_cv_ms": geo["repo_healthy_cv"],
            "healthy_relative_error": round(rel_err, 3),
            "severity_scan_baseline_ge50_pct": {str(ln): scan[ln]["fractions"]["ge50"]["baseline"] for ln in scan},
            "matched": summary(matched, with_matrices=True),
            "literal_one_internode": summary(literal),
            "repo_fractions": REPO_FRACTIONS[model],
            "reference_comparison": ref_cmp,
            "robustness": sens,
        }

    # ---- pre-specified read-out ----
    readout = {}
    for model in GEOMETRY:
        res = results[model]
        holds_main = res["matched"]["complementarity"]["holds"]
        n_hold = sum(1 for s in res["robustness"] if s["complementarity"]["holds"])
        n_tot = len(res["robustness"])
        r3 = "SUPPORTED" if holds_main and n_hold >= (2.0 / 3.0) * n_tot else ("PARTIAL" if holds_main else "NOT REPRODUCED")
        ref = res["reference_comparison"]
        r2 = None
        if ref.get("available") and ref.get("block_map_agreement") is not None:
            r2 = {"value": ref["block_map_agreement"], "pass": bool(ref["block_map_agreement"] >= 0.75)}
        ge = res["matched"]["fractions"]["ge50"]
        readout[model] = {
            "matched_lesion_internodes": res["matched"]["lesion_n"],
            "R1_healthy_within_25pct": {"value": res["healthy_relative_error"], "pass": bool(abs(res["healthy_relative_error"]) <= 0.25)},
            "R2_block_map_agreement_ge_0.75": r2,
            "R3_complementarity": {"verdict": r3, "holds_matched": holds_main,
                                   "robustness_configs_holding": f"{n_hold}/{n_tot}"},
            "R4_4AP_alone_ge_collar_alone": {"neuron": [ge["4AP_alone"], ge["collar_alone"]],
                                             "value": bool(ge["4AP_alone"] >= ge["collar_alone"]),
                                             "hines": [REPO_FRACTIONS[model]["ge50"]["4AP_alone"], REPO_FRACTIONS[model]["ge50"]["collar_alone"]]},
        }

    out = {"config": {"celsius": CELSIUS_MATCHED, "gna_node": GNA_NODE, "n_nodes": N_NODES, "lesion_start": LESION_START,
                      "collar_boost": COLLAR_BOOST, "kv_block": KV_BLOCK, "stim_multiple_of_threshold": STIM_MULT,
                      "gk_main": GK_MAIN, "severity_scan": SEVERITY_SCAN,
                      "d_grid_nm": D_GRID.tolist(), "seal_grid": SEAL_GRID.tolist(), "fast_mode": FAST,
                      "neuron_version": h.nrnversion(0)},
           "results": results, "readout": readout}
    with open(os.path.join(OUT_DIR, "exp1g_neuron_lesion_crosscheck.json"), "w") as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(OUT_DIR, "exp1g_fractions.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model", "config", "lesion_n", "gk_max", "strategy", "pct_ge50_neuron", "pct_gt0_neuron"])
        for model in GEOMETRY:
            for tag, cfgs in (("matched", [results[model]["matched"]]), ("literal", [results[model]["literal_one_internode"]]),
                              ("robustness", results[model]["robustness"])):
                for cfg in cfgs:
                    for k in cfg["fractions"]["ge50"]:
                        w.writerow([model, tag, cfg["lesion_n"], cfg["gk_max"], k,
                                    cfg["fractions"]["ge50"][k], cfg["fractions"]["gt0"][k]])
    make_figure(results, os.path.join(OUT_DIR, "exp1g_neuron_lesion_crosscheck.png"))

    print("\n===== PRE-SPECIFIED READ-OUT =====")
    print(json.dumps(readout, indent=2))
    print(f"\n=== Experiment 1g COMPLETE in {time.time() - t0:.0f}s. Outputs in {os.path.abspath(OUT_DIR)} ===", flush=True)


if __name__ == "__main__":
    main()
