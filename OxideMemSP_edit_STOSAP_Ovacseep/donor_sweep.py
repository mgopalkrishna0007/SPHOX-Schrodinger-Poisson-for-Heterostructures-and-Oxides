# donor_sweep.py
"""
Donor-density sweep: repeats the full self-consistent simulation for several values of one
doping_profiles entry and overlays the results.

Settings (config["donor_sweep"]):
    enabled       True -> master_run.py runs this sweep instead of a single run
    doping_index  which entry of config["doping_profiles"] is swept (0 = the first one)
    values        donor values in e/uc, one simulation each (e.g. log-spaced 0.8 -> 0.001)
    colormap      matplotlib colormap; each value gets one color, printed in the summary and the legends

    layer_charge  layer-resolved electrons after the sweep (see layer_charge.py): enabled, film, n_layers,
                  target_layer, target_e_per_uc, nominal_valence, save_csv

For every run the summary table gives the 2D electron density (e/uc of STO), the Fermi level, the
conduction-band bending in STO (Ec at the first STO node minus Ec in the middle of the STO film)
and whether the run converged. Then (layer_charge.enabled) the electrons are split per atomic layer:
a table of e/uc per layer from the interface for every swept value, the target layer (e.g. TiO2 #1)
against the swept value, and where the electron peak sits in each run.
Figures: overlaid band diagrams and overlaid electron densities (plotting.plot_donor_sweep) and the
layer-resolved electrons (plotting.plot_layer_charge), saved as PNG/SVG when config["save_png"] /
["save_svg"] are True.
"""
import copy
import numpy as np

from simulation import run_heterostructure_simulation
from plotting import plot_donor_sweep, plot_layer_charge, sweep_colors
from layer_charge import analyze_layer_charge


def _material_mask(res, name):
    fl = res["flat_layers"]
    B = np.cumsum([0.0] + [L["t_layer"] for L in fl])
    lmap = np.clip(np.searchsorted(B, res["z"], side="right") - 1, 0, len(fl) - 1)
    return np.array([fl[i]["mat_name"] == name for i in lmap])


def sweep_summary(value, res, config, film="STO"):
    """Numbers reported per run: electrons (e/uc of the film), Ef, band bending in the film."""
    z = res["z"]
    m = _material_mask(res, film)
    area = config["MATERIALS"][film]["uc_area"]
    n2d = np.trapz(res["N_3D"], z) * area
    zf = z[m]
    Ec = res["Vtot_c"][m]
    mid = np.argmin(np.abs(zf - 0.5 * (zf[0] + zf[-1])))
    return {
        "value": value,
        "converged": res.get("converged", False),
        "Ef": res["Ef"],
        "n2d_e_per_uc": n2d,
        "Ec_interface_minus_Ef": Ec[0] - res["Ef"],
        "bending": Ec[0] - Ec[mid],
    }


def run_donor_sweep(base_config, show=True):
    sw = base_config["donor_sweep"]
    idx = int(sw.get("doping_index", 0))
    values = [float(v) for v in sw["values"]]
    colors = sweep_colors(values, sw.get("colormap", "viridis"))

    results, rows = [], []
    for k, v in enumerate(values):
        print("\n==========================================================================================")
        print(f" DONOR SWEEP RUN {k + 1}/{len(values)}: doping_profiles[{idx}] value = {v:.4g} e/uc")
        print("==========================================================================================")
        cfg = copy.deepcopy(base_config)
        cfg["doping_profiles"][idx]["value"] = v
        res = run_heterostructure_simulation(cfg)
        results.append(res)
        rows.append(sweep_summary(v, res, base_config))

    print("\n==========================================================================================")
    print(" DONOR SWEEP SUMMARY (doping_profiles[%d]; bending = Ec(first STO node) - Ec(middle of STO))" % idx)
    print("------------------------------------------------------------------------------------------")
    print("  donor (e/uc) | color   | electrons (e/uc) |   Ef (eV)  | Ec - Ef at interface | bending | converged")
    for r, c in zip(rows, colors):
        print(f"  {r['value']:12.4g} | {c} | {r['n2d_e_per_uc']:16.4g} | {r['Ef']:10.4f} | {r['Ec_interface_minus_Ef']:+17.4f} eV "
              f"| {r['bending']:+.4f} eV | {r['converged']}")
    print("==========================================================================================\n")

    layers = None
    lc = sw.get("layer_charge", {}) or {}
    if lc.get("enabled", True):
        # electrons per atomic layer (e/uc) for every run; its figure is shown with the other two
        layers = analyze_layer_charge(values, results, base_config, colors=colors)
        layers["figure"] = plot_layer_charge(layers, base_config, colors=colors, show=False)

    figs = plot_donor_sweep(values, results, base_config, colors=colors, show=show)
    return values, results, rows, figs, layers
