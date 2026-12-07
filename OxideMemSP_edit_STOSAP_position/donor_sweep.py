# donor_sweep.py
"""
Donor sweep: repeats the full self-consistent simulation for several settings of one
doping_profiles entry and overlays the results (one color per run).

Settings (config["donor_sweep"]):
    enabled       True -> master_run.py runs this sweep instead of a single run
    mode          "position": move the donor sheet; run k uses layer_offset = positions[k]
                  "value"   : change the donor value; run k uses value = values[k]
    doping_index  which entry of config["doping_profiles"] is swept (0 = the first one)
    value         donor value (e/uc) used in "position" mode (None -> the entry's own value)
    positions     list of layer_offset pairs for "position" mode, e.g. [[1, 1], [2, 2], ..., [10, 10]]
    values        list of donor values (e/uc) for "value" mode
    zoom_nm       width (nm, from the interface) of the zoom panels; None -> the whole film
    colormap      matplotlib colormap; each run's color is printed in the summary and shown in the legends

For every run the summary table gives where the donor sits (layer and depth of its centre below
the interface) or its value, the 2D electron density (e/uc of STO), the Fermi level, Ec - Ef at the
interface, the minimum of Ec - Ef in STO (and its depth), the conduction-band bending
(Ec at the first STO node minus Ec in the middle of the film) and whether the run converged.
Figures (plotting.plot_donor_sweep): overlaid band diagrams and electron densities, full stack + zoom,
saved as PNG/SVG when config["save_png"] / ["save_svg"] are True.
"""
import copy
import numpy as np

from simulation import run_heterostructure_simulation
from stack_geometry import expand_stack, compute_layer_boundaries, get_layer_indices_by_offset_range
from plotting import plot_donor_sweep, sweep_colors


def _material_mask(res, name):
    fl = res["flat_layers"]
    B = np.cumsum([0.0] + [L["t_layer"] for L in fl])
    lmap = np.clip(np.searchsorted(B, res["z"], side="right") - 1, 0, len(fl) - 1)
    return np.array([fl[i]["mat_name"] == name for i in lmap])


def interface_z(flat_layers, B, interface):
    """z (m) of the first boundary where interface[0] is followed by interface[1]."""
    for i in range(len(flat_layers) - 1):
        if flat_layers[i]["mat_name"] == interface[0] and flat_layers[i + 1]["mat_name"] == interface[1]:
            return B[i + 1]
    raise ValueError(f"interface {interface} not found in the stack")


def describe_position(config, dop, offsets):
    """Layer name(s) and depth (nm) of the donor centre below the interface for a layer_offset pair."""
    fl = expand_stack(config)
    B, _ = compute_layer_boundaries(fl)
    idxs = get_layer_indices_by_offset_range(fl, dop["interface"], dop["direction"], offsets)
    if not idxs:
        raise ValueError(f"layer_offset {offsets} selects no layer")
    z_int = interface_z(fl, B, dop["interface"])
    centres = [B[i] + fl[i]["t_layer"] / 2.0 for i in idxs]
    names = "+".join(dict.fromkeys(fl[i]["name"] for i in idxs))
    return names, (np.mean(centres) - z_int) * 1e9


def sweep_summary(res, config, film="STO"):
    z = res["z"]
    m = _material_mask(res, film)
    area = config["MATERIALS"][film]["uc_area"]
    zf, Ec = z[m], res["Vtot_c"][m]
    mid = np.argmin(np.abs(zf - 0.5 * (zf[0] + zf[-1])))
    kmin = int(np.argmin(Ec))
    return {
        "converged": res.get("converged", False),
        "Ef": res["Ef"],
        "n2d_e_per_uc": np.trapz(res["N_3D"], z) * area,
        "Ec_interface_minus_Ef": Ec[0] - res["Ef"],
        "Ec_min_minus_Ef": Ec[kmin] - res["Ef"],
        "Ec_min_depth_nm": (zf[kmin] - zf[0]) * 1e9,
        "bending": Ec[0] - Ec[mid],
    }


def run_donor_sweep(base_config, show=True):
    sw = base_config["donor_sweep"]
    mode = str(sw.get("mode", "value")).lower()
    idx = int(sw.get("doping_index", 0))
    dop0 = base_config["doping_profiles"][idx]

    runs = []          # (label, settings to apply to the doping entry, marker depth in nm or None, table text)
    if mode == "position":
        value = dop0["value"] if sw.get("value") is None else float(sw["value"])
        for off in sw["positions"]:
            name, depth = describe_position(base_config, dop0, off)
            off_txt = f"{off[0]}" if off[0] == off[1] else f"{off[0]}-{off[1]}"
            runs.append((f"offset {off_txt} ({name}, {depth:.2f} nm)",
                         {"layer_offset": list(off), "value": value}, depth,
                         f"{off_txt:>6} | {name:>6} | {depth:9.3f}"))
        head = f"offset |  layer | depth (nm)"
        what = f"position of doping_profiles[{idx}] ({value:g} e/uc, {dop0.get('profile', 'default')} profile)"
        title, stem = "Donor Position Sweep", "Donor_Position_Sweep"
    elif mode == "value":
        for v in sw["values"]:
            runs.append((f"donor {float(v):.3g} e/uc", {"value": float(v)}, None, f"{float(v):12.4g}"))
        head = "donor (e/uc)"
        what = f"value of doping_profiles[{idx}] (layer_offset {dop0['layer_offset']})"
        title, stem = "Donor Sweep", "Donor_Sweep"
    else:
        raise ValueError(f"Unknown donor_sweep mode '{mode}'. Choose 'position' or 'value'.")

    colors = sweep_colors(runs, sw.get("colormap", "viridis"))
    results, rows = [], []
    for k, (label, changes, _, _) in enumerate(runs):
        print("\n==========================================================================================")
        print(f" {title.upper()} RUN {k + 1}/{len(runs)}: {label}")
        print("==========================================================================================")
        cfg = copy.deepcopy(base_config)
        cfg["doping_profiles"][idx].update(changes)
        res = run_heterostructure_simulation(cfg)
        results.append(res)
        rows.append(sweep_summary(res, base_config))

    print("\n==========================================================================================")
    print(f" {title.upper()} SUMMARY: {what}")
    print("   bending = Ec(first STO node) - Ec(middle of STO); depths measured from the interface")
    print("------------------------------------------------------------------------------------------")
    print(f"  {head} | color   | electrons (e/uc) |  Ef (eV)  | Ec-Ef @ interface | min(Ec-Ef) @ depth | bending | converged")
    for (_, _, _, txt), r, c in zip(runs, rows, colors):
        print(f"  {txt} | {c} | {r['n2d_e_per_uc']:16.4g} | {r['Ef']:9.4f} | {r['Ec_interface_minus_Ef']:+14.4f} eV "
              f"| {r['Ec_min_minus_Ef']:+.4f} eV @ {r['Ec_min_depth_nm']:5.2f} nm | {r['bending']:+.4f} eV | {r['converged']}")
    print("==========================================================================================\n")

    figs = plot_donor_sweep([r[0] for r in runs], results, base_config, colors=colors, show=show,
                            title=title, file_stem=stem, zoom_nm=sw.get("zoom_nm"),
                            markers_nm=[r[2] for r in runs] if mode == "position" else None)
    return runs, results, rows, figs
