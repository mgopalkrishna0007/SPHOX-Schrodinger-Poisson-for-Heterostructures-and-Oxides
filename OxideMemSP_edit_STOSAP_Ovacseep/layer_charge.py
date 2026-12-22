# layer_charge.py
"""
Layer-resolved electrons (e/uc) for a donor / O-vacancy sweep.

For every run, the electron density N_3D(z) is integrated over each atomic layer of the stack and
multiplied by that layer's in-plane unit-cell area:

    e/uc(layer k) = uc_area_k * integral from z_k to z_k+1 of N_3D(z) dz

z_k and z_k+1 are the layer boundaries, so the values of all layers add up to the total electrons
per unit cell. The film layers are numbered from the first film layer, i.e. from the interface for
STO on sapphire: "SrO #1", "TiO2 #1", "SrO #2", ... (each layer name counted on its own). Layers of
the other materials are labelled "<material>:<name> #k".

Settings: config["donor_sweep"]["layer_charge"]
    enabled          True: run after the sweep (default True)
    film             material whose layers are printed and plotted (default "STO")
    n_layers         film layers, counted from the interface, that are printed and plotted (default 12)
    target_layer     layer to follow across the sweep, e.g. "TiO2 #1"
    target_e_per_uc  reference value for that layer, e.g. 0.4 (Ti 3.6+ in the first unit cell)
    nominal_valence  {layer name: valence}, e.g. {"TiO2": 4}; prints valence - e/uc for those layers
                     (for TiO2: the Ti oxidation state)
    save_csv         True: write the full table (every layer of the stack x every swept value) as CSV,
                     in config["figures_dir"] (None = the code folder)

Printed after the sweep:
    - one row per film layer (n_layers from the interface), one column per swept value;
    - the target layer and its whole unit cell against the swept value, the swept value at which the
      target layer reaches target_e_per_uc (linear interpolation between runs), or the largest value
      reached if it is never reached;
    - per run: the layer that holds the most electrons, and the position (from the interface) and
      height of the N_3D peak.
Plotted: "Donor Sweep: Layer-resolved Electrons" (plotting.plot_layer_charge).
"""
import os
import numpy as np

CODE_DIR = os.path.dirname(os.path.abspath(__file__))


def layer_table(res, film="STO"):
    """Electrons per unit cell in every atomic layer of one run.

    Returns a dict with, per layer (stack order): label, material, name, z0/z1 (nm), e_per_uc, and the
    film bookkeeping (index of the first film layer, number of layers per film unit cell)."""
    fl = res["flat_layers"]
    z, n3d = res["z"], res["N_3D"]
    B = np.cumsum([0.0] + [L["t_layer"] for L in fl])
    # cumulative integral of N_3D: exact at mesh nodes (every layer boundary is a node), linear in between
    Q = np.concatenate([[0.0], np.cumsum(0.5 * (n3d[1:] + n3d[:-1]) * np.diff(z))])
    QB = np.interp(B, z, Q)
    sheet = np.diff(QB)                                   # electrons per m^2 in each layer
    area = np.array([L["uc_area"] for L in fl])

    film_idx = [i for i, L in enumerate(fl) if L["mat_name"] == film]
    if not film_idx:
        raise ValueError(f"layer_charge: film material '{film}' is not in the stack")
    labels, counts = [], {}
    for L in fl:
        key = (L["mat_name"], L["name"])
        counts[key] = counts.get(key, 0) + 1
        k = counts[key]
        labels.append(f"{L['name']} #{k}" if L["mat_name"] == film else f"{L['mat_name']}:{L['name']} #{k}")
    # unit cells of the film = repeats of its first layer name; layers per cell = film layers / cells
    n_cells = sum(1 for i in film_idx if fl[i]["name"] == fl[film_idx[0]]["name"])
    return {
        "labels": labels,
        "mats": [L["mat_name"] for L in fl],
        "names": [L["name"] for L in fl],
        "z0_nm": B[:-1] * 1e9, "z1_nm": B[1:] * 1e9,
        "e_per_uc": sheet * area,                       # per unit cell of the layer's own material
        "sheet_m2": sheet,
        "uc_area": area,
        "film_first": film_idx[0],
        "film_last": film_idx[-1],
        "layers_per_uc": max(1, len(film_idx) // max(1, n_cells)),
    }


def _crossing(x, y, target):
    """Swept value at which y reaches target (linear interpolation between neighbouring runs), or None."""
    order = np.argsort(x)
    xs, ys = np.asarray(x, float)[order], np.asarray(y, float)[order]
    for i in range(len(xs) - 1):
        a, b = ys[i] - target, ys[i + 1] - target
        if a == 0:
            return xs[i]
        if a * b < 0:
            return xs[i] + (xs[i + 1] - xs[i]) * (-a) / (b - a)
    return xs[-1] if ys[-1] == target else None


def analyze_layer_charge(values, results, config, colors=None):
    """Layer tables for every run of the sweep, printed as described in the module docstring."""
    lc = config.get("donor_sweep", {}).get("layer_charge", {}) or {}
    film = lc.get("film", "STO")
    n_show = int(lc.get("n_layers", 12))
    target = lc.get("target_layer")
    t_val = lc.get("target_e_per_uc")
    valence = lc.get("nominal_valence", {}) or {}

    tables = [layer_table(r, film) for r in results]
    t0 = tables[0]
    E = np.array([t["e_per_uc"] for t in tables])              # (runs, layers)
    f0, f1 = t0["film_first"], t0["film_last"]
    per_uc = t0["layers_per_uc"]
    show = list(range(f0, min(f0 + n_show, f1 + 1)))
    z_if = t0["z0_nm"][f0]                                      # interface = start of the film

    # ---------- per-layer table ----------
    w = 9
    print("\n==========================================================================================")
    print(f" LAYER-RESOLVED ELECTRONS (e/uc) in {film}, first {len(show)} layers from the interface")
    print(f" e/uc(layer) = uc_area x integral of N_3D over the layer; columns = swept donor value (e/uc)")
    print("------------------------------------------------------------------------------------------")
    print(f"  {'layer':<9}| {'z from interface (nm)':<21} |" + "".join(f"{v:>{w}.3g}" for v in values))
    for i in show:
        zr = f"{t0['z0_nm'][i] - z_if:5.2f} - {t0['z1_nm'][i] - z_if:5.2f}"
        print(f"  {t0['labels'][i]:<9}| {zr:<21} |" + "".join(f"{e:>{w}.4f}" for e in E[:, i]))
    print("  " + "-" * (34 + w * len(values)))
    print(f"  {'sum of the layers above':<32}|" + "".join(f"{e:>{w}.4f}" for e in E[:, show].sum(axis=1)))
    print(f"  {'all ' + film + ' layers':<32}|" + "".join(f"{e:>{w}.4f}" for e in E[:, f0:f1 + 1].sum(axis=1)))
    # other materials have other unit-cell areas: the whole stack is given per film unit cell
    A_film = t0["uc_area"][f0]
    tot = np.array([t["sheet_m2"].sum() for t in tables]) * A_film
    print(f"  {'whole stack (per ' + film + ' u.c.)':<32}|" + "".join(f"{e:>{w}.4f}" for e in tot))

    # ---------- target layer ----------
    out = {"values": list(values), "tables": tables, "E": E, "show": show, "film": film,
           "target": None, "target_series": None, "uc_series": None, "uc_label": None, "crossing": None}
    if target is not None:
        if target not in t0["labels"]:
            print(f"  [layer_charge] target_layer '{target}' not found; e.g. {t0['labels'][f0:f0 + 4]}")
        else:
            it = t0["labels"].index(target)
            ser = E[:, it]
            u = (it - f0) // per_uc if f0 <= it <= f1 else None
            uc_idx = list(range(f0 + u * per_uc, f0 + (u + 1) * per_uc)) if u is not None else [it]
            uc_ser = E[:, uc_idx].sum(axis=1)
            uc_label = f"unit cell {u + 1} (" + " + ".join(t0["labels"][j] for j in uc_idx) + ")" if u is not None else target
            out.update(target=target, target_series=ser, uc_series=uc_ser, uc_label=uc_label)
            nom = valence.get(t0["names"][it])
            print("------------------------------------------------------------------------------------------")
            head = f" {target}" + (f" (target {t_val} e/uc" + (f", valence {nom - t_val:+.2f}" if nom is not None else "") + ")"
                                   if t_val is not None else "")
            print(head)
            print(f"  {'donor (e/uc)':>13} | {target + ' (e/uc)':>14} |" + (f" {'valence':>8} |" if nom is not None else "")
                  + f" {uc_label + ' (e/uc)'}")
            for v, a, b in zip(values, ser, uc_ser):
                print(f"  {v:13.4g} | {a:14.4f} |" + (f" {nom - a:+8.3f} |" if nom is not None else "") + f" {b:.4f}")
            if t_val is not None:
                xc = _crossing(values, ser, t_val)
                out["crossing"] = xc
                if xc is not None:
                    print(f"  -> {target} reaches {t_val} e/uc at a donor value of about {xc:.3g} e/uc "
                          f"(linear interpolation between runs)")
                else:
                    k = int(np.argmax(ser))
                    print(f"  -> {target} does not reach {t_val} e/uc in the swept range: largest value "
                          f"{ser[k]:.4f} e/uc at donor {values[k]:.3g} e/uc ({100 * ser[k] / t_val:.0f} % of the target)")
                xu = _crossing(values, uc_ser, t_val)
                if xu is not None:
                    print(f"  -> {uc_label} reaches {t_val} e/uc at a donor value of about {xu:.3g} e/uc")

    # ---------- peak of the electron distribution ----------
    print("------------------------------------------------------------------------------------------")
    print(" Peak of the electron distribution per run")
    print(f"  {'donor (e/uc)':>13} | {'layer with most e':<17} | {'e/uc there':>10} | {'N_3D peak at (nm from if.)':>27} | {'peak N_3D (m^-3)':>16}")
    peaks = []
    for v, r, t in zip(values, results, tables):
        zz = r["z"] * 1e9
        m = (zz >= t["z0_nm"][f0]) & (zz <= t["z1_nm"][f1])
        j = np.argmax(np.where(m, r["N_3D"], -np.inf))
        kmax = f0 + int(np.argmax(t["e_per_uc"][f0:f1 + 1]))
        peaks.append({"value": v, "layer": t["labels"][kmax], "e_per_uc": t["e_per_uc"][kmax],
                      "z_peak_nm": zz[j] - z_if, "N_peak": r["N_3D"][j]})
        print(f"  {v:13.4g} | {t['labels'][kmax]:<17} | {t['e_per_uc'][kmax]:10.4f} | {zz[j] - z_if:27.3f} | {r['N_3D'][j]:16.3e}")
    print("==========================================================================================\n")
    out["peaks"] = peaks

    if lc.get("save_csv", False):
        save_layer_csv(out, config)
    return out


def save_layer_csv(out, config, name="Donor_Sweep_Layer_Electrons.csv"):
    """Every layer of the stack x every swept value, in e/uc of the layer's own material (uc_area column),
    with the layer position measured from the interface (start of the film)."""
    d = (config or {}).get("figures_dir") or CODE_DIR
    d = os.path.abspath(d if os.path.isabs(d) else os.path.join(CODE_DIR, d))
    os.makedirs(d, exist_ok=True)
    t0 = out["tables"][0]
    z_if = t0["z0_nm"][t0["film_first"]]
    path = os.path.join(d, name)
    with open(path, "w") as f:
        f.write("layer,material,uc_area_m2,z0_from_interface_nm,z1_from_interface_nm," +
                ",".join(f"donor_{v:.4g}_e_per_uc" for v in out["values"]) + "\n")
        for i, lab in enumerate(t0["labels"]):
            f.write(f"{lab},{t0['mats'][i]},{t0['uc_area'][i]:.6g},{t0['z0_nm'][i] - z_if:.4f},{t0['z1_nm'][i] - z_if:.4f}," +
                    ",".join(f"{e:.6g}" for e in out["E"][:, i]) + "\n")
    print(f"[layer_charge] table saved to: {path}")
    return path
