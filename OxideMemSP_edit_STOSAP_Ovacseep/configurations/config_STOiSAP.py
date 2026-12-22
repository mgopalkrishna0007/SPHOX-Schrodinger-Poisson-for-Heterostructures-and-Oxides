# config_STOiSAP.py
"""
Sapphire / SrTiO3 -- STO membrane bonded to c-plane sapphire
============================================================

System
  Sapphire (10 cells of 1.299 nm) / STO film (77 unit cells, ~30 nm) / vacuum (2 nm), T = 300 K.
  Left end (sapphire) fixed at 0 V; right end (vacuum) field free. The vacuum layer is a hard wall
  that keeps electron states from piling up at the free STO surface.

Donor sweep (this folder, OxideMemSP_edit_STOSAP_Ovacseep)
  donor_sweep.enabled = True: master_run.py runs the simulation once for every value in
  donor_sweep["values"] (default 5 log-spaced values 0.7 -> 0.01 e/uc) of doping_profiles[0], prints a
  summary table (electrons, Ef, band bending, color of each value) and overlays the band diagrams and
  electron densities, one color per value. Set enabled = False for a single run with the usual plots.
  donor_sweep.layer_charge: after the sweep, N_3D is integrated over every atomic layer (x its uc_area)
  to give e/uc per layer. Printed: the first n_layers STO layers from the interface for every value,
  target_layer (TiO2 #1) against the swept value with the value where it reaches target_e_per_uc
  (0.4 e/uc = Ti 3.6+ in the first unit cell, as reported in the paper), and where the electron peak
  sits in each run. Plotted: "Donor Sweep: Layer-resolved Electrons". save_csv writes the full table.

Charges at the interface
  doping_profiles : donor sheet of 0.3 e/uc in the first STO layer (offset 1 = SrO), step profile;
                    the offset-2 and offset-154 entries are kept at 0 for quick scans.
  dipole_configs  : one dipole of 0.8 e/uc in the TiO2 plane of the second STO unit cell (offset 4),
                    step profile (+ on the sapphire side, - on the film side, separation t/2).
                    delta_plus/minus_0 (0.1 nm) are only used by the delta and gaussian profiles.

Model choices
  STO: Ec = -3.86, Ev = -7.1 eV (vacuum level 0), m* 0.7 / 1.0, field-dependent eps (300 at low
  field); set is_eps_dynamic False to check bare band alignments with a constant eps_r = 300.
  Sapphire: Ec = -1.0, Ev = -9.9 eV, m* 0.41 / 0.36, eps_r 9.3. Vacuum: Ec = +100, Ev = -100 eV.
  "SapphireTop" (sapphire cell ending in an Al_IF layer with Ec lowered to -2.0 eV, i.e. a reduced
  gap at the interfacial Al layer) is defined for use as ["Sapphire*20", "SapphireTop*1", "STO*77"].
  area_Sapphire = (sqrt 3 / 2) (1.96 A)^2 only matters if charges are placed in sapphire layers.

HOW TO USE THIS FILE
--------------------
master_run.py imports `config` from one file in configurations/ (uncomment the one you want).
Everything the solver needs is in the `config` dictionary below:

1. Solver settings
   Nloops            maximum number of self-consistent loops
   tol               convergence tolerance on the potential, max|V_out - V_in| (V)
   n                 number of Schroedinger eigenstates per band (raise it if the highest
                     computed subband is not well above Ef)
   T                 temperature (K)
   fully_ionized_flag  True: donors/acceptors fully ionized; False: use E_bind_D / E_bind_A (eV)
   points_per_layer  mesh elements across the thinnest atomic layer (5-10 is typical)
   print_device_check  True: report stack / mesh / charges (in e/uc) before the loop starts
   print_polarization  True: inserted-dipole lines and the polarization (screening) balance
                       printed every loop

2. Mixing (how the potential is updated between loops)
   mixing_method     "anderson" (fast, default) or "alpha" (adaptive linear mixing)
   Anderson keys     mix_m (history length), mix_beta (linear fraction), mix_max_step (largest
                     potential change per loop, V)
   alpha keys        alpha (start value), alpha_min, alpha_max, grow_factor, shrink_factor
   Field-dependent eps (only for layers with is_eps_dynamic = True):
     eps_update      "input"  : eps recomputed from the input potential every loop (recommended)
                     "damped" : eps from the previous output, damped with mix_beta_eps
     eps_start       eps is held at its zero-field value for this many loops (lets V settle)
     eps_tol         relative eps change allowed at convergence
   If a run oscillates: lower mix_beta / mix_max_step, or switch to "alpha".

3. Fixed-charge profiles (charge_profile_defaults)
   Shape of every fixed charge inside its atomic layer, per kind ("polar", "doping", "dipole"):
     "delta"    : on the atomic plane (layer centre); dipoles on centre -/+ delta_plus/minus_0
     "step"     : uniform over the layer; dipoles: + over the left half, - over the right half
     "gaussian" : Gaussian on the layer centre (sigma = sigma_frac * t_layer), cut at the layer edges
   Override one charge with "profile" (doping/dipole entry) or "charge_profile" (layer dict).
   The total charge is the same for every shape; only its spatial distribution changes.

4. Plots and plot_settings
   plots             True/False per figure (the keys are the figure titles)
   material_colors   shading color per material; background_alpha = shading opacity (0-1)
   linewidth         one width for every line
   band_ylim         None -> the energy window follows the material with the largest real band
                     gap (gaps > max_real_gap_eV, e.g. vacuum, are ignored); or (ymin, ymax) in eV
   density_floor / density_decades   lower limit of the log density axes (m^-3)
   charge_xlim / charge_linear_ylim  zoom of the charge-distribution plots (nm / m^-3)
   save_png / save_svg   True: every figure is also saved as PNG (300 dpi) / SVG, named after its title
   figures_dir           folder for the saved figures; None = the code folder (next to master_run.py);
                         the folder is printed after saving

5. Boundary conditions (electron potential energy, eV)
   bc_left_type / bc_right_type   "dirichlet" (potential fixed to V_left/right_applied) or
                                  "neumann" (no electric field leaves the boundary)
   The Fermi level is found from global charge neutrality.

6. MATERIALS
   Each material: "uc_area" (in-plane unit-cell area, m^2; converts e/uc <-> sheet density) and a
   list of atomic "layers", each with
     name             label used in plots
     Ec, Ev           conduction / valence band edge before band bending (eV)
     meff_e, meff_h   electron / hole effective mass (m0)
     eps_r            relative permittivity (used when is_eps_dynamic is False, and inside dipole layers)
     is_eps_dynamic   True: eps follows eps_dynamic_func(E) (E in V/m)
     t_layer          thickness of the atomic layer (m)
     layer_charge     formal charge of the plane in e per unit cell (polar planes), placed with
                      the "polar" profile

7. stack_definition
   List of "Material*count" entries from z = 0 (left) to the right, e.g. ["STO*100", "LAO*20"].
   Each count repeats the material's full list of layers (one unit cell).

8. thickness_sweep (optional)
   enabled = True runs fixed_stack + sweep_mat*N for every N in uc_range and plots the 2D
   electron density (e/uc) versus thickness.

9. doping_profiles and dipole_configs
   Both are placed relative to an interface: "interface": [left material, right material] is the
   first place in the stack where these two materials meet; "direction" "right" counts into the
   right material, "left" into the left one; "layer_offset": [first, last] selects the layers
   (offset 0 = last layer of the left material, 1 = first layer of the right material;
   -1 as the last value = up to the end of the stack).
   doping entry : "type" "donor"/"acceptor", "value" in e per unit cell (sheet charge per layer)
   dipole entry : "value" q in e/uc, "delta_plus_0"/"delta_minus_0" = distance (m) of the + / -
                  charge from the layer centre (+ on the left, - on the right; negative value flips
                  it), "decay_mode" "none"/"exponential" with "decay_rate" (layers) across a range.
   Dipole layers keep a constant eps_r; add "eps_dynamic_inside": True to let eps(E) act there.
"""
import numpy as np


def sto_field_dependent_epsilon(E_V_per_m):
    """Field-dependent relative permittivity of SrTiO3 (van der Berg / Peelaers form).

    E_V_per_m: local electric field in V/m. 300 below 0.27 MV/cm; above it the integrated D/E form
    with a = 358.50, b = 1.84, c = 83.84, f = 0.15 and C = 736.30 (continuous at 0.27 MV/cm).
    """
    E_MV_cm = np.abs(E_V_per_m) * 1e-8
    a = 358.50
    b = 1.84
    c = 83.84
    f = 0.15
    C = 736.30

    if E_MV_cm <= 0.27:
        return 300.0
    else:
        return -(1.0 / E_MV_cm) * ((a / b) * np.exp(-b * E_MV_cm) + (c / f) * np.exp(-f * E_MV_cm) - C)


a_STO = 0.39e-9
t_STO_half = a_STO / 2.0
area_STO = a_STO**2
area_Sapphire = (np.sqrt(3)/2)*1.96e-10**2
t_Sapphire = 1.299e-9


config = {
    # --- Solver settings ---
    "Nloops": 2000,
    "tol": 1e-6,
    "n": 200,
    "T": 300,
    "fully_ionized_flag": True,
    "E_bind_D": 0.005,
    "E_bind_A": 0.025,
    "points_per_layer": 10,
    "print_device_check": True,
    "print_polarization": True,

    # --- Mixing ---
    "mixing_method": "anderson",
    "mix_m": 6,
    "mix_beta": 0.1,
    "mix_max_step": 0.1,
    "mix_beta_eps": 0.1,
    "eps_start": 20,
    "eps_tol": 1e-3,
    "eps_update": "input",
    "alpha": 0.05,
    "alpha_min": 1e-4,
    "alpha_max": 0.3,
    "grow_factor": 1.05,
    "shrink_factor": 0.5,

    # --- Fixed-charge profiles ---
    "charge_profile_defaults": {
        "polar": {"shape": "step", "sigma_frac": 0.25},
        "doping": {"shape": "step", "sigma_frac": 0.25},
        "dipole": {"shape": "step", "sigma_frac": 0.25},
    },

    # --- Plots ---
    "save_png": False,
    "save_svg": False,
    "figures_dir": None,
    "plots": {
        "band_diagram_wavefunctions": False,
        "carrier_distribution_heatmap": True,
        "charge_distribution_shaded": True,
        "conduction_band_wavefunctions": True,
        "band_diagram_carrier_density": True,
        "charge_distribution": True,
        "electric_field_dielectric_constant": True,
    },
    "plot_settings": {
        "material_colors": {
            "STO": "#f4a261",
            "Sapphire": "#4a90d9",
            "Vac": "#d9d9d9",
            "SapphireTop": "#2f6fb5",
        },
        "background_alpha": 0.35,
        "linewidth": 2.0,
        "band_ylim_exclude": [],
        "max_real_gap_eV": 20.0,
        "band_ylim": None,
        "density_floor": None,
        "density_decades": 1e-10,
        "charge_linear_ylim": None,
        "charge_xlim": None,
    },

    # --- Boundary conditions ---
    "bc_left_type": "dirichlet",
    "V_left_applied": 0.0,
    "bc_right_type": "neumann",
    "V_right_applied": 0.0,

    # --- Materials ---
    "MATERIALS": {
        "STO": {
            "uc_area": area_STO,
            "layers": [
                {
                    "name": "SrO",
                    "Ec": -3.86, "Ev": -7.1,
                    "meff_e": 0.7, "meff_h": 1.0,
                    "eps_r": 300.0, "is_eps_dynamic": True,
                    "eps_dynamic_func": sto_field_dependent_epsilon,
                    "t_layer": t_STO_half,
                    "layer_charge": 0.0,
                },
                {
                    "name": "TiO2",
                    "Ec": -3.86, "Ev": -7.1,
                    "meff_e": 0.7, "meff_h": 1.0,
                    "eps_r": 300.0, "is_eps_dynamic": True,
                    "eps_dynamic_func": sto_field_dependent_epsilon,
                    "t_layer": t_STO_half,
                    "layer_charge": 0.0,
                }
            ]
        },
        "Sapphire": {
            "uc_area": area_Sapphire,
            "layers": [
                {
                    "name": "Al2O3",
                    "Ec": -1.0, "Ev": -9.9,
                    "meff_e": 0.41, "meff_h": 0.36,
                    "eps_r": 9.3, "is_eps_dynamic": False,
                    "t_layer": t_Sapphire,
                    "layer_charge": 0.0,
                }
            ]
        },
        "Vac": {
            "uc_area": area_STO,
            "layers": [
                {
                    "name": "Vacuum",
                    "Ec": 100.0, "Ev": -100.0,
                    "meff_e": 1.0, "meff_h": 1.0,
                    "eps_r": 1.0, "is_eps_dynamic": False,
                    "t_layer": 2e-9,
                    "layer_charge": 0.0,
                }
            ]
        },
        "SapphireTop": {
            "uc_area": area_Sapphire,
            "layers": [
                {
                    "name": "Al2O3",
                    "Ec": -1.0, "Ev": -9.9,
                    "meff_e": 0.41, "meff_h": 0.36,
                    "eps_r": 9.3, "is_eps_dynamic": False,
                    "t_layer": 1.299e-9-0.2165e-9,
                    "layer_charge": 0.0,
                },
                {
                    "name": "Al_IF",
                    "Ec": -2.0, "Ev": -9.9,
                    "meff_e": 0.41, "meff_h": 0.36,
                    "eps_r": 9.3, "is_eps_dynamic": False,
                    "t_layer": 0.2165e-9,
                    "layer_charge": 0.0,
                }
            ]
        },
    },

    # --- Donor sweep: doping_profiles[doping_index] takes each value (e/uc); one run per value ---
    "donor_sweep": {
        "enabled": True,
        "doping_index": 0,
        "values": [float(v) for v in np.geomspace(0.7, 0.01, 5)],
        "colormap": "viridis",
        # electrons per atomic layer (e/uc) for every swept value (layer_charge.py)
        "layer_charge": {
            "enabled": True,
            "film": "STO",
            "n_layers": 12,                       # STO layers from the interface in the table / plot
            "target_layer": "TiO2 #1",            # first TiO2 plane on sapphire
            "target_e_per_uc": 0.4,               # Ti 3.6+ in the first unit cell (paper)
            "nominal_valence": {"TiO2": 4},       # prints the Ti oxidation state 4 - e/uc
            "save_csv": True,                     # Donor_Sweep_Layer_Electrons.csv in figures_dir
        },
    },

    # --- Stack, sweep, extra charges ---
    "stack_definition": ["Sapphire*10", "STO*77", "Vac*1"],
    "thickness_sweep": {
        "enabled": False,
        "fixed_stack": "Sapphire*30",
        "sweep_mat": "STO",
        "uc_range": [10, 77],
    },
    "doping_profiles": [
        {
            "type": "donor",
            "profile": "step",
            "value": +0.3,
            "interface": ["Sapphire", "STO"],
            "direction": "right",
            "layer_offset": [1, 1],
        },
        {
            "type": "donor",
            "profile": "step",
            "value": -0.0,
            "interface": ["Sapphire", "STO"],
            "direction": "right",
            "layer_offset": [2, 2],
        },
        {
            "type": "donor",
            "profile": "step",
            "value": +0.0,
            "interface": ["Sapphire", "STO"],
            "direction": "right",
            "layer_offset": [154, 154],
        },
    ],
    "dipole_configs": [
        {
            "interface": ["Sapphire", "STO"],
            "direction": "right",
            "profile": "step",
            "layer_offset": [4, 4],
            "value": 0.8,
            "delta_plus_0": 0.1e-9,
            "delta_minus_0": 0.1e-9,
            "decay_mode": "none",
            "decay_rate": 2,
        }
    ],
}
