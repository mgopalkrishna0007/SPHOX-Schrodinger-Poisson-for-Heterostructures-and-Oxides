# config_LLOiSBO.py
"""
LaLuO3 / SrBiO3 -- polar LLO spacer between two SBO layers
=========================================================

System
  SBO (20 unit cells) / LLO (3 unit cells) / SBO (20 unit cells), T = 300 K.
  LLO is polar: LaO planes +1 e/uc, LuO2 planes -1 e/uc (delta profile); SBO planes are neutral.
  Both ends are fixed at 0 V (Dirichlet), so the polar LLO layer sits between two grounded regions.

Model choices
  One pseudocubic lattice for both materials: a = 4.18 A (sublayer a/2, uc_area a^2).
  LLO Ec = 2.0, Ev = -2.5 eV (estimated from the published DOS); SBO gap 1.3 eV centred at 0
  (Ec = 0.65, Ev = -0.65 eV). eps_r (LLO 24, SBO 30) and the masses are placeholders.
  Mixing: Anderson.

Typical changes
  LLO thickness -> "LLO*N" in stack_definition; e.g. ["SBO*50", "LLO*4"] for a single interface.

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

a_LLO = 4.18e-10
t_layer_half = a_LLO / 2.0
area_uc = a_LLO**2


config = {
    # --- Solver settings ---
    "Nloops": 1000,
    "tol": 1e-10,
    "n": 100,
    "T": 300,
    "fully_ionized_flag": True,
    "E_bind_D": 0.005,
    "E_bind_A": 0.025,
    "points_per_layer": 5,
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
    "alpha_max": 0.03,
    "grow_factor": 1.05,
    "shrink_factor": 0.5,

    # --- Fixed-charge profiles ---
    "charge_profile_defaults": {
        "polar": {"shape": "delta", "sigma_frac": 0.25},
        "doping": {"shape": "delta", "sigma_frac": 0.25},
        "dipole": {"shape": "delta", "sigma_frac": 0.25},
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
            "LLO": "#2a9d8f",
            "SBO": "#e9c46a",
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
    "bc_right_type": "dirichlet",
    "V_right_applied": 0.0,

    # --- Materials ---
    "MATERIALS": {
        "LLO": {
            "uc_area": area_uc,
            "layers": [
                {
                    "name": "LaO",
                    "Ec": 2.0, "Ev": -2.5,
                    "meff_e": 0.4, "meff_h": 1.2,
                    "eps_r": 24.0, "is_eps_dynamic": False,
                    "t_layer": t_layer_half,
                    "layer_charge": 1.0,
                },
                {
                    "name": "LuO2",
                    "Ec": 2.0, "Ev": -2.5,
                    "meff_e": 0.4, "meff_h": 1.2,
                    "eps_r": 24.0, "is_eps_dynamic": False,
                    "t_layer": t_layer_half,
                    "layer_charge": -1.0,
                }
            ]
        },
        "SBO": {
            "uc_area": area_uc,
            "layers": [
                {
                    "name": "SrO",
                    "Ec": 0.65, "Ev": -0.65,
                    "meff_e": 0.4, "meff_h": 1.2,
                    "eps_r": 30.0, "is_eps_dynamic": False,
                    "t_layer": t_layer_half,
                    "layer_charge": 0.0,
                },
                {
                    "name": "BiO2",
                    "Ec": 0.65, "Ev": -0.65,
                    "meff_e": 0.4, "meff_h": 1.2,
                    "eps_r": 30.0, "is_eps_dynamic": False,
                    "t_layer": t_layer_half,
                    "layer_charge": 0.0,
                }
            ]
        },
    },

    # --- Stack and extra charges ---
    "stack_definition": ["SBO*20", "LLO*3", "SBO*20"],
    "doping_profiles": [],
    "dipole_configs": [],
}
