# master_run.py
"""
Entry point of the SPHOx Schroedinger-Poisson heterostructure solver.

How to run
    1. Pick a heterostructure: uncomment exactly one `from configurations... import config` line below
       (each file in configurations/ explains its own settings at the top).
    2. Optionally force a mixing method with MIXING_METHOD_OVERRIDE ("anderson" or "alpha").
    3. python master_run.py

What happens, step by step
    0. donor sweep (if config["donor_sweep"]["enabled"]): run_donor_sweep repeats the simulation for every
       donor value and overlays band diagrams + electron densities instead of steps 1-3 (donor_sweep.py),
       then splits the electrons per atomic layer (e/uc per layer, target layer)      (layer_charge.py)
    1. run_heterostructure_simulation   -> stack, mesh, material properties, fixed charges and the
                                           self-consistent Schroedinger-Poisson loop    (simulation.py)
    2. run_thickness_sweep (if enabled)  -> critical-thickness curve                     (thickness_sweep.py)
    3. plot_all_results                  -> the figures switched on in config["plots"]   (plotting.py)

Module map
    configurations/         one config_*.py per heterostructure (materials, stack, charges, settings)
    master_helper.py        find_Ef_general, Schroed1D_dolfin, Poisson_dolfin (FEniCS solvers)
    stack_geometry.py       stack expansion, layer boundaries, interface-relative layer lookup
    mesh_generation.py      exact + uniform z mesh, nodal widths
    material_properties.py  band edges, masses, (field-dependent) permittivity on the mesh
    charge_profiles.py      delta / step / gaussian placement of a sheet charge
    fixed_charges.py        polar planes, doping profiles, split-charge dipoles
    mixers.py               Anderson / adaptive-alpha mixing schemes
    scf_solver.py           FEniCS init + self-consistent loop
    diagnostics.py          device check and per-loop polarization balance
    simulation.py           run_heterostructure_simulation (ties the above together)
    thickness_sweep.py      critical-thickness sweep
    donor_sweep.py          donor-density sweep (overlaid runs)
    layer_charge.py         electrons per atomic layer (e/uc) for every run of the donor sweep
    plotting.py             all figures
"""
import warnings
import dolfin as df

# from configurations.config_LAOiSTO import config
# from configurations.config_LLOiSBO import config
# from configurations.config_STO100iSTO111 import config
# from configurations.config_STOiGTO import config
from configurations.config_STOiSAP import config

from simulation import run_heterostructure_simulation
from thickness_sweep import run_thickness_sweep
from donor_sweep import run_donor_sweep
from plotting import plot_all_results

warnings.filterwarnings("ignore")
df.set_log_level(df.LogLevel.WARNING)

# Optional: override the mixing method chosen in the config file ("anderson" or "alpha")
MIXING_METHOD_OVERRIDE = None


if __name__ == "__main__":
    if MIXING_METHOD_OVERRIDE is not None:
        config["mixing_method"] = MIXING_METHOD_OVERRIDE

    if config.get("donor_sweep", {}).get("enabled", False):
        # one run per donor value, overlaid band diagrams + electron densities
        run_donor_sweep(config)
    else:
        res = run_heterostructure_simulation(config)

        if config.get("thickness_sweep", {}).get("enabled", False):
            run_thickness_sweep(config)

        plot_all_results(res, config)
