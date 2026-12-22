# configurations/__init__.py
"""
Configuration files for the SPHOx Schroedinger-Poisson solver.

Each config_*.py defines one heterostructure as a dictionary named `config` (materials, stack,
fixed charges, solver / mixing / plot settings) and explains its settings at the top of the file.
Select one in master_run.py, e.g.

    from configurations.config_STOiSAP import config

  config_LAOiSTO.py          LaAlO3 / SrTiO3: polar-catastrophe 2DEG (LAO polar planes)
  config_LLOiSBO.py          SrBiO3 / LaLuO3 / SrBiO3: polar LLO spacer between grounded SBO
  config_STO100iSTO111.py    SrTiO3(100) / SrTiO3(111): non-polar / polar orientation interface
  config_STOiGTO.py          SrTiO3 / GdTiO3: donor-sheet 2DEG, benchmark of Peelaers et al. 2015
  config_STOiSAP.py          Sapphire / SrTiO3 membrane with interface doping and dipole

To add a new system, copy the closest file, rename it, and edit MATERIALS and stack_definition.
"""
