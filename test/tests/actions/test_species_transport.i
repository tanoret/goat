[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 5
[]

[Problem]
  # Keep these if your app wants them explicitly
  linear_sys_names = 'br91_system kr91_system kr91_o_system'
[]

[SpeciesTransport]
  # --- Species definition ---
  species = 'br91 kr91'
  parents = 'none br91'
  decay_constants = '1.0 0.5'

  # --- Where to apply the fluid species equations ---
  fluid_blocks = '0'

  # --- Transport terms ---
  add_advection = false
  add_diffusion = true
  diffusion_coeff = 1.0 #'D'            # only needed if add_diffusion = true

  # --- Optional fission source (off here) ---
  add_fission_source = true
  fission_source_density = 1.0 #'Sf'    # only needed if add_fission_source = true
  fission_yields = '1.0 1.0'       # must match species if add_fission_source = true

  # --- Bateman production term from parent ---
  add_parent_growth = true

  # --- Stripping / solid deposition (enabled) ---
  enable_stripping = true
  stripped_species = 'kr91'
  strip_blocks = '0'

  solid_suffix = '_o'
  solid_reference = 0.0 #'T_solid_0'
  mass_transfer_coefficient = 1.0 #'mtc_A_to_V'
  build_solid_decay_chain = true
[]

# [Variables]
#   # Reference variable used by LinearFVVolumetricHeatTransfer.
#   # It has NO equation -> do NOT solve its system (handled in Executioner below).
#   [T_solid_0]
#     type = MooseLinearVariableFVReal
#     block = '0'
#     solver_sys = Tsolid_system
#     initial_condition = 0.0
#   []
# []

[Executioner]
  type = Transient
  dt = 0.1
  end_time = 0.2

  # CRITICAL: Only solve the species systems.
  # This avoids PETSc failing on the singular Tsolid_system.
  system_names = 'br91_system kr91_system kr91_o_system'
[]

[Outputs]
  console = true
  exodus = false
[]
