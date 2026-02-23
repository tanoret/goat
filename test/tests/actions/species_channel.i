# Test input for SpeciesTransportAction: dissolved Cs + bulk offgas Cs_o + bulk precip Cs_p
# - Transfer is in the VOLUME (not boundary): Cs <-> Cs_o and Cs <-> Cs_p with independent coefficients.
# - Adds simple inlet Dirichlet and outlet zero-flux for all three variables via the Action's BC parameters.

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 20
[]

[Problem]
  linear_sys_names = 'Cs_system Cs_o_system Cs_p_system'
[]

# [Debug]
#   show_execution_order = 'always'
# []

# [Problem]
#   type=DumpObjectsProblem
# []

[SpeciesTransport]
  species = 'Cs'
  fluid_blocks = '0'
  initial_conditions = '1.0'

  # No decay, no growth, no fission
  parents = 'none'
  decay_constants = '0.1'
  add_parent_growth = false
  add_fission_source = false

  add_advection = false
  add_diffusion = true
  diffusion_coeff = 1.0

  enable_offgas = true
  offgas_species = 'Cs'
  offgas_mass_transfer_coefficient = 2.0 #mtc_off
  offgas_transfer_blocks = '0'
  offgas_blocks = '0'
  offgas_suffix = '_o'
  build_offgas_decay_chain = false

  enable_precip = true
  precip_species = 'Cs'
  precip_mass_transfer_coefficient = 5.0 #mtc_prec
  precip_transfer_blocks = '0'
  precip_blocks = '0'
  precip_suffix = '_p'
  build_precip_decay_chain = false

  dirichlet_boundaries = 'left right'
  dirichlet_values = 0.0

  offgas_dirichlet_boundaries = 'left right'
  offgas_dirichlet_values = 0.0

  precip_dirichlet_boundaries = 'left right'
  precip_dirichlet_values = 0.0

  # Use LinearFV outflow BCs at the outlet
  # outflow_boundaries = 'right'
  # offgas_outflow_boundaries = 'right'
  # precip_outflow_boundaries = 'right'
  # use_two_term_bc_expansion = true
[]

[Executioner]
  type = Transient
  dt = 10.0
  end_time = 100.0

  system_names = 'Cs_system Cs_o_system Cs_p_system'
[]

[Outputs]
  console = true
  exodus = true
[]
