# Species transport input using OpenMC depletion chain data (ENDF/B-VIII.1 thermal)
# Multi-system variant (default Action behavior): each variable lives in its own <var>_system.
# This mirrors the style of your example inputs, but the system_names list is long by construction.
#
# Tracks 85 nuclides (actinides + key fission products)

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 50
[]

[Problem]
  linear_sys_names = 'U235_system U236_system U238_system U234_system U233_system
                      Th232_system Th233_system Pa233_system Pa231_system Np237_system
                      Np239_system Pu238_system Pu239_system Pu240_system Pu241_system
                      Pu242_system Am241_system Am242_m1_system Am243_system Cm242_system
                      Cm243_system Cm244_system Cm245_system Cm246_system Te132_system
                      I132_system Xe132_system Te133_system I133_system Xe133_system
                      Cs133_system Te134_system I134_system Xe134_system Cs134_system
                      Te135_system I135_system Xe135_system Cs135_system Xe136_system
                      Cs136_system Cs137_system Ba137_m1_system Ba137_system Ba140_system
                      La140_system Ce140_system Pr140_system Sr89_system Sr90_system Y90_system
                      Y91_system Zr95_system Nb95_system Mo99_system Tc99_system Ru103_system Rh103_system
                      Pd103_system Ru106_system Rh106_system Pd106_system Kr85_system Kr87_system
                      Kr88_system Kr89_system Xe131_system Xe133_m1_system Xe135_m1_system
                      Sm149_system Sm151_system Eu155_system Gd155_system Se79_system
                      Br79_system Br81_system Kr83_system Kr84_system Xe129_system I129_system
                      Cs129_system Nd143_system Nd145_system Pm147_system Sm147_system
                      Kr83_o_system Kr84_o_system Kr85_o_system Kr87_o_system Kr88_o_system Kr89_o_system
                      Xe131_o_system Xe132_o_system Xe133_o_system Xe133_m1_o_system Xe134_o_system Xe135_o_system
                      Xe135_m1_o_system Xe136_o_system Ru103_p_system Ru106_p_system Rh103_p_system Rh106_p_system
                      Pd103_p_system Pd106_p_system Sm149_p_system Sm151_p_system Nd143_p_system Nd145_p_system'
[]

[SpeciesTransport]
  # ---------- Species list ----------
  species = 'U235 U236 U238 U234 U233 Th232 Th233 Pa233 Pa231 Np237 Np239 Pu238 Pu239 Pu240 Pu241 Pu242
             Am241 Am242_m1 Am243 Cm242 Cm243 Cm244 Cm245 Cm246 Te132 I132 Xe132 Te133 I133 Xe133 Cs133
             Te134 I134 Xe134 Cs134 Te135 I135 Xe135 Cs135 Xe136 Cs136 Cs137 Ba137_m1 Ba137 Ba140 La140
             Ce140 Pr140 Sr89 Sr90 Y90 Y91 Zr95 Nb95 Mo99 Tc99 Ru103 Rh103 Pd103 Ru106 Rh106 Pd106
             Kr85 Kr87 Kr88 Kr89 Xe131 Xe133_m1 Xe135_m1 Sm149 Sm151 Eu155 Gd155 Se79 Br79 Br81 Kr83 Kr84
             Xe129 I129 Cs129 Nd143 Nd145 Pm147 Sm147'
  fluid_blocks = '0'

  # ---------- Pull decay-chain data from OpenMC XML ----------
  decay_chain_xml = 'chain_endfb81_thermal.xml'
  xml_override_input = true

  xml_fission_yield_parent = 'U235'
  xml_fission_yield_energy = 0.0253

  # ---------- Transport terms ----------
  add_advection = false
  add_diffusion = true
  diffusion_coeff = 1.0

  # ---------- Physics ----------
  add_parent_growth = true

  add_fission_source = true
  fission_source_density = 1.0

  # ---------- Optional bulk phases ----------
  enable_offgas = true
  build_offgas_decay_chain = false
  offgas_species = 'Kr83 Kr84 Kr85 Kr87 Kr88 Kr89
                    Xe131 Xe132 Xe133 Xe133_m1 Xe134 Xe135 Xe135_m1 Xe136'
  offgas_mass_transfer_coefficient = 2.0
  offgas_transfer_blocks = '0'
  offgas_blocks = '0'
  offgas_suffix = '_o'

  enable_precip = true
  build_precip_decay_chain = false
  precip_species = 'Ru103 Ru106 Rh103 Rh106 Pd103 Pd106 Sm149 Sm151 Nd143 Nd145'
  precip_mass_transfer_coefficient = 5.0
  precip_transfer_blocks = '0'
  precip_blocks = '0'
  precip_suffix = '_p'

  # ---------- Boundary conditions ----------
  dirichlet_boundaries = 'left'
  dirichlet_values = 0.0
  outflow_boundaries = 'right'
  use_two_term_bc_expansion = true

  offgas_dirichlet_boundaries = 'left'
  offgas_dirichlet_values = 0.0
  offgas_outflow_boundaries = 'right'

  precip_dirichlet_boundaries = 'left'
  precip_dirichlet_values = 0.0
  precip_outflow_boundaries = 'right'
[]

[Executioner]
  type = Transient
  dt = 1.0
  end_time = 100.0

  system_names = 'U235_system U236_system U238_system U234_system U233_system Th232_system Th233_system Pa233_system Pa231_system Np237_system Np239_system Pu238_system Pu239_system Pu240_system Pu241_system Pu242_system Am241_system Am242_m1_system Am243_system Cm242_system Cm243_system Cm244_system Cm245_system Cm246_system Te132_system I132_system Xe132_system Te133_system I133_system Xe133_system Cs133_system Te134_system I134_system Xe134_system Cs134_system Te135_system I135_system Xe135_system Cs135_system Xe136_system Cs136_system Cs137_system Ba137_m1_system Ba137_system Ba140_system La140_system Ce140_system Pr140_system Sr89_system Sr90_system Y90_system Y91_system Zr95_system Nb95_system Mo99_system Tc99_system Ru103_system Rh103_system Pd103_system Ru106_system Rh106_system Pd106_system Kr85_system Kr87_system Kr88_system Kr89_system Xe131_system Xe133_m1_system Xe135_m1_system Sm149_system Sm151_system Eu155_system Gd155_system Se79_system Br79_system Br81_system Kr83_system Kr84_system Xe129_system I129_system Cs129_system Nd143_system Nd145_system Pm147_system Sm147_system Kr83_o_system Kr84_o_system Kr85_o_system Kr87_o_system Kr88_o_system Kr89_o_system Xe131_o_system Xe132_o_system Xe133_o_system Xe133_m1_o_system Xe134_o_system Xe135_o_system Xe135_m1_o_system Xe136_o_system Ru103_p_system Ru106_p_system Rh103_p_system Rh106_p_system Pd103_p_system Pd106_p_system Sm149_p_system Sm151_p_system Nd143_p_system Nd145_p_system'
[]

[Outputs]
  console = true
  exodus = true
[]
