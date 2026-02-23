#pragma once

#include "Action.h"
#include "MooseTypes.h"

#include <map>
#include <set>
#include <string>
#include <vector>

/**
 * SpeciesTransportAction
 *
 * Creates linear FV variables and kernels for a dissolved (fluid) species set, and optionally
 * creates two additional "bulk phase" companion variables for each selected species:
 *   - offgas:      suffix "_o" (configurable)
 *   - precipitate: suffix "_p" (configurable)
 *
 * Bulk transfer is modeled between dissolved and phase variables using LinearFVVolumetricHeatTransfer:
 *   fluid equation uses is_solid=false  -> sink term proportional to (C_phase - C_fluid)
 *   phase equation uses is_solid=true   -> source term proportional to (C_fluid - C_phase)
 *
 * Each phase has its own independent mass-transfer coefficient functor name.
 *
 * Optional FVDirichletBC and FVNeumannBC can be automatically added for dissolved, offgas, and precip variables.
 *
 * Backward compatibility:
 *   The legacy "stripping/solid" options are preserved (enable_stripping, stripped_species, solid_suffix, etc.)
 *   and continue to use the older reference-variable form (T_solid = solid_reference).
 *
 * NOTE:
 *   In this MOOSE build, several coefficients are MooseFunctorName (e.g. LinearFVReaction::coeff,
 *   LinearFVSource::scaling_factor, LinearFVVolumetricHeatTransfer::h_solid_fluid). Constants are passed
 *   as numeric strings wrapped in MooseFunctorName.
 */
class SpeciesTransportAction : public Action
{
public:
  static InputParameters validParams();
  SpeciesTransportAction(const InputParameters & parameters);

  void act() override;

protected:
  void addVariables();
  void addKernels();
  void addBCs();
  void addInitialConditions();

  std::string objectPrefix() const;

  static bool isNoParent(const VariableName & name);

  VariableName phaseName(const VariableName & base, const std::string & suffix) const;
  VariableName solidName(const VariableName & base) const;

  void addLinearFVKernel(const std::string & type,
                         const std::string & name,
                         InputParameters & params) const;

  void addLinearFVBC(const std::string & type,
                   const std::string & name,
                   InputParameters & params) const;
// Helper conversions for this build
  static LinearVariableName asLinearVar(const VariableName & v);
  static MooseFunctorName asConstFunctor(Real value);

  // Build requested + descendants closure in the original species order
  std::vector<VariableName> buildDecayChainClosure(const std::vector<VariableName> & requested) const;
  std::vector<VariableName> stableSubset(const std::vector<VariableName> & requested) const;

  // --- Optional OpenMC depletion chain XML parsing (manual, no XML library) ---
  void populateFromDecayChainXml();
  static std::string normalizeName(std::string s);

  // --- Parsed inputs: dissolved (fluid) species ---
  std::vector<VariableName> _species;
  std::vector<VariableName> _parents;          // same size as _species or empty
  std::vector<Real> _decay_constants;          // same size as _species or empty
  std::vector<Real> _fission_yields;           // same size as _species or empty
  std::vector<Real> _initial_conditions;       // optional



  // --- Optional OpenMC depletion chain XML parsing inputs ---
  FileName _decay_chain_xml;
  bool _xml_override_input;
  VariableName _xml_fission_yield_parent;
  Real _xml_fission_yield_energy;
  Real _xml_fission_yield_energy_tol;
  bool _xml_warn_missing_data;
  std::vector<SubdomainName> _fluid_blocks;
  std::vector<SubdomainName> _fission_blocks;

  bool _add_advection;
  bool _add_diffusion;
  MooseFunctorName _diffusion_coeff;

  bool _add_fission_source;
  MooseFunctorName _fission_source_density;

  bool _add_parent_growth;

  std::string _variable_type;

  // solver_sys is SolverSystemName in this build (not std::string)
  SolverSystemName _solver_sys;
  std::string _solver_sys_suffix;

  // --- Offgas bulk phase (_o) ---
  bool _enable_offgas;
  bool _build_offgas_decay_chain;
  std::vector<VariableName> _offgas_requested; // subset of _species for transfer
  std::vector<VariableName> _offgas_species;   // requested (+ descendants if enabled), in species order
  std::vector<SubdomainName> _offgas_blocks;
  std::vector<SubdomainName> _offgas_transfer_blocks;
  std::string _offgas_suffix;
  MooseFunctorName _offgas_mtc;

  // --- Precipitate bulk phase (_p) ---
  bool _enable_precip;
  bool _build_precip_decay_chain;
  std::vector<VariableName> _precip_requested; // subset of _species for transfer
  std::vector<VariableName> _precip_species;   // requested (+ descendants if enabled), in species order
  std::vector<SubdomainName> _precip_blocks;
  std::vector<SubdomainName> _precip_transfer_blocks;
  std::string _precip_suffix;
  MooseFunctorName _precip_mtc;

  // --- Optional auto-BC configuration ---
  std::vector<BoundaryName> _dirichlet_boundaries;
  std::vector<Real> _dirichlet_values;

  std::vector<BoundaryName> _neumann_boundaries;
  std::vector<Real> _neumann_values;

  std::vector<BoundaryName> _outflow_boundaries;
  std::vector<BoundaryName> _offgas_outflow_boundaries;
  std::vector<BoundaryName> _precip_outflow_boundaries;
  bool _use_two_term_bc_expansion;


  std::vector<BoundaryName> _offgas_dirichlet_boundaries;
  std::vector<Real> _offgas_dirichlet_values;

  std::vector<BoundaryName> _offgas_neumann_boundaries;
  std::vector<Real> _offgas_neumann_values;

  std::vector<BoundaryName> _precip_dirichlet_boundaries;
  std::vector<Real> _precip_dirichlet_values;

  std::vector<BoundaryName> _precip_neumann_boundaries;
  std::vector<Real> _precip_neumann_values;

  // --- Legacy stripping/solid options (preserved) ---
  bool _enable_stripping;
  bool _build_solid_decay_chain;

  std::vector<VariableName> _stripped_species; // subset of _species for legacy stripping
  std::vector<VariableName> _solid_species;    // stripped (+ descendants if enabled)
  std::vector<SubdomainName> _solid_blocks;
  std::vector<SubdomainName> _strip_blocks;

  std::string _solid_suffix;
  VariableName _solid_reference;
  MooseFunctorName _mass_transfer_coefficient;

  // VariableName is not hashable in this build -> use std::map
  std::map<std::string, std::size_t> _index_lower; // lowercase species name -> index
  std::map<VariableName, std::size_t> _index;
};
