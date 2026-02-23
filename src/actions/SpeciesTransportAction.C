#include "SpeciesTransportAction.h"

#include "FEProblem.h"
#include "Factory.h"
#include "MooseError.h"
#include "MooseUtils.h"

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <set>
#include <sstream>
#include <fstream>
#include <cmath>
#include <limits>

// IMPORTANT: Make sure "goatApp" matches what you register in Registry::registerActionsTo(...)
registerMooseAction("goatApp", SpeciesTransportAction, "add_variable");
registerMooseAction("goatApp", SpeciesTransportAction, "add_fv_ic");
registerMooseAction("goatApp", SpeciesTransportAction, "add_linear_fv_kernel");
registerMooseAction("goatApp", SpeciesTransportAction, "add_bc");

InputParameters
SpeciesTransportAction::validParams()
{
  InputParameters params = Action::validParams();

  // -----------------------
  // Dissolved (fluid) species
  // -----------------------
  params.addRequiredParam<std::vector<VariableName>>(
      "species",
      "Species variables to create (e.g. 'br91 kr91 rb91 sr91 y91').");

  params.addParam<std::vector<VariableName>>(
      "parents",
      {},
      "Optional parent list (same length as 'species'). Use 'none' or empty for no parent.");

  params.addParam<std::vector<Real>>(
      "decay_constants",
      {},
      "Optional decay constants lambda for each species (same length as 'species').");

  params.addParam<std::vector<Real>>(
      "fission_yields",
      {},
      "Optional yields for each species (same length as 'species'). Used if add_fission_source=true.");


  // -----------------------
  // Optional OpenMC depletion chain XML parsing (manual, no XML library)
  // -----------------------
  params.addParam<FileName>(
      "decay_chain_xml",
      FileName(),
      "Path to an OpenMC depletion chain XML file (e.g. chain_endfb81_thermal.xml). "
      "If provided, the Action can populate parents/decay_constants/fission_yields from the file.");

  params.addParam<bool>(
      "xml_override_input",
      false,
      "If true, values read from decay_chain_xml overwrite any explicitly-provided parents/decay_constants/fission_yields. "
      "If false, XML data is only used when those vectors are not provided.");

  params.addParam<VariableName>(
      "xml_fission_yield_parent",
      "U235",
      "Nuclide name whose neutron_fission_yields table is used to populate fission_yields.");

  params.addParam<Real>(
      "xml_fission_yield_energy",
      -1.0,
      "Requested fission yield energy in eV. If < 0, the first yield energy in the XML is used. "
      "If >= 0, the nearest available energy table is used.");

  params.addParam<Real>(
      "xml_fission_yield_energy_tol",
      1e-8,
      "Relative tolerance used to assess the selected fission yield energy match.");

  params.addParam<bool>(
      "xml_warn_missing_data",
      true,
      "If true, emit warnings when requested species are missing in the XML, have no in-list parent, "
      "or have no fission yield entry (those values default to 0 or 'none').");

  params.addParam<std::vector<Real>>(
      "initial_conditions",
      {},
      "Optional initial conditions. Ordering: fluid species first (same order as 'species'), then offgas vars "
      "(in offgas closure order), then precip vars (in precip closure order), then legacy solid vars "
      "(in legacy solid closure order if enabled).");

  params.addRequiredParam<std::vector<SubdomainName>>(
      "fluid_blocks",
      "Blocks where dissolved species variables and dissolved kernels will be defined.");

  params.addParam<std::vector<SubdomainName>>(
      "fission_blocks",
      {},
      "Blocks where fission source kernels are applied. Defaults to fluid_blocks if empty.");

  // Keep defaults consistent with your existing action
  params.addParam<bool>("add_advection", true, "Add LinearFVScalarAdvection kernels.");
  params.addParam<bool>("add_diffusion", true, "Add LinearFVDiffusion kernels.");

  // IMPORTANT: Provide defaults so getParam() is always safe
  params.addParam<MooseFunctorName>(
      "diffusion_coeff",
      MooseFunctorName(""),
      "Diffusion coefficient functor name (required if add_diffusion=true).");

  params.addParam<bool>("add_fission_source", false, "Add LinearFVSource kernels for fission source.");

  params.addParam<MooseFunctorName>(
      "fission_source_density",
      MooseFunctorName(""),
      "Fission source density functor name (required if add_fission_source=true).");

  params.addParam<bool>(
      "add_parent_growth",
      false,
      "If true and parents[] provided, add Bateman growth source kernels: +lambda_parent * parent.");

  params.addParam<std::string>(
      "variable_type",
      "MooseLinearVariableFVReal",
      "Variable type for created FV variables.");

  // solver_sys param must be SolverSystemName (NOT std::string)
  params.addParam<SolverSystemName>(
      "solver_sys",
      SolverSystemName(),
      "If non-empty, all created variables share this linear system name. "
      "If empty, each variable uses <var><solver_sys_suffix>.");

  params.addParam<std::string>(
      "solver_sys_suffix",
      "_system",
      "Suffix used to form solver_sys when solver_sys is empty.");

  // -----------------------
  // Offgas bulk phase (_o)
  // -----------------------
  params.addParam<bool>("enable_offgas", false, "Enable offgas variables and bulk transfer coupling Cs <-> Cs_o.");
  params.addParam<bool>(
      "build_offgas_decay_chain",
      true,
      "If true, create offgas variables for selected species and their descendants (based on parents list).");
  params.addParam<std::vector<VariableName>>(
      "offgas_species",
      {},
      "Species that transfer from dissolved to offgas (subset of 'species'). Transfer is created only for these.");
  params.addParam<std::vector<SubdomainName>>(
      "offgas_transfer_blocks",
      {},
      "Blocks where offgas bulk transfer kernels are applied. Defaults to fluid_blocks if empty.");
  params.addParam<std::vector<SubdomainName>>(
      "offgas_blocks",
      {},
      "Blocks where offgas variables and offgas kernels are defined. Defaults to offgas_transfer_blocks if empty.");
  params.addParam<std::string>("offgas_suffix", "_o", "Suffix for offgas species variables.");
  params.addParam<MooseFunctorName>(
      "offgas_mass_transfer_coefficient",
      MooseFunctorName(""),
      "Mass transfer coefficient functor name used in offgas transfer kernels.");

  // -----------------------
  // Precipitate bulk phase (_p)
  // -----------------------
  params.addParam<bool>("enable_precip", false, "Enable precipitate variables and bulk transfer coupling Cs <-> Cs_p.");
  params.addParam<bool>(
      "build_precip_decay_chain",
      true,
      "If true, create precipitate variables for selected species and their descendants (based on parents list).");
  params.addParam<std::vector<VariableName>>(
      "precip_species",
      {},
      "Species that transfer from dissolved to precipitate (subset of 'species'). Transfer is created only for these.");
  params.addParam<std::vector<SubdomainName>>(
      "precip_transfer_blocks",
      {},
      "Blocks where precip bulk transfer kernels are applied. Defaults to fluid_blocks if empty.");
  params.addParam<std::vector<SubdomainName>>(
      "precip_blocks",
      {},
      "Blocks where precip variables and precip kernels are defined. Defaults to precip_transfer_blocks if empty.");
  params.addParam<std::string>("precip_suffix", "_p", "Suffix for precipitate species variables.");
  params.addParam<MooseFunctorName>(
      "precip_mass_transfer_coefficient",
      MooseFunctorName(""),
      "Mass transfer coefficient functor name used in precip transfer kernels.");

  // -----------------------
  // Optional LinearFVBCs for each group
  // -----------------------
  params.addParam<std::vector<BoundaryName>>(
      "dirichlet_boundaries",
      {},
      "Dirichlet BC boundaries for dissolved species (LinearFVAdvectionDiffusionFunctorDirichletBC).");
  params.addParam<std::vector<Real>>(
      "dirichlet_values",
      {},
      "Dirichlet BC values. Size 1 applies to all dissolved species; size Nspecies applies per species.");

  params.addParam<std::vector<BoundaryName>>(
      "neumann_boundaries",
      {},
      "Neumann (flux) BC boundaries for dissolved species (LinearFVAdvectionDiffusionFunctorNeumannBC).");
  params.addParam<std::vector<Real>>(
      "neumann_values",
      {},
      "Neumann BC values. Size 1 applies to all dissolved species; size Nspecies applies per species.");

  params.addParam<std::vector<BoundaryName>>(
      "outflow_boundaries",
      {},
      "Outflow boundaries for dissolved species (LinearFVAdvectionDiffusionOutflowBC).");

  params.addParam<bool>(
      "use_two_term_bc_expansion",
      false,
      "If true, set use_two_term_expansion=true on created outflow boundary conditions.");

  params.addParam<std::vector<BoundaryName>>(
      "offgas_dirichlet_boundaries",
      {},
      "Dirichlet BC boundaries for offgas variables (LinearFVAdvectionDiffusionFunctorDirichletBC).");
  params.addParam<std::vector<Real>>(
      "offgas_dirichlet_values",
      {},
      "Dirichlet BC values. Size 1 applies to all offgas vars; size Noffgas applies per offgas var.");

  params.addParam<std::vector<BoundaryName>>(
      "offgas_neumann_boundaries",
      {},
      "Neumann (flux) BC boundaries for offgas variables (LinearFVAdvectionDiffusionFunctorNeumannBC).");
  params.addParam<std::vector<Real>>(
      "offgas_neumann_values",
      {},
      "Neumann BC values. Size 1 applies to all offgas vars; size Noffgas applies per offgas var.");

  params.addParam<std::vector<BoundaryName>>(
      "offgas_outflow_boundaries",
      {},
      "Outflow boundaries for offgas variables (LinearFVAdvectionDiffusionOutflowBC).");

  params.addParam<std::vector<BoundaryName>>(
      "precip_dirichlet_boundaries",
      {},
      "Dirichlet BC boundaries for precip variables (LinearFVAdvectionDiffusionFunctorDirichletBC).");
  params.addParam<std::vector<Real>>(
      "precip_dirichlet_values",
      {},
      "Dirichlet BC values. Size 1 applies to all precip vars; size Nprecip applies per precip var.");

  params.addParam<std::vector<BoundaryName>>(
      "precip_neumann_boundaries",
      {},
      "Neumann (flux) BC boundaries for precip variables (LinearFVAdvectionDiffusionFunctorNeumannBC).");
  params.addParam<std::vector<Real>>(
      "precip_neumann_values",
      {},
      "Neumann BC values. Size 1 applies to all precip vars; size Nprecip applies per precip var.");

  params.addParam<std::vector<BoundaryName>>(
      "precip_outflow_boundaries",
      {},
      "Outflow boundaries for precip variables (LinearFVAdvectionDiffusionOutflowBC).");

  // -----------------------
  // Legacy stripping / solid phase options (preserved)
  // -----------------------
  params.addParam<bool>("enable_stripping", false, "LEGACY: Enable creation of solid variables and stripping kernels.");
  params.addParam<bool>(
      "build_solid_decay_chain",
      true,
      "LEGACY: If true, create solid variables for stripped species and their descendants (based on parents list).");
  params.addParam<std::vector<VariableName>>(
      "stripped_species",
      {},
      "LEGACY: List of species that participate in stripping (subset of species).");
  params.addParam<std::vector<SubdomainName>>(
      "strip_blocks",
      {},
      "LEGACY: Blocks where stripping coupling kernels (LinearFVVolumetricHeatTransfer) are applied.");
  params.addParam<std::vector<SubdomainName>>(
      "solid_blocks",
      {},
      "LEGACY: Blocks where solid variables are defined. If empty, defaults to strip_blocks.");
  params.addParam<std::string>("solid_suffix", "_o", "LEGACY: Suffix for solid/deposited species variables.");
  params.addParam<VariableName>(
      "solid_reference",
      "T_solid_0",
      "LEGACY: Reference variable used as T_solid in LinearFVVolumetricHeatTransfer.");
  params.addParam<MooseFunctorName>(
      "mass_transfer_coefficient",
      MooseFunctorName(""),
      "LEGACY: Mass transfer coefficient functor name (h_solid_fluid) used in stripping kernels.");

  params.addClassDescription(
      "Automatically sets up linear FV species transport with optional offgas (_o) and precipitate (_p) "
      "bulk phases (coupled in the volume) plus optional FV boundary conditions. Legacy stripping is preserved.");

  return params;
}

LinearVariableName
SpeciesTransportAction::asLinearVar(const VariableName & v)
{
  return LinearVariableName(v);
}

MooseFunctorName
SpeciesTransportAction::asConstFunctor(Real value)
{
  std::ostringstream oss;
  oss.setf(std::ios::scientific);
  oss << std::setprecision(16) << value;
  return MooseFunctorName(oss.str());
}

SpeciesTransportAction::SpeciesTransportAction(const InputParameters & parameters)
  : Action(parameters),

    _species(getParam<std::vector<VariableName>>("species")),
    _parents(getParam<std::vector<VariableName>>("parents")),
    _decay_constants(getParam<std::vector<Real>>("decay_constants")),
    _fission_yields(getParam<std::vector<Real>>("fission_yields")),
    _initial_conditions(getParam<std::vector<Real>>("initial_conditions")),


    _decay_chain_xml(getParam<FileName>("decay_chain_xml")),
    _xml_override_input(getParam<bool>("xml_override_input")),
    _xml_fission_yield_parent(getParam<VariableName>("xml_fission_yield_parent")),
    _xml_fission_yield_energy(getParam<Real>("xml_fission_yield_energy")),
    _xml_fission_yield_energy_tol(getParam<Real>("xml_fission_yield_energy_tol")),
    _xml_warn_missing_data(getParam<bool>("xml_warn_missing_data")),

    _fluid_blocks(getParam<std::vector<SubdomainName>>("fluid_blocks")),
    _fission_blocks(getParam<std::vector<SubdomainName>>("fission_blocks")),

    _add_advection(getParam<bool>("add_advection")),
    _add_diffusion(getParam<bool>("add_diffusion")),
    _diffusion_coeff(getParam<MooseFunctorName>("diffusion_coeff")),

    _add_fission_source(getParam<bool>("add_fission_source")),
    _fission_source_density(getParam<MooseFunctorName>("fission_source_density")),

    _add_parent_growth(getParam<bool>("add_parent_growth")),

    _variable_type(getParam<std::string>("variable_type")),
    _solver_sys(getParam<SolverSystemName>("solver_sys")),
    _solver_sys_suffix(getParam<std::string>("solver_sys_suffix")),

    _enable_offgas(getParam<bool>("enable_offgas")),
    _build_offgas_decay_chain(getParam<bool>("build_offgas_decay_chain")),
    _offgas_requested(getParam<std::vector<VariableName>>("offgas_species")),
    _offgas_blocks(getParam<std::vector<SubdomainName>>("offgas_blocks")),
    _offgas_transfer_blocks(getParam<std::vector<SubdomainName>>("offgas_transfer_blocks")),
    _offgas_suffix(getParam<std::string>("offgas_suffix")),
    _offgas_mtc(getParam<MooseFunctorName>("offgas_mass_transfer_coefficient")),

    _enable_precip(getParam<bool>("enable_precip")),
    _build_precip_decay_chain(getParam<bool>("build_precip_decay_chain")),
    _precip_requested(getParam<std::vector<VariableName>>("precip_species")),
    _precip_blocks(getParam<std::vector<SubdomainName>>("precip_blocks")),
    _precip_transfer_blocks(getParam<std::vector<SubdomainName>>("precip_transfer_blocks")),
    _precip_suffix(getParam<std::string>("precip_suffix")),
    _precip_mtc(getParam<MooseFunctorName>("precip_mass_transfer_coefficient")),

    _dirichlet_boundaries(getParam<std::vector<BoundaryName>>("dirichlet_boundaries")),
    _dirichlet_values(getParam<std::vector<Real>>("dirichlet_values")),
    _neumann_boundaries(getParam<std::vector<BoundaryName>>("neumann_boundaries")),
    _neumann_values(getParam<std::vector<Real>>("neumann_values")),

    _outflow_boundaries(getParam<std::vector<BoundaryName>>("outflow_boundaries")),
    _offgas_outflow_boundaries(getParam<std::vector<BoundaryName>>("offgas_outflow_boundaries")),
    _precip_outflow_boundaries(getParam<std::vector<BoundaryName>>("precip_outflow_boundaries")),
    _use_two_term_bc_expansion(getParam<bool>("use_two_term_bc_expansion")),
    _offgas_dirichlet_boundaries(getParam<std::vector<BoundaryName>>("offgas_dirichlet_boundaries")),
    _offgas_dirichlet_values(getParam<std::vector<Real>>("offgas_dirichlet_values")),
    _offgas_neumann_boundaries(getParam<std::vector<BoundaryName>>("offgas_neumann_boundaries")),
    _offgas_neumann_values(getParam<std::vector<Real>>("offgas_neumann_values")),

    _precip_dirichlet_boundaries(getParam<std::vector<BoundaryName>>("precip_dirichlet_boundaries")),
    _precip_dirichlet_values(getParam<std::vector<Real>>("precip_dirichlet_values")),
    _precip_neumann_boundaries(getParam<std::vector<BoundaryName>>("precip_neumann_boundaries")),
    _precip_neumann_values(getParam<std::vector<Real>>("precip_neumann_values")),

    _enable_stripping(getParam<bool>("enable_stripping")),
    _build_solid_decay_chain(getParam<bool>("build_solid_decay_chain")),
    _stripped_species(getParam<std::vector<VariableName>>("stripped_species")),
    _solid_blocks(getParam<std::vector<SubdomainName>>("solid_blocks")),
    _strip_blocks(getParam<std::vector<SubdomainName>>("strip_blocks")),
    _solid_suffix(getParam<std::string>("solid_suffix")),
    _solid_reference(getParam<VariableName>("solid_reference")),
    _mass_transfer_coefficient(getParam<MooseFunctorName>("mass_transfer_coefficient"))
{
  if (_species.empty())
    mooseError("SpeciesTransportAction: 'species' must be non-empty.");

  for (std::size_t i = 0; i < _species.size(); ++i)
  {
    if (_index.count(_species[i]))
      mooseError("SpeciesTransportAction: duplicate species name: ", _species[i]);
    _index[_species[i]] = i;

    std::string key = _species[i];
    MooseUtils::toLower(key);
    _index_lower[key] = i;
  }

  // Optionally populate parents/decay constants/fission yields from an OpenMC depletion chain XML.
  // This MUST happen before the validation checks below (e.g., add_fission_source requires yields).
  populateFromDecayChainXml();

  if (_fission_blocks.empty())
    _fission_blocks = _fluid_blocks;

  if (!_parents.empty() && _parents.size() != _species.size())
    mooseError("SpeciesTransportAction: 'parents' must be same length as 'species' when provided.");

  if (!_decay_constants.empty() && _decay_constants.size() != _species.size())
    mooseError("SpeciesTransportAction: 'decay_constants' must be same length as 'species' when provided.");

  if (!_fission_yields.empty() && _fission_yields.size() != _species.size())
    mooseError("SpeciesTransportAction: 'fission_yields' must be same length as 'species' when provided.");

  if (_add_diffusion && _diffusion_coeff == MooseFunctorName(""))
    mooseError("SpeciesTransportAction: add_diffusion=true requires 'diffusion_coeff'.");

  if (_add_fission_source)
  {
    if (_fission_source_density == MooseFunctorName(""))
      mooseError("SpeciesTransportAction: add_fission_source=true requires 'fission_source_density'.");
    if (_fission_yields.empty())
      mooseError("SpeciesTransportAction: add_fission_source=true requires 'fission_yields'.");
  }

  // Validate offgas/precip selections
  for (const auto & s : _offgas_requested)
    if (!_index.count(s))
      mooseError("SpeciesTransportAction: offgas_species contains '", s, "' which is not in 'species'.");

  for (const auto & s : _precip_requested)
    if (!_index.count(s))
      mooseError("SpeciesTransportAction: precip_species contains '", s, "' which is not in 'species'.");

  if (_enable_offgas)
  {
    if (_offgas_transfer_blocks.empty())
      _offgas_transfer_blocks = _fluid_blocks;
    if (_offgas_blocks.empty())
      _offgas_blocks = _offgas_transfer_blocks;

    if (_offgas_mtc == MooseFunctorName(""))
      mooseError("SpeciesTransportAction: enable_offgas=true requires 'offgas_mass_transfer_coefficient'.");

    _offgas_species = _build_offgas_decay_chain ? buildDecayChainClosure(_offgas_requested)
                                               : stableSubset(_offgas_requested);
  }

  if (_enable_precip)
  {
    if (_precip_transfer_blocks.empty())
      _precip_transfer_blocks = _fluid_blocks;
    if (_precip_blocks.empty())
      _precip_blocks = _precip_transfer_blocks;

    if (_precip_mtc == MooseFunctorName(""))
      mooseError("SpeciesTransportAction: enable_precip=true requires 'precip_mass_transfer_coefficient'.");

    _precip_species = _build_precip_decay_chain ? buildDecayChainClosure(_precip_requested)
                                               : stableSubset(_precip_requested);
  }

  // Legacy stripping checks + closure
  if (_enable_stripping)
  {
    if (_strip_blocks.empty())
      mooseError("SpeciesTransportAction: enable_stripping=true requires 'strip_blocks'.");
    if (_mass_transfer_coefficient == MooseFunctorName(""))
      mooseError("SpeciesTransportAction: enable_stripping=true requires 'mass_transfer_coefficient'.");

    if (_solid_blocks.empty())
      _solid_blocks = _strip_blocks;

    for (const auto & s : _stripped_species)
      if (!_index.count(s))
        mooseError("SpeciesTransportAction: stripped_species contains '", s, "' which is not in 'species'.");

    _solid_species = _build_solid_decay_chain ? buildDecayChainClosure(_stripped_species)
                                             : stableSubset(_stripped_species);
  }

  // BC sanity checks
  auto check_bc_values = [&](const char * what,
                             const std::vector<Real> & values,
                             std::size_t nvars)
  {
    if (values.empty())
      return;
    if (!(values.size() == 1 || values.size() == nvars))
      mooseError("SpeciesTransportAction: ", what, " must have size 1 or match number of variables (", nvars, ").");
  };

  if (!_dirichlet_boundaries.empty())
    check_bc_values("dirichlet_values", _dirichlet_values, _species.size());
  if (!_neumann_boundaries.empty())
    check_bc_values("neumann_values", _neumann_values, _species.size());

  if (_enable_offgas && !_offgas_species.empty())
  {
    if (!_offgas_dirichlet_boundaries.empty())
      check_bc_values("offgas_dirichlet_values", _offgas_dirichlet_values, _offgas_species.size());
    if (!_offgas_neumann_boundaries.empty())
      check_bc_values("offgas_neumann_values", _offgas_neumann_values, _offgas_species.size());
  }

  if (_enable_precip && !_precip_species.empty())
  {
    if (!_precip_dirichlet_boundaries.empty())
      check_bc_values("precip_dirichlet_values", _precip_dirichlet_values, _precip_species.size());
    if (!_precip_neumann_boundaries.empty())
      check_bc_values("precip_neumann_values", _precip_neumann_values, _precip_species.size());
  }

  // Prevent obvious name collisions between new phases and legacy solids
  auto collides = [&](const std::vector<VariableName> & bases,
                      const std::string & suffix_a,
                      const std::vector<VariableName> & bases_b,
                      const std::string & suffix_b) -> bool
  {
    std::set<std::string> set_a;
    for (const auto & b : bases)
      set_a.insert(std::string(b) + suffix_a);
    for (const auto & b : bases_b)
      if (set_a.count(std::string(b) + suffix_b))
        return true;
    return false;
  };

  if (_enable_stripping)
  {
    if (_enable_offgas && collides(_solid_species, _solid_suffix, _offgas_species, _offgas_suffix))
      mooseError("SpeciesTransportAction: variable name collision between legacy solids and offgas variables. "
                 "Use different suffixes or disable one feature.");
    if (_enable_precip && collides(_solid_species, _solid_suffix, _precip_species, _precip_suffix))
      mooseError("SpeciesTransportAction: variable name collision between legacy solids and precip variables. "
                 "Use different suffixes or disable one feature.");
  }
}

void
SpeciesTransportAction::act()
{
  _problem->needFV();
  if (_current_task == "add_variable")
    addVariables();
  else if (_current_task == "add_fv_ic")
    addInitialConditions();
  else if (_current_task == "add_linear_fv_kernel")
    addKernels();
  else if (_current_task == "add_bc")
    addBCs();

}

std::vector<VariableName>
SpeciesTransportAction::stableSubset(const std::vector<VariableName> & requested) const
{
  if (requested.empty())
    return {};

  std::set<VariableName> req(requested.begin(), requested.end());

  std::vector<VariableName> out;
  out.reserve(req.size());
  for (const auto & s : _species)
    if (req.count(s))
      out.push_back(s);

  return out;
}

std::vector<VariableName>
SpeciesTransportAction::buildDecayChainClosure(const std::vector<VariableName> & requested) const
{
  if (requested.empty())
    return {};

  std::set<VariableName> closure(requested.begin(), requested.end());

  if (!_parents.empty())
  {
    bool changed = true;
    while (changed)
    {
      changed = false;
      for (std::size_t i = 0; i < _species.size(); ++i)
      {
        const auto & child = _species[i];
        const auto & parent = _parents[i];
        if (isNoParent(parent))
          continue;

        if (closure.count(parent) && !closure.count(child))
        {
          closure.insert(child);
          changed = true;
        }
      }
    }
  }

  // Output in original species order
  std::vector<VariableName> out;
  out.reserve(closure.size());
  for (const auto & s : _species)
    if (closure.count(s))
      out.push_back(s);

  return out;
}

void
SpeciesTransportAction::addVariables()
{
  auto solverSysFor = [&](const VariableName & v) -> SolverSystemName
  {
    return (!_solver_sys.empty()) ? _solver_sys : SolverSystemName(v + _solver_sys_suffix);
  };

  std::set<std::string> created;

  auto add_var = [&](const VariableName & v,
                     const std::vector<SubdomainName> & blocks,
                     std::size_t ic_index,
                     bool require_ic) {
    if (created.count(v))
      mooseError("SpeciesTransportAction: variable name collision creating variable '", v, "'.");
    created.insert(v);

    InputParameters vparams = _factory.getValidParams(_variable_type);
    vparams.set<std::vector<SubdomainName>>("block") = blocks;

    const SolverSystemName sys = solverSysFor(v);
    if (vparams.isParamValid("solver_sys"))
      vparams.set<SolverSystemName>("solver_sys") = sys;

    _problem->addVariable(_variable_type, v, vparams);
  };

  std::size_t ic = 0;

  // Dissolved
  for (std::size_t i = 0; i < _species.size(); ++i, ++ic)
    add_var(_species[i], _fluid_blocks, ic, true);

  // Offgas variables (closure order)
  if (_enable_offgas)
    for (std::size_t j = 0; j < _offgas_species.size(); ++j, ++ic)
      add_var(phaseName(_offgas_species[j], _offgas_suffix), _offgas_blocks, ic, false);

  // Precip variables (closure order)
  if (_enable_precip)
    for (std::size_t j = 0; j < _precip_species.size(); ++j, ++ic)
      add_var(phaseName(_precip_species[j], _precip_suffix), _precip_blocks, ic, false);

  // Legacy solid variables (closure order)
  if (_enable_stripping)
    for (std::size_t j = 0; j < _solid_species.size(); ++j, ++ic)
      add_var(solidName(_solid_species[j]), _solid_blocks, ic, false);
}

void
SpeciesTransportAction::addKernels()
{
  const std::string prefix = objectPrefix();

  auto add_time = [&](const VariableName & v, const std::vector<SubdomainName> & blocks)
  {
    const std::string type = "LinearFVTimeDerivative";
    InputParameters p = _factory.getValidParams(type);
    p.set<LinearVariableName>("variable") = asLinearVar(v);
    p.set<std::vector<SubdomainName>>("block") = blocks;
    addLinearFVKernel(type, prefix + v + "_time", p);
  };

  auto add_adv = [&](const VariableName & v, const std::vector<SubdomainName> & blocks)
  {
    if (!_add_advection)
      return;
    const std::string type = "LinearFVScalarAdvection";
    InputParameters p = _factory.getValidParams(type);
    p.set<LinearVariableName>("variable") = asLinearVar(v);
    p.set<std::vector<SubdomainName>>("block") = blocks;
    addLinearFVKernel(type, prefix + v + "_advection", p);
  };

  auto add_diff = [&](const VariableName & v, const std::vector<SubdomainName> & blocks)
  {
    if (!_add_diffusion)
      return;
    const std::string type = "LinearFVDiffusion";
    InputParameters p = _factory.getValidParams(type);
    p.set<LinearVariableName>("variable") = asLinearVar(v);
    p.set<MooseFunctorName>("diffusion_coeff") = _diffusion_coeff;
    p.set<std::vector<SubdomainName>>("block") = blocks;
    addLinearFVKernel(type, prefix + v + "_diffusion", p);
  };

  auto add_decay = [&](const VariableName & v,
                       const VariableName & base,
                       const std::vector<SubdomainName> & blocks)
  {
    if (_decay_constants.empty())
      return;
    const Real lambda = _decay_constants[_index.at(base)];
    if (lambda == 0.0)
      return;

    const std::string type = "LinearFVReaction";
    InputParameters p = _factory.getValidParams(type);
    p.set<LinearVariableName>("variable") = asLinearVar(v);
    p.set<MooseFunctorName>("coeff") = asConstFunctor(lambda);
    p.set<std::vector<SubdomainName>>("block") = blocks;
    addLinearFVKernel(type, prefix + v + "_decay", p);
  };

  auto add_growth = [&](const VariableName & v,
                        const VariableName & parent_v,
                        Real lambda_parent,
                        const std::vector<SubdomainName> & blocks,
                        const std::string & tag)
  {
    const std::string type = "LinearFVSource";
    InputParameters p = _factory.getValidParams(type);
    p.set<LinearVariableName>("variable") = asLinearVar(v);
    p.set<MooseFunctorName>("source_density") = MooseFunctorName(parent_v);
    p.set<MooseFunctorName>("scaling_factor") = asConstFunctor(lambda_parent);
    p.set<std::vector<SubdomainName>>("block") = blocks;
    addLinearFVKernel(type, prefix + v + "_growth_from_" + parent_v + "_" + tag, p);
  };

  auto add_fission = [&](const VariableName & v, std::size_t i)
  {
    if (!_add_fission_source)
      return;

    const std::string type = "LinearFVSource";
    InputParameters p = _factory.getValidParams(type);
    p.set<LinearVariableName>("variable") = asLinearVar(v);
    p.set<MooseFunctorName>("source_density") = _fission_source_density;
    p.set<MooseFunctorName>("scaling_factor") = asConstFunctor(_fission_yields[i]);
    p.set<std::vector<SubdomainName>>("block") = _fission_blocks;
    addLinearFVKernel(type, prefix + v + "_src", p);
  };

  // -----------------------
  // Dissolved species kernels
  // -----------------------
  for (std::size_t i = 0; i < _species.size(); ++i)
  {
    const auto & s = _species[i];
    add_time(s, _fluid_blocks);
    add_adv(s, _fluid_blocks);
    add_diff(s, _fluid_blocks);
    add_fission(s, i);

    // Parent growth (dissolved)
    if (_add_parent_growth && !_parents.empty())
    {
      const auto & parent = _parents[i];
      if (!isNoParent(parent))
      {
        if (_decay_constants.empty())
          mooseError("SpeciesTransportAction: add_parent_growth=true requires decay_constants.");
        const Real lambda_parent = _decay_constants[_index.at(parent)];
        if (lambda_parent != 0.0)
          add_growth(s, parent, lambda_parent, _fluid_blocks, "fluid");
      }
    }

    add_decay(s, s, _fluid_blocks);
  }

  // -----------------------
  // Offgas kernels + transfer coupling
  // -----------------------
  if (_enable_offgas)
  {
    auto off = [&](const VariableName & base) { return phaseName(base, _offgas_suffix); };

    // Phase transport + decay/growth
    for (const auto & base : _offgas_species)
    {
      const auto v = off(base);
      add_time(v, _offgas_blocks);
      add_adv(v, _offgas_blocks);
      add_diff(v, _offgas_blocks);

      if (_add_parent_growth && !_parents.empty())
      {
        const std::size_t i = _index.at(base);
        const auto & parent = _parents[i];
        if (!isNoParent(parent))
        {
          if (std::find(_offgas_species.begin(), _offgas_species.end(), parent) != _offgas_species.end())
          {
            const Real lambda_parent = _decay_constants.empty() ? 0.0 : _decay_constants[_index.at(parent)];
            if (lambda_parent != 0.0)
              add_growth(v, off(parent), lambda_parent, _offgas_blocks, "offgas");
          }
        }
      }

      add_decay(v, base, _offgas_blocks);
    }

    // Transfer coupling only for requested species
    for (const auto & s : _offgas_requested)
    {
      const auto so = off(s);

      // Fluid-side coupling (sink if Cs > Cs_o)
      {
        const std::string type = "LinearFVVolumetricHeatTransfer";
        InputParameters p = _factory.getValidParams(type);
        p.set<LinearVariableName>("variable") = asLinearVar(s);
        p.set<VariableName>("T_fluid") = s;
        p.set<VariableName>("T_solid") = so;
        p.set<MooseFunctorName>("h_solid_fluid") = _offgas_mtc;
        p.set<bool>("is_solid") = false;
        p.set<std::vector<SubdomainName>>("block") = _offgas_transfer_blocks;
        addLinearFVKernel(type, prefix + s + "_to_" + so + "_offgas", p);
      }

      // Offgas-side coupling (source)
      {
        const std::string type = "LinearFVVolumetricHeatTransfer";
        InputParameters p = _factory.getValidParams(type);
        p.set<LinearVariableName>("variable") = asLinearVar(so);
        p.set<VariableName>("T_fluid") = s;
        p.set<VariableName>("T_solid") = so;
        p.set<MooseFunctorName>("h_solid_fluid") = _offgas_mtc;
        p.set<bool>("is_solid") = true;
        p.set<std::vector<SubdomainName>>("block") = _offgas_transfer_blocks;
        addLinearFVKernel(type, prefix + so + "_from_" + s + "_offgas", p);
      }
    }
  }

  // -----------------------
  // Precip kernels + transfer coupling
  // -----------------------
  if (_enable_precip)
  {
    auto pr = [&](const VariableName & base) { return phaseName(base, _precip_suffix); };

    for (const auto & base : _precip_species)
    {
      const auto v = pr(base);
      add_time(v, _precip_blocks);
      add_adv(v, _precip_blocks);
      add_diff(v, _precip_blocks);

      if (_add_parent_growth && !_parents.empty())
      {
        const std::size_t i = _index.at(base);
        const auto & parent = _parents[i];
        if (!isNoParent(parent))
        {
          if (std::find(_precip_species.begin(), _precip_species.end(), parent) != _precip_species.end())
          {
            const Real lambda_parent = _decay_constants.empty() ? 0.0 : _decay_constants[_index.at(parent)];
            if (lambda_parent != 0.0)
              add_growth(v, pr(parent), lambda_parent, _precip_blocks, "precip");
          }
        }
      }

      add_decay(v, base, _precip_blocks);
    }

    for (const auto & s : _precip_requested)
    {
      const auto sp = pr(s);

      // Fluid-side coupling
      {
        const std::string type = "LinearFVVolumetricHeatTransfer";
        InputParameters p = _factory.getValidParams(type);
        p.set<LinearVariableName>("variable") = asLinearVar(s);
        p.set<VariableName>("T_fluid") = s;
        p.set<VariableName>("T_solid") = sp;
        p.set<MooseFunctorName>("h_solid_fluid") = _precip_mtc;
        p.set<bool>("is_solid") = false;
        p.set<std::vector<SubdomainName>>("block") = _precip_transfer_blocks;
        addLinearFVKernel(type, prefix + s + "_to_" + sp + "_precip", p);
      }

      // Precip-side coupling
      {
        const std::string type = "LinearFVVolumetricHeatTransfer";
        InputParameters p = _factory.getValidParams(type);
        p.set<LinearVariableName>("variable") = asLinearVar(sp);
        p.set<VariableName>("T_fluid") = s;
        p.set<VariableName>("T_solid") = sp;
        p.set<MooseFunctorName>("h_solid_fluid") = _precip_mtc;
        p.set<bool>("is_solid") = true;
        p.set<std::vector<SubdomainName>>("block") = _precip_transfer_blocks;
        addLinearFVKernel(type, prefix + sp + "_from_" + s + "_precip", p);
      }
    }
  }

  // -----------------------
  // Legacy stripping + solid chain (preserved)
  // -----------------------
  if (_enable_stripping)
  {
    for (const auto & s : _stripped_species)
    {
      const auto so = solidName(s);

      // Fluid-side legacy stripping (uses reference variable)
      {
        const std::string type = "LinearFVVolumetricHeatTransfer";
        InputParameters p = _factory.getValidParams(type);
        p.set<LinearVariableName>("variable") = asLinearVar(s);
        p.set<VariableName>("T_fluid") = s;
        p.set<VariableName>("T_solid") = _solid_reference;
        p.set<MooseFunctorName>("h_solid_fluid") = _mass_transfer_coefficient;
        p.set<bool>("is_solid") = false;
        p.set<std::vector<SubdomainName>>("block") = _strip_blocks;
        addLinearFVKernel(type, prefix + s + "_strip", p);
      }

      // Solid-side legacy stripping
      {
        const std::string type = "LinearFVVolumetricHeatTransfer";
        InputParameters p = _factory.getValidParams(type);
        p.set<LinearVariableName>("variable") = asLinearVar(so);
        p.set<VariableName>("T_fluid") = s;
        p.set<VariableName>("T_solid") = _solid_reference;
        p.set<MooseFunctorName>("h_solid_fluid") = _mass_transfer_coefficient;
        p.set<bool>("is_solid") = true;
        p.set<std::vector<SubdomainName>>("block") = _strip_blocks;
        addLinearFVKernel(type, prefix + so + "_strip", p);
      }
    }

    // Solid species time + optional growth/decay
    for (const auto & s : _solid_species)
    {
      const auto so = solidName(s);

      add_time(so, _solid_blocks);
      add_adv(so, _solid_blocks);
      add_diff(so, _solid_blocks);

      if (_build_solid_decay_chain && _add_parent_growth && !_parents.empty())
      {
        const std::size_t i = _index.at(s);
        const auto & parent = _parents[i];

        if (!isNoParent(parent) &&
            std::find(_solid_species.begin(), _solid_species.end(), parent) != _solid_species.end())
        {
          if (_decay_constants.empty())
            mooseError("SpeciesTransportAction: solid parent growth requires decay_constants.");

          const Real lambda_parent = _decay_constants[_index.at(parent)];
          if (lambda_parent != 0.0)
            add_growth(so, solidName(parent), lambda_parent, _solid_blocks, "solid");
        }
      }

      add_decay(so, s, _solid_blocks);
    }
  }
}

void
SpeciesTransportAction::addBCs()
{
  const std::string prefix = objectPrefix();

  auto overlap = [](const std::vector<BoundaryName> & a, const std::vector<BoundaryName> & b) -> bool
  {
    if (a.empty() || b.empty())
      return false;

    std::set<BoundaryName> sa(a.begin(), a.end());
    for (const auto & x : b)
      if (sa.count(x))
        return true;

    return false;
  };

  auto check_group = [&](const std::string & label,
                         const std::vector<BoundaryName> & dir,
                         const std::vector<BoundaryName> & neu,
                         const std::vector<BoundaryName> & out)
  {
    if (overlap(dir, neu) || overlap(dir, out) || overlap(neu, out))
      mooseError("SpeciesTransportAction: overlapping boundary sets for ", label,
                 ". A boundary may only appear in one of the dirichlet/neumann/outflow sets.");
  };

  auto value_for = [](const std::vector<Real> & vals, std::size_t i) -> Real
  {
    if (vals.empty())
      return 0.0;
    return (vals.size() == 1) ? vals[0] : vals[i];
  };

  auto add_dirichlet = [&](const VariableName & vname,
                           const LinearVariableName & v,
                           const std::vector<BoundaryName> & bnds,
                           const MooseFunctorName & functor,
                           const std::string & tag)
  {
    const std::string type = "LinearFVAdvectionDiffusionFunctorDirichletBC";
    InputParameters p = _factory.getValidParams(type);
    p.set<std::vector<BoundaryName>>("boundary") = bnds;
    p.set<LinearVariableName>("variable") = v;
    p.set<MooseFunctorName>("functor") = functor;
    addLinearFVBC(type, prefix + vname + "_" + tag + "_dirichlet", p);
  };

  auto add_neumann = [&](const VariableName & vname,
                         const LinearVariableName & v,
                         const std::vector<BoundaryName> & bnds,
                         const MooseFunctorName & flux_functor,
                         const std::string & tag)
  {
    const std::string type = "LinearFVAdvectionDiffusionFunctorNeumannBC";
    InputParameters p = _factory.getValidParams(type);
    p.set<std::vector<BoundaryName>>("boundary") = bnds;
    p.set<LinearVariableName>("variable") = v;
    p.set<MooseFunctorName>("functor") = flux_functor;
    p.set<MooseFunctorName>("diffusion_coeff") = _diffusion_coeff;
    addLinearFVBC(type, prefix + vname + "_" + tag + "_neumann", p);
  };

  auto add_outflow = [&](const VariableName & vname,
                         const LinearVariableName & v,
                         const std::vector<BoundaryName> & bnds,
                         const std::string & tag)
  {
    const std::string type = "LinearFVAdvectionDiffusionOutflowBC";
    InputParameters p = _factory.getValidParams(type);
    p.set<std::vector<BoundaryName>>("boundary") = bnds;
    p.set<LinearVariableName>("variable") = v;
    p.set<bool>("use_two_term_expansion") = _use_two_term_bc_expansion;
    addLinearFVBC(type, prefix + vname + "_" + tag + "_outflow", p);
  };

  // Dissolved species
  check_group("dissolved species", _dirichlet_boundaries, _neumann_boundaries, _outflow_boundaries);

  for (std::size_t i = 0; i < _species.size(); ++i)
  {
    const auto & vname = _species[i];
    const auto v = asLinearVar(vname);
    if (!_dirichlet_boundaries.empty())
      add_dirichlet(vname, v, _dirichlet_boundaries, asConstFunctor(value_for(_dirichlet_values, i)), "fluid");
    if (!_neumann_boundaries.empty())
      add_neumann(vname, v, _neumann_boundaries, asConstFunctor(value_for(_neumann_values, i)), "fluid");
    if (!_outflow_boundaries.empty())
      add_outflow(vname, v, _outflow_boundaries, "fluid");
  }

  // Offgas variables
  if (_enable_offgas && !_offgas_species.empty())
  {
    check_group("offgas variables",
                _offgas_dirichlet_boundaries,
                _offgas_neumann_boundaries,
                _offgas_outflow_boundaries);

    for (std::size_t i = 0; i < _offgas_species.size(); ++i)
    {
      const VariableName vname = phaseName(_offgas_species[i], _offgas_suffix);
      const auto v = asLinearVar(vname);
      if (!_offgas_dirichlet_boundaries.empty())
        add_dirichlet(vname,
                      v,
                      _offgas_dirichlet_boundaries,
                      asConstFunctor(value_for(_offgas_dirichlet_values, i)),
                      "offgas");
      if (!_offgas_neumann_boundaries.empty())
        add_neumann(vname,
                    v,
                    _offgas_neumann_boundaries,
                    asConstFunctor(value_for(_offgas_neumann_values, i)),
                    "offgas");
      if (!_offgas_outflow_boundaries.empty())
        add_outflow(vname, v, _offgas_outflow_boundaries, "offgas");
    }
  }

  // Precip variables
  if (_enable_precip && !_precip_species.empty())
  {
    check_group("precip variables",
                _precip_dirichlet_boundaries,
                _precip_neumann_boundaries,
                _precip_outflow_boundaries);

    for (std::size_t i = 0; i < _precip_species.size(); ++i)
    {
      const VariableName vname = phaseName(_precip_species[i], _precip_suffix);
      const auto v = asLinearVar(vname);
      if (!_precip_dirichlet_boundaries.empty())
        add_dirichlet(vname,
                      v,
                      _precip_dirichlet_boundaries,
                      asConstFunctor(value_for(_precip_dirichlet_values, i)),
                      "precip");
      if (!_precip_neumann_boundaries.empty())
        add_neumann(vname,
                    v,
                    _precip_neumann_boundaries,
                    asConstFunctor(value_for(_precip_neumann_values, i)),
                    "precip");
      if (!_precip_outflow_boundaries.empty())
        add_outflow(vname, v, _precip_outflow_boundaries, "precip");
    }
  }
}

void
SpeciesTransportAction::addInitialConditions()
{
  // Nothing to do
  if (_initial_conditions.empty())
    return;

  // If any ICs are provided, we at least require ICs for the dissolved (fluid) species
  if (_initial_conditions.size() < _species.size())
    mooseError("SpeciesTransportAction: 'initial_conditions' must provide at least ",
               _species.size(),
               " value(s) for the fluid species (same order as 'species').");

  const std::string prefix = objectPrefix();
  std::set<std::string> created_ic_names;

  // Add an FVConstantIC for an *existing* FV variable
  auto add_fv_constant_ic = [&](const VariableName & v,
                               const std::vector<SubdomainName> & blocks,
                               const Real value)
  {
    // Ensure the variable exists and is FV (matches framework behavior)
    const auto & var = _problem->getVariable(/*tid=*/0, v);
    if (!var.isFV())
      mooseError("SpeciesTransportAction: variable '", v,
                 "' is not an FV variable; cannot add an FVInitialCondition.");

    const std::string ic_name = prefix + std::string(v) + "_ic";
    if (created_ic_names.count(ic_name))
      mooseError("SpeciesTransportAction: FV IC name collision for '", ic_name, "'.");
    created_ic_names.insert(ic_name);

    const std::string ic_type = "FVConstantIC";
    InputParameters ic_params = _factory.getValidParams(ic_type);

    ic_params.set<VariableName>("variable") = v;
    ic_params.set<Real>("value") = value;

    // Restrict to blocks if supported by this IC type
    if (ic_params.isParamValid("block"))
      ic_params.set<std::vector<SubdomainName>>("block") = blocks;

    _problem->addFVInitialCondition(ic_type, ic_name, ic_params);
  };

  // Fluid species IC
  for (std::size_t i = 0; i < _species.size(); ++i)
    add_fv_constant_ic(_species[i], _fluid_blocks, _initial_conditions[i]);

  // Solid ICs
  if (_enable_stripping)
  {
    const std::size_t offset = _species.size();

    for (std::size_t j = 0; j < _solid_species.size(); ++j)
    {
      const std::size_t idx = offset + j;
      if (_initial_conditions.size() <= idx)
        break; // solids ICs are optional

      add_fv_constant_ic(solidName(_solid_species[j]), _solid_blocks, _initial_conditions[idx]);
    }
  }
}


std::string
SpeciesTransportAction::objectPrefix() const
{
  std::string p = name();
  for (auto & c : p)
    if (!std::isalnum(static_cast<unsigned char>(c)))
      c = '_';
  if (!p.empty() && p.back() != '_')
    p += "_";
  return p;
}

bool
SpeciesTransportAction::isNoParent(const VariableName & name)
{
  if (name.empty())
    return true;

  std::string s = name;
  MooseUtils::toLower(s);

  return (s == "none" || s == "null" || s == "0");
}


std::string
SpeciesTransportAction::normalizeName(std::string s)
{
  // Manual trim (avoid relying on optional helpers)
  while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front())))
    s.erase(s.begin());
  while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back())))
    s.pop_back();
  MooseUtils::toLower(s);
  return s;
}

namespace
{
bool
extractAttribute(const std::string & tag, const std::string & key, std::string & value)
{
  const std::string pat = key + "=\"";
  const auto p = tag.find(pat);
  if (p == std::string::npos)
    return false;

  const auto begin = p + pat.size();
  const auto end = tag.find('"', begin);
  if (end == std::string::npos)
    return false;

  value = tag.substr(begin, end - begin);
  return true;
}

bool
extractAttributeReal(const std::string & tag, const std::string & key, double & value)
{
  std::string s;
  if (!extractAttribute(tag, key, s))
    return false;

  try
  {
    value = std::stod(s);
  }
  catch (...)
  {
    return false;
  }
  return true;
}

std::vector<std::string>
splitTokens(const std::string & s)
{
  std::istringstream iss(s);
  std::vector<std::string> out;
  std::string tok;
  while (iss >> tok)
    out.push_back(tok);
  return out;
}

std::vector<double>
splitReals(const std::string & s)
{
  std::istringstream iss(s);
  std::vector<double> out;
  double v;
  while (iss >> v)
    out.push_back(v);
  return out;
}

bool
getTagContent(const std::string & text,
              const std::string & tag,
              std::string & content,
              std::size_t start_pos = 0)
{
  const std::string open = "<" + tag + ">";
  const std::string close = "</" + tag + ">";
  const auto a = text.find(open, start_pos);
  if (a == std::string::npos)
    return false;
  const auto b = text.find(close, a + open.size());
  if (b == std::string::npos)
    return false;

  content = text.substr(a + open.size(), b - (a + open.size()));
  return true;
}
} // namespace

void
SpeciesTransportAction::populateFromDecayChainXml()
{
  if (_decay_chain_xml.empty())
    return;

  const bool fill_parents = _xml_override_input || _parents.empty();
  const bool fill_decay = _xml_override_input || _decay_constants.empty();
  const bool fill_yields = _xml_override_input || _fission_yields.empty();

  // Nothing to do
  if (!fill_parents && !fill_decay && !fill_yields)
    return;

  if (fill_parents)
    _parents.assign(_species.size(), VariableName("none"));
  if (fill_decay)
    _decay_constants.assign(_species.size(), 0.0);
  if (fill_yields)
    _fission_yields.assign(_species.size(), 0.0);

  std::ifstream in(_decay_chain_xml.c_str(), std::ios::in);
  if (!in)
    mooseError("SpeciesTransportAction: failed to open decay_chain_xml file: ", _decay_chain_xml);

  std::ostringstream buffer;
  buffer << in.rdbuf();
  const std::string xml = buffer.str();

  const double ln2 = std::log(2.0);

  std::vector<bool> found_nuclide(_species.size(), false);
  std::vector<bool> found_parent(_species.size(), false);
  std::vector<bool> found_yield(_species.size(), false);

  // Track best in-list parent for each child (by branching ratio)
  std::vector<double> best_branch(_species.size(), -1.0);
  std::vector<VariableName> best_parent(_species.size(), VariableName("none"));

  const std::string fy_parent_norm = normalizeName(_xml_fission_yield_parent);
  bool yields_loaded = false;

  std::size_t pos = 0;
  while (true)
  {
    pos = xml.find("<nuclide", pos);
    if (pos == std::string::npos)
      break;

    const auto header_end = xml.find('>', pos);
    if (header_end == std::string::npos)
      break;

    const std::string header = xml.substr(pos, header_end - pos + 1);

    std::string nuc_name_raw;
    if (!extractAttribute(header, "name", nuc_name_raw))
    {
      pos = header_end + 1;
      continue;
    }

    const std::string nuc_name_norm = normalizeName(nuc_name_raw);

    const auto close = xml.find("</nuclide>", header_end);
    if (close == std::string::npos)
      break;

    const std::string body = xml.substr(header_end + 1, close - (header_end + 1));

    // ---- decay constant (lambda = ln2 / half_life) ----
    if (fill_decay)
    {
      const auto it = _index_lower.find(nuc_name_norm);
      if (it != _index_lower.end())
      {
        found_nuclide[it->second] = true;
        double hl = 0.0;
        if (extractAttributeReal(header, "half_life", hl) && hl > 0.0 && std::isfinite(hl))
          _decay_constants[it->second] = ln2 / hl;
        else
          _decay_constants[it->second] = 0.0;
      }
    }

    // ---- decay parent mapping (choose the in-list parent with the largest branching ratio) ----
    if (fill_parents)
    {
      const auto it_parent = _index_lower.find(nuc_name_norm);
      const bool parent_in_list = (it_parent != _index_lower.end());
      const VariableName parent_name_in_species = parent_in_list ? _species[it_parent->second] : VariableName("none");

      std::size_t dpos = 0;
      while (true)
      {
        dpos = body.find("<decay", dpos);
        if (dpos == std::string::npos)
          break;

        const auto dend = body.find("/>", dpos);
        if (dend == std::string::npos)
          break;

        const std::string dtag = body.substr(dpos, dend - dpos + 2);

        std::string target_raw;
        if (extractAttribute(dtag, "target", target_raw))
        {
          const std::string target_norm = normalizeName(target_raw);
          const auto it_child = _index_lower.find(target_norm);
          if (it_child != _index_lower.end() && parent_in_list)
          {
            double br = 0.0;
            (void)extractAttributeReal(dtag, "branching_ratio", br);

            const std::size_t child_i = it_child->second;
            if (br > best_branch[child_i])
            {
              best_branch[child_i] = br;
              best_parent[child_i] = parent_name_in_species;
            }
          }
        }

        dpos = dend + 2;
      }
    }

    // ---- fission yields ----
    if (fill_yields && !yields_loaded && nuc_name_norm == fy_parent_norm)
    {
      // Find the first non-self-closing neutron_fission_yields block
      const auto ny_open = body.find("<neutron_fission_yields");
      if (ny_open != std::string::npos)
      {
        const auto ny_tag_end = body.find('>', ny_open);
        if (ny_tag_end != std::string::npos)
        {
          // Self-closing (reference only) -> cannot extract yields here
          if (!(ny_tag_end > 0 && body[ny_tag_end - 1] == '/'))
          {
            const auto ny_close = body.find("</neutron_fission_yields>", ny_tag_end);
            if (ny_close != std::string::npos)
            {
              const std::string ny_body = body.substr(ny_tag_end + 1, ny_close - (ny_tag_end + 1));

              // Determine requested/selected energy
              std::string energies_text;
              std::vector<double> energies;
              if (getTagContent(ny_body, "energies", energies_text))
                energies = splitReals(energies_text);

              double selected_energy = 0.0;
              if (!energies.empty())
              {
                if (_xml_fission_yield_energy < 0.0)
                  selected_energy = energies.front();
                else
                {
                  selected_energy = energies.front();
                  double best = std::abs(selected_energy - _xml_fission_yield_energy);
                  for (const auto e : energies)
                  {
                    const double d = std::abs(e - _xml_fission_yield_energy);
                    if (d < best)
                    {
                      best = d;
                      selected_energy = e;
                    }
                  }
                }
              }
              else
              {
                // No energies tag; fall back to user request, or 0
                selected_energy = (_xml_fission_yield_energy >= 0.0) ? _xml_fission_yield_energy : 0.0;
              }

              // Locate the best matching <fission_yields energy="..."> block
              std::size_t fy_pos = 0;
              std::string best_fy_block;
              double best_energy = 0.0;
              double best_diff = std::numeric_limits<double>::max();

              while (true)
              {
                fy_pos = ny_body.find("<fission_yields", fy_pos);
                if (fy_pos == std::string::npos)
                  break;

                const auto fy_head_end = ny_body.find('>', fy_pos);
                if (fy_head_end == std::string::npos)
                  break;

                const std::string fy_head = ny_body.substr(fy_pos, fy_head_end - fy_pos + 1);
                double e = 0.0;
                if (!extractAttributeReal(fy_head, "energy", e))
                {
                  fy_pos = fy_head_end + 1;
                  continue;
                }

                const auto fy_close = ny_body.find("</fission_yields>", fy_head_end);
                if (fy_close == std::string::npos)
                  break;

                const std::string fy_block = ny_body.substr(fy_head_end + 1, fy_close - (fy_head_end + 1));

                const double diff = std::abs(e - selected_energy);
                if (diff < best_diff)
                {
                  best_diff = diff;
                  best_energy = e;
                  best_fy_block = fy_block;
                }

                fy_pos = fy_close + std::string("</fission_yields>").size();
              }

              if (!best_fy_block.empty())
              {
                // Optional warning about energy mismatch
                if (_xml_warn_missing_data && _xml_fission_yield_energy >= 0.0 && _xml_fission_yield_energy != 0.0)
                {
                  const double rel = std::abs(best_energy - _xml_fission_yield_energy) / std::abs(_xml_fission_yield_energy);
                  if (rel > _xml_fission_yield_energy_tol)
                    mooseWarning("SpeciesTransportAction: fission yield energy requested=",
                                 _xml_fission_yield_energy,
                                 " eV, selected=",
                                 best_energy,
                                 " eV (rel diff=",
                                 rel,
                                 ").");
                }

                std::string products_text, data_text;
                if (getTagContent(best_fy_block, "products", products_text) &&
                    getTagContent(best_fy_block, "data", data_text))
                {
                  const auto products = splitTokens(products_text);
                  const auto data = splitReals(data_text);

                  if (products.size() != data.size())
                    mooseWarning("SpeciesTransportAction: fission yield products/data size mismatch for parent '",
                                 _xml_fission_yield_parent,
                                 "' (products=",
                                 products.size(),
                                 ", data=",
                                 data.size(),
                                 ").");

                  const std::size_t n = std::min(products.size(), data.size());
                  for (std::size_t k = 0; k < n; ++k)
                  {
                    const std::string prod_norm = normalizeName(products[k]);
                    const auto it = _index_lower.find(prod_norm);
                    if (it != _index_lower.end())
                    {
                      _fission_yields[it->second] = data[k];
                      found_yield[it->second] = true;
                    }
                  }

                  yields_loaded = true;
                }
              }
            }
          }
        }
      }
    }

    pos = close + std::string("</nuclide>").size();
  }

  // Apply best parents
  if (fill_parents)
  {
    for (std::size_t i = 0; i < _species.size(); ++i)
    {
      if (best_branch[i] >= 0.0 && !isNoParent(best_parent[i]) && best_parent[i] != _species[i])
      {
        _parents[i] = best_parent[i];
        found_parent[i] = true;
      }
      else
        _parents[i] = VariableName("none");
    }
  }

  // Warnings for missing data (informational; defaults are safe)
  if (_xml_warn_missing_data)
  {
    if (fill_decay)
    {
      std::vector<VariableName> missing;
      for (std::size_t i = 0; i < _species.size(); ++i)
        if (!found_nuclide[i])
          missing.push_back(_species[i]);
      if (!missing.empty())
        mooseWarning("SpeciesTransportAction: decay_chain_xml missing ", missing.size(),
                     " requested nuclide(s); decay_constants defaulted to 0 for those.");
    }

    if (fill_parents)
    {
      std::vector<VariableName> no_parent;
      for (std::size_t i = 0; i < _species.size(); ++i)
        if (!found_parent[i] && !isNoParent(_parents[i]))
          no_parent.push_back(_species[i]); // unlikely
      (void)no_parent;

      // Not warning for missing parents by default; it's common and not necessarily an error.
    }

    if (fill_yields)
    {
      std::vector<VariableName> missing_y;
      for (std::size_t i = 0; i < _species.size(); ++i)
        if (!found_yield[i])
          missing_y.push_back(_species[i]);

      if (!missing_y.empty())
        mooseWarning("SpeciesTransportAction: no fission yield entry for ", missing_y.size(),
                     " requested nuclide(s) in parent '",
                     _xml_fission_yield_parent,
                     "' table; fission_yields defaulted to 0 for those.");
    }
  }
}



VariableName
SpeciesTransportAction::phaseName(const VariableName & base, const std::string & suffix) const
{
  return base + suffix;
}

VariableName
SpeciesTransportAction::solidName(const VariableName & base) const
{
  return base + _solid_suffix;
}

void
SpeciesTransportAction::addLinearFVKernel(const std::string & type,
                                         const std::string & name,
                                         InputParameters & params) const
{
  _problem->addLinearFVKernel(type, name, params);
}

void
SpeciesTransportAction::addLinearFVBC(const std::string & type,
                               const std::string & name,
                               InputParameters & params) const
{
  _problem->addLinearFVBC(type, name, params);
}
