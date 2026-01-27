//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "LinearFVCoupledMassHeatTransferBC.h"

registerMooseObject("goatApp", LinearFVCoupledMassHeatTransferBC);

InputParameters
LinearFVCoupledMassHeatTransferBC::validParams()
{
  InputParameters params = LinearFVAdvectionDiffusionBC::validParams();

  params.addRequiredParam<MooseFunctorName>("c_fluid", "Liquid concentration variable [mol/m^3]");
  params.addRequiredParam<MooseFunctorName>("c_solid", "Solid/wall variable");
  params.addParam<MooseFunctorName>("c_eq", 0.0, "Equilibrium liquid concentration at eta=0 [mol/m^3]");

  // Problem formulation
  MooseEnum formulation("computed_current provided_current", "computed_current");
  params.addParam<MooseEnum>("formulation",
                             formulation,
                             "Interface Formulation: 'computed_current' or 'provided_current'");

  // Electrochemistry (default: symmetric transfer, no driving)
  params.addParam<Real>("alpha_anode", 0.5, "Anodic transfer coefficient [-]");
  params.addParam<Real>("alpha_cathode", 0.5, "Cathodic transfer coefficient [-]");
  params.addParam<MooseFunctorName>("E_reaction", 0.0, "Reaction potential E_eq [V]");
  params.addParam<MooseFunctorName>("phi", 0.0, "Background electric potential phi [V]");
  params.addParam<Real>("n", 1.0, "Electrons transferred n [-]");
  params.addParam<MooseFunctorName>("T", 300.0, "Temperature [K]");
  params.addParam<Real>("i0", 0.0, "Exchange current density i0 [A/m^2]");

  MooseEnum mass_transfer_treatment("constant correlation resolved", "constant");
  params.addParam<MooseEnum>("mass_transfer_treatment",
                             mass_transfer_treatment,
                             "Mass-transfer model: 'constant', 'correlation', or 'resolved'");

  // Film models
  params.addParam<MooseFunctorName>("km", "Direct mass-transfer coefficient k_m [m/s]");
  params.addParam<MooseFunctorName>("Re", "Reynolds number [-]");
  params.addParam<MooseFunctorName>("Sc", "Schmidt number [-]");
  params.addParam<MooseFunctorName>("D", "Molecular diffusivity [m^2/s]");
  params.addParam<MooseFunctorName>("dh", "Hydraulic diameter [m]");
  params.addParam<MooseFunctorName>("k", "Turbulent kinetic energy k [m^2/s^2]");
  params.addParam<MooseFunctorName>("vel_bulk", "Bulk velocity [m/s]");

  // Provided current
  params.addParam<MooseFunctorName>("j_current", "Interface masss current [mol/(m2.s)]");

  /// Model for computing surface concentrations
  MooseEnum surface_interp_method("linear corrected", "linear");
  params.addParam<MooseEnum>("surface_interp_method", surface_interp_method, "Method utilized to interpolate to the interface.");
  params.addParam<MooseFunctorName>("D_solid", "Molecular diffusivity in the solid [m^2/s]");
  params.addParam<MooseFunctorName>("c_solid_init", "Intiial concentration of element in the allow [mol/m^3]");

  params.addClassDescription(
      "Robin mass-transfer BC with electrochemical correction (plating/corrosion).");
  return params;
}

LinearFVCoupledMassHeatTransferBC::LinearFVCoupledMassHeatTransferBC(
    const InputParameters & parameters)
  : LinearFVAdvectionDiffusionBC(parameters),
    _c_fluid(getFunctor<Real>("c_fluid")),
    _c_solid(getFunctor<Real>("c_solid")),
    _c_eq(getFunctor<Real>("c_eq")),
    _var_is_fluid("wraps_" + _var.name() == _c_fluid.functorName() ||
                  "wraps_" + _var.name() + "_raw_value" == _c_fluid.functorName()),
    _formulation(getParam<MooseEnum>("formulation")),
    _alpha_anode(getParam<Real>("alpha_anode")),
    _alpha_cathode(getParam<Real>("alpha_cathode")),
    _reaction_potential(getFunctor<Real>("E_reaction")),
    _phi(getFunctor<Real>("phi")),
    _n(getParam<Real>("n")),
    _T(getFunctor<Real>("T")),
    _i0(getParam<Real>("i0")),
    _mass_transfer_treatment(getParam<MooseEnum>("mass_transfer_treatment")),
    _km(parameters.isParamValid("km") ? &(getFunctor<Real>("km")) : nullptr),
    _Re(parameters.isParamValid("Re") ? &(getFunctor<Real>("Re")) : nullptr),
    _Sc(parameters.isParamValid("Sc") ? &(getFunctor<Real>("Sc")) : nullptr),
    _D(parameters.isParamValid("D") ? &(getFunctor<Real>("D")) : nullptr),
    _dh(parameters.isParamValid("dh") ? &(getFunctor<Real>("dh")) : nullptr),
    _k(parameters.isParamValid("k") ? &(getFunctor<Real>("k")) : nullptr),
    _u_bulk(parameters.isParamValid("vel_bulk") ? &(getFunctor<Real>("vel_bulk")) : nullptr),
    _j_current(parameters.isParamValid("j_current") ? &(getFunctor<Real>("j_current")) : nullptr),
    _surface_interp_method(getParam<MooseEnum>("surface_interp_method")),
    _D_solid(parameters.isParamValid("D_solid") ? &(getFunctor<Real>("D_solid")) : nullptr),
    _c_solid_init(parameters.isParamValid("c_solid_init") ? &(getFunctor<Real>("c_solid_init")) : nullptr)
{
  // Parameter checks for k_m models
  if (_formulation == "computed_current")
  {
    if (_mass_transfer_treatment == "constant" && !_km)
      paramError("km", "Provide 'km' for constant mass-transfer treatment.");
    else if (_mass_transfer_treatment == "correlation")
    {
      if (!_Re)
        paramError("Re", "Provide 'Re' for correlation treatment.");
      if (!_Sc)
        paramError("Sc", "Provide 'Sc' for correlation treatment.");
      if (!_D)
        paramError("D", "Provide 'D' for correlation treatment.");
      if (!_dh)
        paramError("dh", "Provide 'dh' for correlation treatment.");
    }
    else if (_mass_transfer_treatment == "resolved")
    {
      if (!_k)
        paramError("k", "Provide 'k' for resolved treatment.");
      if (!_u_bulk)
        paramError("vel_bulk", "Provide 'vel_bulk' for resolved treatment.");
      if (!_Re)
        paramError("Re", "Provide 'Re' for resolved treatment.");
      if (!_Sc)
        paramError("Sc", "Provide 'Sc' for resolved treatment.");
      if (!_D)
        paramError("D", "Provide 'D' for resolved treatment.");
      if (!_dh)
        paramError("dh", "Provide 'dh' for resolved treatment.");
    }
  }
  else // _formulation == "provided_current"
  {
    if (!_j_current)
      paramError("j_current", "Provide 'j_current' for provided current model.");
  }

  if (_surface_interp_method == "corrected")
  {
    if (!_D_solid)
      paramError("D_solid", "Solid molecular diffusivity needs to be provided when 'surface_interp_method = corrected'");
    if (!_c_solid_init)
      paramError("c_solid_init", "Initial solid concentration needs to be provided when 'surface_interp_method = corrected'");
  }

}

Real
LinearFVCoupledMassHeatTransferBC::computeBoundaryValue() const
{
  const auto elem_info = (_current_face_type == FaceInfo::VarFaceNeighbors::ELEM)
                             ? _current_face_info->elemInfo()
                             : _current_face_info->neighborInfo();
  return _var.getElemValue(*elem_info, determineState());
}

Real
LinearFVCoupledMassHeatTransferBC::computeCorrectedEquilibriumConcentration() const
{
  const auto face = singleSidedFaceArg(_current_face_info);
  const auto state = determineState();

  // Overpotential: eta = phi - E_reaction
  const Real eta = _phi(face, state) - _reaction_potential(face, state);
  const Real Tval = _T(face, state);

  // c_eq*(eta) = c_eq * exp(+alpha_a F eta / RT)  (clamped for stability)
  const Real expo = std::max(std::min(_alpha_anode * F * _n * eta / (R * Tval), 10.0), -10.0);
  return this->computeSurfaceConcentration() * std::exp(expo);
}

Real
LinearFVCoupledMassHeatTransferBC::computeMassTransferCoefficient() const
{
  Real km_val = 0.0;
  const auto face = singleSidedFaceArg(_current_face_info);
  const auto state = determineState();

  if (_mass_transfer_treatment == "constant")
    km_val = (*_km)(face, state);

  else if (_mass_transfer_treatment == "correlation")
  {
    const Real Re = (*_Re)(face, state);
    const Real Sc = (*_Sc)(face, state);

    Real Sh_lam = 1.86 * std::pow(Re * Sc, 1.0 / 3.0);             // developing laminar
    Real Sh_tur = 0.023 * std::pow(Re, 0.83) * std::pow(Sc, 0.33); // fully turbulent (fixed)

    Real Sh = 0.0;
    if (Re <= 3e3)
      Sh = Sh_lam;
    else if (Re >= 1e4)
      Sh = Sh_tur;
    else
    {
      const Real w = (Re - 3e3) / (1e4 - 3e3); // smooth blend
      Sh = (1.0 - w) * Sh_lam + w * Sh_tur;
    }

    km_val = Sh * (*_D)(face, state) / std::max((*_dh)(face, state), 1e-10);
  }
  else // "resolved" via Chilton–Colburn using wall friction from k
  {
    // u_*^2 ~ C_mu^{1/2} k;   f = 2 u_*^2 / u_b^2 = 2 sqrt(C_mu) k / u_b^2
    const Real f =
        2.0 * std::sqrt(C_mu) * (*_k)(face, state) / (Utility::pow<2>((*_u_bulk)(face, state)) + 1e-14);

    const Real Sh = 0.5 * f * (*_Re)(face, state) * std::pow((*_Sc)(face, state), 1.0 / 3.0);
    km_val = Sh * (*_D)(face, state) / std::max((*_dh)(face, state), 1e-10);
  }

  return km_val;
}

Real
LinearFVCoupledMassHeatTransferBC::computeEffectiveMassTransferCoefficient() const
{
  const auto face = singleSidedFaceArg(_current_face_info);
  const auto state = determineState();

  // k0 from i0: k0 = i0 / (n F c_eq)  (units m/s)   *** FIXED UNITS ***
  const Real c_eq0 = std::max(_c_eq(face, state), 1e-30);
  const Real k0 = (_i0 / std::max(_n * F * c_eq0, 1e-30));

  // Overpotential eta = phi - E ; reaction-limited exponent uses -alpha_c
  const Real eta = _phi(face, state) - _reaction_potential(face, state);
  const Real Tval = _T(face, state);
  const Real expo = std::max(std::min(-_alpha_cathode * F * _n * eta / (R * Tval), 10.0), -10.0);

  const Real k0_eff = k0 * std::exp(expo);
  const Real km = this->computeMassTransferCoefficient();

  // Series resistance
  return km * k0_eff / std::max(km + k0_eff, 1e-12);
}

Real
LinearFVCoupledMassHeatTransferBC::computeSurfaceConcentration() const
{
  const auto face = singleSidedFaceArg(_current_face_info);
  const auto state = determineState();

  if (_surface_interp_method == "linear")
    return _c_eq(face, state);
  else // _surface_interp_method == "corrected"
  {
    const auto elem = makeElemArg((_current_face_type == FaceInfo::VarFaceNeighbors::ELEM)
                                   ? _current_face_info->neighborPtr()
                                   : _current_face_info->elemPtr());

    const auto neigh = makeElemArg((_current_face_type == FaceInfo::VarFaceNeighbors::ELEM)
                                    ? _current_face_info->elemPtr()
                                    : _current_face_info->neighborPtr());

    const auto this_elem = _var_is_fluid ? elem : neigh;

    const auto c_alloy = (*_c_solid_init)(this_elem, state);

    const auto D_s = std::max((*_D_solid)(face, state), 1e-30);
    const auto c_grad = _c_eq.gradient(face, state) * _current_face_info->normal();

    const Real J_current = -D_s * c_grad;
    
    const Real delta_C = c_alloy - _c_eq(this_elem, state);
    const Real correction_factor = std::sqrt(std::abs(2*libMesh::pi*J_current*delta_C/D_s)) 
                                   * c_grad/std::max(std::abs(c_grad), 1e-30);
    return c_alloy - correction_factor;
  }
}

Real
LinearFVCoupledMassHeatTransferBC::computeBoundaryNormalGradient() const
{
  // Provide the physical molar flux J as a normal gradient equivalent for FV:
  // J = k_eff * (c_fluid - c_eq*)
  const auto face = singleSidedFaceArg(_current_face_info);
  const auto state = determineState();

  if (_formulation == "computed_current")
  {
    const Real keff = this->computeEffectiveMassTransferCoefficient();
    const Real ceqcor = this->computeCorrectedEquilibriumConcentration();
    const Real cL = _c_fluid(face, state);

    const Real J = keff * (cL - ceqcor); // [mol m^-2 s^-1], positive = plating (liq->solid)

    // Orient with outward normal of *this* variable's side
    const auto elem_info = (_current_face_type == FaceInfo::VarFaceNeighbors::ELEM)
                              ? _current_face_info->elemInfo()
                              : _current_face_info->neighborInfo();
    const auto neighbor_info = (_current_face_type == FaceInfo::VarFaceNeighbors::ELEM)
                                  ? _current_face_info->neighborInfo()
                                  : _current_face_info->elemInfo();

    const auto this_side = _var_is_fluid ? elem_info : neighbor_info;

    const int sgn = (_current_face_info->normal() *
                    (_current_face_info->faceCentroid() - this_side->centroid())) > 0
                        ? 1
                        : -1;

    return sgn * J;
  }
  else // _formulation == "provided_current"
    return (*_j_current)(face, state);
}

Real
LinearFVCoupledMassHeatTransferBC::computeBoundaryValueMatrixContribution() const
{
  // First-order FV face value approximation -> coefficient on c at the face
  if (_formulation == "computed_current")
    return 1.0;
  else
    return 0.0;
}

Real
LinearFVCoupledMassHeatTransferBC::computeBoundaryValueRHSContribution() const
{
  // No explicit RHS from the value part in this Robin implementation
  return 0.0;
}

Real
LinearFVCoupledMassHeatTransferBC::computeBoundaryGradientMatrixContribution() const
{
  // For the liquid equation, assemble the k_eff coefficient on c_liq
  if (_formulation == "computed_current" && _var_is_fluid)
    return this->computeEffectiveMassTransferCoefficient();
  else
    return 0.0; // solid-side variable is fed via RHS only (acts as accumulator/source)
}

Real
LinearFVCoupledMassHeatTransferBC::computeBoundaryGradientRHSContribution() const
{
  const auto face = singleSidedFaceArg(_current_face_info);
  const auto state = determineState();

  if(_formulation == "computed_current")
  {
    const Real keff = this->computeEffectiveMassTransferCoefficient();
    const Real ceqcor = this->computeCorrectedEquilibriumConcentration();

    if (_var_is_fluid)
    {
      // Fluid equation: -n·(D∇c) = k_eff (c - c_eq*) -> RHS = k_eff * c_eq*
      return keff * ceqcor;
    }
    else
    {
      // Solid-side: add the same interfacial molar flux J to the solid variable
      // J = k_eff * (c_liq - c_eq*)
      // Note: this makes plating (J>0) increase solid content; corrosion (J<0) decreases it.
      const Real cL = _c_fluid(face, state);
      return keff * (cL - ceqcor);
    }
  }
  else
  {
    // Return the provided current
    if (_var_is_fluid)
      return (*_j_current)(face, state);
    else
      return -(*_j_current)(face, state);
  }
}