//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "LinearFVButlerVolmerInterfaceSource.h"

#include "Assembly.h"
#include "SubProblem.h"
#include "FEProblemBase.h"
#include "MathUtils.h"          // MathUtils::clamp
#include <algorithm>            // std::min, std::max
#include <cmath>                // std::exp, std::abs

registerMooseObject("goatApp", LinearFVButlerVolmerInterfaceSource);

InputParameters
LinearFVButlerVolmerInterfaceSource::validParams()
{
  InputParameters params = LinearFVElementalKernel::validParams();

  params.addClassDescription(
      "Conservative FV elemental source for electrochemical solidification/dissolution "
      "based on generalized Butler–Volmer current computed at internal faces; "
      "adds a sink to the liquid or a source to the solid, preserving mass.");

  MooseEnum role("liquid solid", "liquid");
  params.addParam<MooseEnum>("role", role, "Apply as sink in 'liquid' or source in 'solid' equation.");

  // Required functors
  params.addRequiredParam<MooseFunctorName>("c_liquid", "Liquid U concentration [mol/m^3].");
  params.addRequiredParam<MooseFunctorName>("c_eq",     "Equilibrium concentration at eta=0 [mol/m^3].");
  params.addRequiredParam<MooseFunctorName>("phi",      "Electric potential phi [V].");
  params.addRequiredParam<MooseFunctorName>("E_reaction", "Reaction potential E_reaction [V].");
  params.addRequiredParam<MooseFunctorName>("T",        "Temperature [K].");
  params.addRequiredParam<MooseFunctorName>("alpha_s",  "Solid fraction indicator in [0,1].");

  // Optional film coefficient
  params.addParam<MooseFunctorName>("k_m", "Film mass-transfer coefficient [m/s] (optional).");

  // BV parameters
  params.addParam<Real>("i0", 0.0, "Exchange current density i0 [A/m^2].");
  params.addParam<Real>("alpha_a", 0.5, "Anodic transfer coefficient [-].");
  params.addParam<Real>("alpha_c", 0.5, "Cathodic transfer coefficient [-].");
  params.addParam<Real>("n", 1.0, "Electrons transferred n [-].");
  params.addParam<Real>("R", 8.314462618, "Gas constant R [J/(mol*K)].");
  params.addParam<Real>("F", 96485.33212, "Faraday constant F [C/mol].");

  // Activation / numerics
  params.addParam<Real>("alpha_eps", 1e-8, "Tolerance for (0,1) activation and owner selection.");
  params.addParam<Real>("exp_clip", 10.0, "Clamp for BV exponents to avoid overflow.");

  return params;
}

LinearFVButlerVolmerInterfaceSource::LinearFVButlerVolmerInterfaceSource(
    const InputParameters & parameters)
  : LinearFVElementalKernel(parameters),
    _role(getParam<MooseEnum>("role")),
    _c_liquid(getFunctor<Real>("c_liquid")),
    _c_eq(getFunctor<Real>("c_eq")),
    _phi(getFunctor<Real>("phi")),
    _E_reaction(getFunctor<Real>("E_reaction")),
    _T(getFunctor<Real>("T")),
    _alpha_s(getFunctor<Real>("alpha_s")),
    _k_m(parameters.isParamValid("k_m") ? &(getFunctor<Real>("k_m")) : nullptr),
    _i0(getParam<Real>("i0")),
    _alpha_a(getParam<Real>("alpha_a")),
    _alpha_c(getParam<Real>("alpha_c")),
    _n(getParam<Real>("n")),
    _R(getParam<Real>("R")),
    _F(getParam<Real>("F")),
    _alpha_eps(getParam<Real>("alpha_eps")),
    _exp_clip(getParam<Real>("exp_clip"))
{
}

Real
LinearFVButlerVolmerInterfaceSource::computeFaceCurrentDensity(const Moose::FaceArg & face_arg) const
{
  const auto state = determineState();

  const Real eta = _phi(face_arg, state) - _E_reaction(face_arg, state);
  const Real T   = _T(face_arg, state);

  const Real ceq0 = std::max(_c_eq(face_arg, state), 1e-30);

  const Real ea = std::max(std::min((_alpha_a * _n * _F) * eta / (_R * T),  _exp_clip), -_exp_clip);
  const Real ec = std::max(std::min((-_alpha_c * _n * _F) * eta / (_R * T), _exp_clip), -_exp_clip);

  const Real ceq_star = ceq0 * std::exp(ea);
  const Real k0       = (_i0 <= 0.0) ? 0.0 : _i0 / (_n * _F * ceq0);
  const Real k0_star  = k0 * std::exp(ec);

  Real keff = k0_star;
  if (_k_m)
  {
    const Real km = std::max((*_k_m)(face_arg, state), 0.0);
    if (km > 0.0)
      keff = (km * k0_star) / std::max(km + k0_star, 1e-30);
    else
      keff = k0_star;
  }

  const Real cL = _c_liquid(face_arg, state);

  // J>0: plating (consume liquid, produce solid)
  return keff * (cL - ceq_star);
}

Real
LinearFVButlerVolmerInterfaceSource::computeRightHandSideContribution()
{
  const auto elem      = _current_elem_info->elem();
  const auto elem_arg  = makeElemArg(elem);
  const auto coord     = _subproblem.mesh().getCoordSystem(elem->subdomain_id());
  const auto rz_radius = _subproblem.mesh().getAxisymmetricRadialCoord();

  const auto state = determineState();

  Real rhs = 0.0;

  auto action_functor =
      [this, &rhs, state](const Elem & e,
                          const Elem * neighbor,
                          const FaceInfo * const fi,
                          const Point & surface_vector,
                          Real /*coord_val*/,
                          const bool /*elem_has_info*/)
  {
    if (!neighbor)
      return;

    mooseAssert(fi, "FaceInfo must be valid for LinearFVButlerVolmerInterfaceSource.");

    const bool defined_on_elem = _alpha_s.hasFaceSide(*fi, true);
    const bool defined_on_neighbor = _alpha_s.hasFaceSide(*fi, false);

    // Solid fraction on each side (clamped to [0,1])
    Real a_e, a_n;
    if (!_alpha_s.isExtrapolatedBoundaryFace(*fi, &e, state) && (defined_on_elem || defined_on_neighbor))
    {
      Moose::ElemArg elem_arg;
      if(defined_on_elem)
        elem_arg = makeElemArg(fi->elemPtr());
      else
        elem_arg = makeElemArg(fi->neighborPtr ());

      Moose::ElemArg neigh_arg;
      if(defined_on_neighbor)
        neigh_arg = makeElemArg(fi->neighborPtr());
      else
        neigh_arg = makeElemArg(fi->elemPtr ());

      a_e = MathUtils::clamp(_alpha_s(elem_arg, state), 0.0, 1.0);
      a_n = MathUtils::clamp(_alpha_s(neigh_arg, state), 0.0, 1.0);
    }
    else
    {
      Moose::FaceArg fa_elem{fi,
                            Moose::FV::LimiterType::CentralDifference,
                            /* reconstruct_on_element */ true,
                            /* correct_skewness       */ false,
                            this->_current_elem_info->elem(),
                            /* state arg */ nullptr};
      a_e = MathUtils::clamp(_alpha_s(fa_elem, state), 0.0, 1.0);
      a_n = MathUtils::clamp(_alpha_s(fa_elem, state), 0.0, 1.0);
    }

    // Activate only if interface is present
    const bool face_active =
        ( (a_e > _alpha_eps && a_e < 1.0 - _alpha_eps) ||
          (a_n > _alpha_eps && a_n < 1.0 - _alpha_eps) );

    if (!face_active)
      return;

    // Decide which element owns this face contribution for each role
    const bool elem_is_liquid_side = ( (a_e + _alpha_eps) < a_n ) ||
                                     ( std::abs(a_e - a_n) <= _alpha_eps);
    const bool elem_is_solid_side  = ( (a_e - _alpha_eps) > a_n ) ||
                                     ( std::abs(a_e - a_n) <= _alpha_eps);

    // Reconstruct from the *liquid side* to get c_l(face)
    const bool reconstruct_on_elem = elem_is_liquid_side; // is element on the liquid side?
    Moose::FaceArg face_liq{fi,
                            Moose::FV::LimiterType::CentralDifference,
                            reconstruct_on_elem,
                            /* correct_skewness */ false,
                            &e,
                            /* statearg */ nullptr};

    // Current density on this face
    const Real J  = computeFaceCurrentDensity(face_liq); // [mol/(m^2 s)]
    const Real Af = surface_vector.norm();               // area magnitude

    // Convert to elemental RHS (mol/s): liquid sink (−), solid source (+)
    if (_role == "liquid")
      rhs -= J * Af;
    else
      rhs += J * Af;
  };

  Moose::FV::loopOverElemFaceInfo(*elem, _subproblem.mesh(), action_functor, coord, rz_radius);

  return rhs;
}
