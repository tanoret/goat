//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "LinearFVElementalKernel.h"

/**
 * FV elemental source that converts a generalized Butler–Volmer interfacial current
 * (computed per internal face) into volumetric production/consumption for either
 * the liquid uranium concentration or the solid uranium accumulator.
 *
 * - The current is computed at internal faces using:
 *     J = k_eff(eta,T) * ( c_l(face) - c_eq(face)*exp(alpha_a n F eta / (R T)) )
 *   with k_eff from series film+kinetics or pure kinetics (if no k_m provided).
 *
 * - The face contribution J * A_f is added to exactly one neighboring CV on each side:
 *   the CV with the smaller alpha_s gets the (liquid) sink, the larger alpha_s gets the (solid) source.
 *
 * - Activation only when the solid-fraction indicator alpha_s is between 0 and 1
 *   on at least one side of the face.
 *
 * This mirrors the BC formulation in LinearFVCoupledMassHeatTransferBC but for interior faces,
 * while preserving mass strictly. See that BC for reference.  (INL code)  */
class LinearFVButlerVolmerInterfaceSource : public LinearFVElementalKernel
{
public:
  static InputParameters validParams();
  LinearFVButlerVolmerInterfaceSource(const InputParameters & parameters);

  // Elemental FV hooks
  Real computeRightHandSideContribution() override;
  Real computeMatrixContribution() override { return 0.0; } // RHS-only by default

protected:
  // --- role selection for this variable ---
  const MooseEnum _role; // "liquid" or "solid"

  // --- functors / fields ---
  const Moose::Functor<Real> & _c_liquid;   // liquid concentration [mol/m^3]
  const Moose::Functor<Real> & _c_eq;       // base equilibrium conc at eta=0 [mol/m^3]
  const Moose::Functor<Real> & _phi;        // electric potential [V]
  const Moose::Functor<Real> & _E_reaction; // reaction potential [V]
  const Moose::Functor<Real> & _T;          // temperature [K]
  const Moose::Functor<Real> & _alpha_s;    // solid fraction indicator in [0,1]
  const Moose::Functor<Real> * _k_m;        // optional mass-transfer coef [m/s]

  // --- BV parameters ---
  const Real _i0;           // exchange current density [A/m^2]
  const Real _alpha_a;      // anodic transfer coefficient [-]
  const Real _alpha_c;      // cathodic transfer coefficient [-]
  const Real _n;            // electrons transferred [-]
  const Real _R;            // gas constant [J/(mol*K)]
  const Real _F;            // Faraday constant [C/mol]

  // activation & numerics
  const Real _alpha_eps;    // tolerance on alpha_s for activation and side/owner selection
  const Real _exp_clip;     // |exponent| clamp to avoid overflow in exp

  // helpers
  Real computeFaceCurrentDensity(const Moose::FaceArg & face_arg) const; // J [mol/m^2/s]
};
