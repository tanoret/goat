//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "LinearFVElectrophoresisSource.h"
#include "Assembly.h"
#include "SubProblem.h"
#include "FEProblemBase.h"

registerMooseObject("goatApp", LinearFVElectrophoresisSource);

InputParameters
LinearFVElectrophoresisSource::validParams()
{
  InputParameters params = LinearFVElementalKernel::validParams();

  params.addClassDescription(
      "Volumetric diagonal for electrophoresis: adds -c * div(mu * grad(phi)) "
      "with mu = (z * F / (R * T)) * D. "
      "Use a separate FV advection kernel for the drift term mu*grad(phi) · grad(c).");

  params.addParam<Real>("F", 96485.3321, "Faraday constant [C/mol].");
  params.addParam<Real>("z", 1.0, "Species valence (dimensionless).");
  params.addParam<Real>("R", 8.31446261815324, "Universal gas constant [J/(mol*K)].");

  params.addRequiredParam<MooseFunctorName>("T", "Temperature [K] functor.");
  params.addRequiredParam<MooseFunctorName>("D", "Diffusivity [m^2/s] functor.");

  // Linear FV potential variable whose gradient is used
  params.addRequiredParam<VariableName>("phi",
                                        "Linear FV variable name for the electric potential (phi).");

  return params;
}

LinearFVElectrophoresisSource::LinearFVElectrophoresisSource(const InputParameters & params)
  : LinearFVElementalKernel(params),
    _F(getParam<Real>("F")),
    _z(getParam<Real>("z")),
    _R(getParam<Real>("R")),
    _T(getFunctor<Real>("T")),
    _D(getFunctor<Real>("D")),
    _electric_potential_var(getelectric_potentialVariable("phi")),
    _electric_potential_gradient(_electric_potential_var.sys().gradientContainer()),
    _electric_potential_var_num(_electric_potential_var.number()),
    _electric_potential_sys_num(_electric_potential_var.sys().number())
{
  // Ensure gradients for the linear FV variable are available
  _electric_potential_var.computeCellGradients();
}

MooseLinearVariableFV<Real> &
LinearFVElectrophoresisSource::getelectric_potentialVariable(const std::string & vname)
{
  auto * ptr = dynamic_cast<MooseLinearVariableFV<Real> *>(
      &_fe_problem.getVariable(_tid, getParam<VariableName>(vname)));

  if (!ptr)
    paramError("phi",
               "The electric potential must be a MooseLinearVariableFV<Real> variable.");

  return *ptr;
}

Real
LinearFVElectrophoresisSource::computeMatrixContribution()
{
  // Face-loop to assemble div(mu * grad(phi)) using grad(phi)·S_f on each face
  const auto elem_arg = makeElemArg(_current_elem_info->elem());
  const auto coord_type = _subproblem.mesh().getCoordSystem(elem_arg.elem->subdomain_id());
  const auto rz_radial_coord = _subproblem.mesh().getAxisymmetricRadialCoord();

  Real div_mu_grad_phi = 0.0;

  auto action_functor = [this, &div_mu_grad_phi](const Elem & /*elem*/,
                                                 const Elem * /*neighbor*/,
                                                 const FaceInfo * const fi,
                                                 const Point & surface_vector,
                                                 Real /*coord*/,
                                                 const bool /*elem_has_info*/)
  {
    mooseAssert(fi, "Valid FaceInfo required in LinearFVElectrophoresisSource.");

    Moose::FaceArg face_arg{fi,
                            Moose::FV::LimiterType::CentralDifference,
                            /* reconst_on_element */ true,
                            /* correct_skewness   */ false,
                            this->_current_elem_info->elem(),
                            nullptr};

    // grad(phi)·S on the face
    const auto grad_phi_face =
        MetaPhysicL::raw_value(_electric_potential_var.gradient(face_arg, determineState()));
    const Real grad_dot_S = grad_phi_face * surface_vector;

    // mobility on the face: mu = (z * F / (R * T)) * D
    constexpr Real tiny = 1e-14;
    const Real Tf = std::max(_T(face_arg, determineState()), tiny);
    const Real mu_face = (_z * _F) * _D(face_arg, determineState()) / (_R * Tf);

    // Accumulate sum_f mu_f * (grad(phi)·S_f)
    div_mu_grad_phi += mu_face * grad_dot_S;
  };

  Moose::FV::loopOverElemFaceInfo(
      *_current_elem_info->elem(), _subproblem.mesh(), action_functor, coord_type, rz_radial_coord);

  // Return the diagonal coefficient: - div( mu * grad(phi) )
  // This is zero for constant mu and linear phi (constant grad), preserving constants.
  return -div_mu_grad_phi;
}

Real
LinearFVElectrophoresisSource::computeRightHandSideContribution()
{
  // Mesh / coord-system info for the face loop
  const auto elem_arg = makeElemArg(_current_elem_info->elem());
  const auto coord_type =
      _subproblem.mesh().getCoordSystem(elem_arg.elem->subdomain_id());
  const auto rz_radial_coord = _subproblem.mesh().getAxisymmetricRadialCoord();

  Real rhs = 0.0;

  auto action_functor = [this, &rhs](const Elem & /*elem*/,
                                     const Elem * /*neighbor*/,
                                     const FaceInfo * const fi,
                                     const Point & surface_vector,
                                     Real /*coord*/,
                                     const bool /*elem_has_info*/)
  {
    mooseAssert(fi, "Valid FaceInfo required in LinearFVElectrophoresisSource.");

    // Two FaceArgs: element-side and neighbor-side reconstructions (Upwind limiter)
    Moose::FaceArg fa_elem{fi,
                           Moose::FV::LimiterType::Upwind,
                           /* reconstruct_on_element */ true,
                           /* correct_skewness       */ false,
                           this->_current_elem_info->elem(),
                           /* state arg */ nullptr};

    Moose::FaceArg fa_nei{fi,
                          Moose::FV::LimiterType::Upwind,
                          /* reconstruct_on_element */ false,
                          /* correct_skewness       */ false,
                          this->_current_elem_info->elem(),
                          /* state arg */ nullptr};

    // v_e · S = mu * grad(phi) · S on the face
    const auto grad_phi_face =
        MetaPhysicL::raw_value(_electric_potential_var.gradient(fa_elem, determineState()));

    constexpr Real tiny = 1e-14;
    const Real Tf  = std::max(_T(fa_elem, determineState()), tiny);
    const Real muf = (_z * _F) * _D(fa_elem, determineState()) / (_R * Tf);

    const Real v_dot_S = muf * (grad_phi_face * surface_vector);

    // Upwind face value of c (the kernel variable)
    const Real c_elem_face = MetaPhysicL::raw_value(_var(fa_elem, determineState()));
    const Real c_nei_face  = MetaPhysicL::raw_value(_var(fa_nei,  determineState()));
    const Real c_up        = (v_dot_S >= 0.0) ? c_elem_face : c_nei_face;

    // Conservative face-flux contribution:  -∑ (v_e · S) * c_up
    rhs -= v_dot_S * c_up;
  };

  Moose::FV::loopOverElemFaceInfo(
      *_current_elem_info->elem(), _subproblem.mesh(), action_functor, coord_type, rz_radial_coord);

  return rhs;
}
