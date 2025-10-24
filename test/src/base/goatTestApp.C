//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html
#include "goatTestApp.h"
#include "goatApp.h"
#include "Moose.h"
#include "AppFactory.h"
#include "MooseSyntax.h"

InputParameters
goatTestApp::validParams()
{
  InputParameters params = goatApp::validParams();
  params.set<bool>("use_legacy_material_output") = false;
  params.set<bool>("use_legacy_initial_residual_evaluation_behavior") = false;
  return params;
}

goatTestApp::goatTestApp(const InputParameters & parameters) : MooseApp(parameters)
{
  goatTestApp::registerAll(
      _factory, _action_factory, _syntax, getParam<bool>("allow_test_objects"));
}

goatTestApp::~goatTestApp() {}

void
goatTestApp::registerAll(Factory & f, ActionFactory & af, Syntax & s, bool use_test_objs)
{
  goatApp::registerAll(f, af, s);
  if (use_test_objs)
  {
    Registry::registerObjectsTo(f, {"goatTestApp"});
    Registry::registerActionsTo(af, {"goatTestApp"});
  }
}

void
goatTestApp::registerApps()
{
  registerApp(goatApp);
  registerApp(goatTestApp);
}

/***************************************************************************************************
 *********************** Dynamic Library Entry Points - DO NOT MODIFY ******************************
 **************************************************************************************************/
// External entry point for dynamic application loading
extern "C" void
goatTestApp__registerAll(Factory & f, ActionFactory & af, Syntax & s)
{
  goatTestApp::registerAll(f, af, s);
}
extern "C" void
goatTestApp__registerApps()
{
  goatTestApp::registerApps();
}
