#include "goatApp.h"
#include "Moose.h"
#include "AppFactory.h"
#include "ModulesApp.h"
#include "MooseSyntax.h"

InputParameters
goatApp::validParams()
{
  InputParameters params = MooseApp::validParams();
  params.set<bool>("use_legacy_material_output") = false;
  params.set<bool>("use_legacy_initial_residual_evaluation_behavior") = false;
  return params;
}

goatApp::goatApp(const InputParameters & parameters) : MooseApp(parameters)
{
  goatApp::registerAll(_factory, _action_factory, _syntax);
}

goatApp::~goatApp() {}

void
goatApp::registerAll(Factory & f, ActionFactory & af, Syntax & syntax)
{
  ModulesApp::registerAllObjects<goatApp>(f, af, syntax);
  Registry::registerObjectsTo(f, {"goatApp"});
  Registry::registerActionsTo(af, {"goatApp"});

  registerSyntax("SpeciesTransportAction", "SpeciesTransport");
  registerSyntax("SpeciesTransportAction", "SpeciesTransport/*");

}

void
goatApp::registerApps()
{
  registerApp(goatApp);
}

/***************************************************************************************************
 *********************** Dynamic Library Entry Points - DO NOT MODIFY ******************************
 **************************************************************************************************/
extern "C" void
goatApp__registerAll(Factory & f, ActionFactory & af, Syntax & s)
{
  goatApp::registerAll(f, af, s);
}
extern "C" void
goatApp__registerApps()
{
  goatApp::registerApps();
}
