/*************************************************/
/*           DO NOT MODIFY THIS HEADER           */
/*                                               */
/*                     MASTODON                  */
/*                                               */
/*    (c) 2015 Battelle Energy Alliance, LLC     */
/*            ALL RIGHTS RESERVED                */
/*                                               */
/*   Prepared by Battelle Energy Alliance, LLC   */
/*     With the U. S. Department of Energy       */
/*                                               */
/*     See COPYRIGHT for full restrictions       */
/*************************************************/

// Mastodon includes
#include "NonReflectingBCPPressure.h"
#include "NonReflectingBCPPressureAction.h"

registerMooseAction("MastodonApp", NonReflectingBCPPressureAction, "add_bc");

InputParameters
NonReflectingBCPPressureAction::validParams()
{
  InputParameters params = Action::validParams();
  params.addClassDescription("Sets pore pressure for a non reflecting boundary of a saturated porous media");
  params += NonReflectingBCPPressure::commonParameters();
  params.addRequiredParam<std::vector<BoundaryName>>(
      "boundary",
      "The list of boundary IDs from the mesh where this boundary "
      "condition will be applied");
  return params;
}

NonReflectingBCPPressureAction::NonReflectingBCPPressureAction(const InputParameters & params) : Action(params) {}

void
NonReflectingBCPPressureAction::act()
{
  // Apply parameters from the action level to the parameters of a
  // NonReflectingBCPPressure object
  InputParameters params = _factory.getValidParams("NonReflectingBCPPressure");
  params.applyParameters(parameters());

  // Define the name prefix for the objects to be created
  std::string prefix = "mastodon_non_reflecting_BC_PPressure";

  // Loop over fluid_velocities and add NonReflectingBCPPressure object for each variable
  const std::vector<BoundaryName> & boundary = getParam<std::vector<BoundaryName>>("boundary");
  const std::vector<VariableName> & fluid_velocities =
      getParam<std::vector<VariableName>>("fluid_velocities");
   for (unsigned int i = 0; i < fluid_velocities.size(); ++i)
  {
    std::stringstream name;
    name << prefix << i << boundary[0];

    params.set<unsigned int>("component") = i;
    params.set<NonlinearVariableName>("variable") = fluid_velocities[i];

    _problem->addBoundaryCondition("NonReflectingBCPPressure", name.str(), params);
  }
}
