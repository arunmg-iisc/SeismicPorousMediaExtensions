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
#ifndef NONREFLECTINGBCPPRESSUREACTION_H
#define NONREFLECTINGBCPPRESSUREACTION_H

#include "Action.h"

/**
 * Creates NonReflectingBC object for each fluid_velocity direction in saturated soil medium.
 **/
class NonReflectingBCPPressureAction : public Action
{
public:
  static InputParameters validParams();
  NonReflectingBCPPressureAction(const InputParameters & params);

  virtual void act() override;
};


#endif // NONREFLECTINGBCPPRESSUREACTION_H
