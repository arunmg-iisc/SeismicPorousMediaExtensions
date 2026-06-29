//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "FluidAccelAux.h"

registerMooseObject("SolidMechanicsApp", FluidAccelAux);

InputParameters
FluidAccelAux::validParams()
{
  InputParameters params = AuxKernel::validParams();
  params.addClassDescription("Computes the current acceleration using the Fluid method.");
  params.addRequiredCoupledVar("fluid_displacement", "displacement variable");
  params.addRequiredCoupledVar("fluid_velocity", "velocity variable");
  params.addRequiredParam<Real>("beta", "beta parameter for Newmark method");
  return params;
}

FluidAccelAux::FluidAccelAux(const InputParameters & parameters)
  : AuxKernel(parameters),
    _disp_old(coupledValueOld("fluid_displacement")),
    _disp(coupledValue("fluid_displacement")),
    _vel_old(coupledValueOld("fluid_velocity")),
    _u_old(uOld()),
    _beta(getParam<Real>("beta"))
{
}

Real
FluidAccelAux::computeValue()
{
  if (!isNodal())
    mooseError("must run on a nodal variable");

  Real accel_old = _u_old[_qp];
  if (_dt == 0)
    return accel_old;

  // Calculates acceeleration using Fluid time integration method
  return 1.0 / _beta *
         ((_disp[_qp] - _disp_old[_qp]) / (_dt * _dt) - _vel_old[_qp] / _dt -
          accel_old * (0.5 - _beta));
}
