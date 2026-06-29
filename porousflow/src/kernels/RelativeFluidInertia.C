#include "Kernel.h"
#include "RelativeFluidInertia.h"
#include "MooseVariable.h"
#include "libmesh/quadrature.h"
#include "Assembly.h"
#include "MooseVariableFE.h"
#include "MooseVariableScalar.h"
#include "SubProblem.h"
#include "NonlinearSystem.h"

registerMooseObject("PorousFlowApp", RelativeFluidInertia);
InputParameters
RelativeFluidInertia::validParams()
{
  InputParameters params = Kernel::validParams();
  params.addRequiredCoupledVar("fluid_acceleration","fluid relative acceleration");
  params.addRequiredParam<Real>("density_fluid", "density of the fluid");
  params.addRequiredCoupledVar("fluid_velocity", "relative fluid velocity variable");
  params.addRequiredCoupledVar("fluid_displacement","fluid relative acceleration");
    params.addRequiredParam<Real>("gamma", "gamma parameter for Newmark method");
     return params;
   }
  RelativeFluidInertia::RelativeFluidInertia(const InputParameters & parameters)
  : Kernel(parameters),
  _rho(getParam<Real>("density_fluid")),
  _gamma(getParam<Real>("gamma")),
_w(coupledValue("fluid_displacement")),
_w_old(coupledValueOld("fluid_displacement")),
_w_vel_old(coupledValueOld("fluid_velocity")),
_w_accel_old(coupledValueOld("fluid_acceleration")),
_w_var_num(coupled("fluid_displacement"))
{}
Real
RelativeFluidInertia::computeQpResidual()		    
{
  if (_dt == 0)
return 0.0;
Real af=1/_beta*(((_w[_qp] - _w_old[_qp])/(_dt*_dt)) -_w_vel_old[_qp]/_dt - _w_accel_old[_qp]*(0.5-_beta));
  return _test[_i][_qp] * _rho * af;
}

Real
RelativeFluidInertia::computeQpJacobian()
{
  return 0.0;
}
Real
RelativeFluidInertia::computeQpOffDiagJacobian(unsigned int jvar)
{
if (_dt == 0)
return 0.0;
if (jvar != _w_var_num) 
return 0.0;
return _test[_i][_qp]*(_rho/(_beta*_dt*_dt))*_phi[_j][_qp];
}



  

  
  
