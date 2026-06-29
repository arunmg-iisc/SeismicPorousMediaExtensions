#include "Kernel.h"
#include "FluidEquilibrium.h"
#include "MooseVariable.h"
#include "libmesh/quadrature.h"
#include "Assembly.h"
#include "MooseVariableFE.h"
#include "MooseVariableScalar.h"
#include "SubProblem.h"
#include "NonlinearSystem.h"
registerMooseObject("PorousFlowApp", FluidEquilibrium);

InputParameters
FluidEquilibrium::validParams()
{
InputParameters params = Kernel::validParams();
params.addRequiredParam<Real>("density_fluid", "density of the fluid");
params.addRequiredCoupledVar("solid_displacement", "solid displacement variable");
params.addRequiredCoupledVar("solid_velocity", "solid velocity variable");
params.addRequiredCoupledVar("solid_acceleration", "solid acceleration variable");
params.addRequiredCoupledVar("fluid_acceleration","fluid relative acceleration");
params.addRequiredCoupledVar("fluid_displacement","fluid relative acceleration");
    params.addRequiredParam<Real>("beta", "beta parameter for Newmark method");
       params.addRequiredParam<Real>("gamma", "gamma parameter for Newmark method");
       params.addRequiredParam<Real>("permeability", "isotropic permeability coefficient");
         params.addRequiredCoupledVar("fluid_velocity", "relative fluid velocity variable");
        return params;
   }
    FluidEquilibrium::FluidEquilibrium(const InputParameters & parameters)
  : Kernel(parameters),
  _rho(getParam<Real>("density_fluid")),
  _poro(getMaterialProperty<Real>("porosity")),
 _perm(getParam<Real>("permeability")),
 _u(coupledValue("solid_displacement")),
_u_old(coupledValueOld("solid_displacement")),
_u_vel_old(coupledValueOld("solid_velocity")),
_u_accel_old(coupledValueOld("solid_acceleration")),
 _w(coupledValue("fluid_displacement")),
_w_old(coupledValueOld("fluid_displacement")),
_w_vel_old(coupledValueOld("fluid_velocity")),
_w_accel_old(coupledValueOld("fluid_acceleration")),

 _u_var_num(coupled("solid_displacement")),
 _gamma(getParam<Real>("gamma")),
 _beta(getParam<Real>("beta"))
 {}
 Real
 FluidEquilibrium::computeQpResidual()		    
{
  if (_dt == 0)
return 0.0;
Real af=1/_beta*(((_w[_qp] - _w_old[_qp])/(_dt*_dt)) -_w_vel_old[_qp]/_dt - _w_accel_old[_qp]*(0.5-_beta));
Real vf = _w_vel_old[_qp]
          + _dt * ( (1.0 - _gamma) * _w_accel_old[_qp]
                    + _gamma * af );
Real as=1/_beta*(((_u[_qp] - _u_old[_qp])/(_dt*_dt)) -_u_vel_old[_qp]/_dt - _u_accel_old[_qp]*(0.5-_beta));
return _test[_i][_qp] * _rho * (as + (af/_poro[_qp]) )+ _test[_i][_qp] * 1/_perm * vf;
}
Real
FluidEquilibrium::computeQpJacobian()
{
if (_dt == 0)
return 0.0;
return _test[_i][_qp]*(_rho/(_beta*_dt*_dt*_poro[_qp]))*_phi[_j][_qp] +
 _test[_i][_qp]*(1/_perm) *(_gamma/(_beta*_dt*_dt)*_phi[_j][_qp];
}
Real
FluidEquilibrium::computeQpOffDiagJacobian(unsigned int jvar)
{
if (_dt == 0)
return 0.0;
if (jvar != _u_var_num) // only u-w block is nonzero
return 0.0;
return _test[_i][_qp]*(_rho/(_beta*_dt*_dt))*_phi[_j][_qp];
}


 

  
 

