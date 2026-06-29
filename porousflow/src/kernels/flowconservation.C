//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "flowconservation.h"

#include "MooseVariable.h"

registerMooseObject("PorousFlowApp", flowconservation);

InputParameters
flowconservation::validParams()
{
InputParameters params = Kernel::validParams();
params.addRequiredCoupledVar("fluid_displacements", "fluid displacement variable");
return params;
}
flowconservation::flowconservation(const InputParameters & parameters): Kernel(parameters),
_w_x_var(coupled("fluid_displacements",0)),
_dictator(getUserObject<PorousFlowDictator>("PorousFlowDictator")),
_var_is_porflow_var(_dictator.isPorousFlowVariable(_var.number())),
_w_y_var(_mesh.dimension() >= 2 ? coupled("fluid_displacements",1) : libMesh::invalid_uint),
_w_z_var(_mesh.dimension() == 3 ? coupled("fluid_displacements",2) : libMesh::invalid_uint),
_grad_w_x(coupledGradient("fluid_displacements",0)),
_grad_w_y(_mesh.dimension() >= 2 ? coupledGradient("fluid_displacements",1) : _grad_zero),
_grad_w_z(_mesh.dimension() == 3 ? coupledGradient("fluid_displacements",2) : _grad_zero),
_biot_modulus(getMaterialProperty<Real>("PorousFlow_constant_biot_modulus_qp")),
_biot_coefficient(getParam<Real>("biot_coefficient")),
_pp(getMaterialProperty<std::vector<Real>>("PorousFlow_porepressure_qp")),
_vol_strain(&getMaterialProperty<Real>("PorousFlow_total_volumetric_strain_qp")),
_dpp_dvar(
        getMaterialProperty<std::vector<std::vector<Real>>>("dPorousFlow_porepressure_qp_dvar")), _dvol_total_strain_qp_dvar(&getMaterialProperty<std::vector<RealGradient>>("dPorousFlow_total_volumetric_strain_qp_dvar"))
{}
Real
flowconservation::computeQpResidual()		    
{
if (_dt == 0)
return 0.0;
const unsigned phase = 0;
Real volume = _pp[_qp][phase] / _biot_modulus[_qp];
Real volume_strain= _biot_coefficient * (*_vol_strain)[_qp];
Real div_w = _grad_w_x[_qp](0) + _grad_w_y[_qp](1) + _grad_w_z[_qp](2);
return _test[_i][_qp]*(volume + volume_strain+ div_w);
}
Real
flowconservation::computeQpJacobian()
{
 // If the variable is not a PorousFlow variable (very unusual), the diag Jacobian terms are 0
  if (!_var_is_porflow_var)
    return 0.0;
  return computeQpJac(_var.number(),_dictator.porousFlowVariableNum(_var.number()));
}
Real
flowconservation::computeQpOffDiagJacobian(unsigned int jvar)
{
// If the variable is not a PorousFlow variable, the OffDiag Jacobian terms are 0
  if (_dictator.notPorousFlowVariable(jvar))
    return 0.0;
  return computeQpJac(jvar,_dictator.porousFlowVariableNum(jvar));
}
Real
flowconservation::computeQpJac(unsigned int jvar,unsigned int pvar)
{const unsigned phase = 0;
  Real dvolume = _dpp_dvar[_qp][phase][pvar] / _biot_modulus[_qp] * _phi[_j][_qp];
  Real dvolume_strain= _biot_coefficient * (*_dvol_total_strain_qp_dvar)[_qp][pvar] * _grad_phi[_j][_qp];
  Real ddiv_w = 0.0;
  if (jvar == _w_x_var)
   ddiv_w = _grad_phi[_j][_qp](0);
  else if (jvar == _w_y_var)
   ddiv_w = _grad_phi[_j][_qp](1);
  else if (jvar == _w_z_var)
   ddiv_w = _grad_phi[_j][_qp](2);

 return _test[_i][_qp] * (dvolume+dvolume_strain+ddiv_w);
 }

