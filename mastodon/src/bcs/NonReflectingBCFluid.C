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
#include "Function.h"
#include "MooseError.h"
#include "MooseMesh.h"
#include "NonReflectingBCFluid.h"
registerMooseObject("MastodonApp", NonReflectingBCFluid);
InputParameters
NonReflectingBCFluid::validParams()
{
  InputParameters params = IntegratedBC::validParams();
  params.addClassDescription("Sets tractions for a non reflecting boundary of a saturated porous media");
  params += NonReflectingBCFluid::commonParameters();
  params.addRequiredParam<unsigned int>("component",
                                        "The direction in which the Lysmer damper is applied.");                                    
  params.set<bool>("use_displaced_mesh") = true;
  return params;
}

InputParameters
NonReflectingBCFluid::commonParameters()
{
  InputParameters params = emptyInputParameters();
  params.addCoupledVar("displacements",
                       "The vector of displacement variables. "
                       "The size of this vector must be same "
                       "as the number of dimensions.");
 params.addCoupledVar("fluid_velocities",
                       "The vector of fluid_velocity variables. "
                       "The size of this vector must be same "
                       "as the number of dimensions.");
  params.addCoupledVar("velocities",
                       "The vector of velocity variables that "
                       "are coupled to the displacement "
                       "variables. The size of this vector must "
                       "be same as that of displacements.");
  params.addCoupledVar("accelerations",
                       "The vector of acceleration variables that are coupled "
                       "to the displacement variables. The size of this vector "
                       "must be same as that of displacements."); 
  params.addRequiredParam<Real>("compressibility", "combined compressibility of solid-fluid mixture");
  params.addRequiredParam<Real>("biot_coefficient", "Biot coefficient for the solid-fluid mixture");                                         
  params.addRequiredParam<Real>("beta", "The beta parameter for Newmark time integration.");
  params.addRequiredParam<Real>("lambda_parameter", "The lambda parameter ");
  params.addRequiredParam<Real>("mu_parameter", "The mu parameter ");
  params.addRequiredParam<Real>("gamma", "The gamma parameter for Newmark time integration.");
  params.addParam<Real>("alpha", 0.0, "The alpha parameter for HHT time integration.");
  params.addRequiredRangeCheckedParam<Real>("density", "density>0.0", "Density of the material.");
  params.addRequiredRangeCheckedParam<Real>(
      "p_wave_speed", "p_wave_speed>0.0", "P-wave speed of the material.");
  params.addRequiredRangeCheckedParam<Real>(
      "shear_wave_speed", "shear_wave_speed>0.0", "shear wave speed of the material.");
  return params;
}

NonReflectingBCFluid::NonReflectingBCFluid(const InputParameters & parameters)
  : IntegratedBC(parameters),
    _component(getParam<unsigned int>("component")),
    _ndisp(coupledComponents("displacements")),
    _nfvel(coupledComponents("fluid_velocities")),
    _disp(3),
    _disp_var(3),
    _disp_old(3),
    _vel_old(3),
    _accel_old(3),
    _fluid_vel(3),
    _fluid_vel_var(3),
    _beta(getParam<Real>("beta")),
    _gamma(getParam<Real>("gamma")),
    _alpha(getParam<Real>("alpha")),
    _density(getParam<Real>("density")),
    _p_wave_speed(getParam<Real>("p_wave_speed")),
    _shear_wave_speed(getParam<Real>("shear_wave_speed")),
    _comp(getParam<Real>("compressibility")),
    _lambda(getParam<Real>("lambda_parameter")),
    _mu(getParam<Real>("mu_parameter")),
    _bc(getParam<Real>("biot_coefficient"))
{

  // Error checking on variable vectors
  if (_ndisp != _mesh.dimension())
    mooseError("The number of variables listed in the 'displacements' parameter in \"",
               name(),
               "\" block must match the mesh dimension.");
  if (_nfvel != _mesh.dimension())
    mooseError("The number of variables listed in the 'fluid_velocities' parameter in \"",
               name(),
               "\" block must match the mesh dimension.");  

  if (coupledComponents("velocities") != _mesh.dimension())
    mooseError("The number of variables listed in the 'velocities' parameter in \"",
               name(),
               "\" block must match the mesh dimension.");

  if (coupledComponents("accelerations") != _mesh.dimension())
    mooseError("The number of variables listed in the 'accelerations' parameter in \"",
               name(),
               "\" block must match the mesh dimension.");

  if (_component >= _mesh.dimension())
    mooseError(
        "The 'component' parameter in \"", name(), "\" block should be less than mesh dimension.");

  // Populate coupled variable information
  for (unsigned int i = 0; i < _ndisp; ++i)
  {
    _disp[i] = &coupledValue("displacements", i);
    _disp_var[i] = coupled("displacements", i);
    _disp_old[i] = &coupledValueOld("displacements", i);
    _vel_old[i] = &coupledValueOld("velocities", i);
    _accel_old[i] = &coupledValueOld("accelerations", i);
  }
  for (unsigned int i = 0; i < _nfvel; ++i)
  {
    _fluid_vel[i] = &coupledValue("fluid_velocities", i);
    _fluid_vel_var[i] = coupled("fluid_velocities", i);
  }
}

Real
NonReflectingBCFluid::computeQpResidual()
{
 std::vector<Real> vel(3, 0.0);
  Real accel(0.0);
  Real normal_fvel(0.0);

  Real normal_vel = 0.0;
  
  for (unsigned int i = 0; i < _ndisp; ++i)
  {
    accel = 1. / _beta * (((*_disp[i])[_qp] - (*_disp_old[i])[_qp]) / (_dt * _dt) -
                          (*_vel_old[i])[_qp] / _dt - (*_accel_old[i])[_qp] * (0.5 - _beta));
    vel[i] =
        (*_vel_old[i])[_qp] + (_dt * (1. - _gamma)) * (*_accel_old[i])[_qp] + _gamma * _dt * accel;
    vel[i] = (1. + _alpha) * vel[i] - _alpha * (*_vel_old[i])[_qp]; // HHT time integration
    normal_vel += vel[i] * _normals[_qp](i);
    normal_fvel += (*_fluid_vel[i])[_qp] * _normals[_qp](i);
  }
  // residual is test[i][_qp] *( density* V_p * normal component of velocity + ((biot_coefficient*compressibility)/ V_p) * normal component of velocity +
  // density * V_s* tangential component of velocity)
  return _test[_i][_qp] * 
         (((_lambda + (2 * _mu) + (_bc * _bc * _comp))/_p_wave_speed) * normal_vel * _normals[_qp](_component) +
          _shear_wave_speed * _density * (vel[_component] - normal_vel * _normals[_qp](_component))) + _test[_i][_qp] * ((_bc*_comp)/_p_wave_speed) * normal_fvel * _normals[_qp](_component)  ;
}
Real
NonReflectingBCFluid::computeQpJacobian()
{
  return _test[_i][_qp] *   
         ((((_lambda + (2 * _mu) + (_bc * _bc * _comp))/_p_wave_speed)- _density * _shear_wave_speed) * _normals[_qp](_component) *
              _normals[_qp](_component) +
          _shear_wave_speed * _density) *
         (1. + _alpha) * _gamma / _beta / _dt * _phi[_j][_qp];
}
Real
NonReflectingBCFluid::computeQpOffDiagJacobian(unsigned int jvar)
{
  unsigned int coupled_component = 0;
  for (unsigned int i = 0; i < _ndisp; ++i)
    if (jvar == _disp_var[i])
    {
      coupled_component = i;
      return _test[_i][_qp] * (((_lambda + (2 * _mu) + (_bc * _bc * _comp))/_p_wave_speed) - _density * _shear_wave_speed) *
           _normals[_qp](_component) * _normals[_qp](coupled_component) * (1. + _alpha) * _gamma /
           _beta / _dt * _phi[_j][_qp];
    }
  for (unsigned int i = 0; i < _nfvel; ++i)

 if (jvar == _fluid_vel_var[i])
  {
  coupled_component = i;
    return  _test[_i][_qp] * (((_bc*_comp)/_p_wave_speed)*_phi[_j][_qp])*_normals[_qp](_component) * _normals[_qp](coupled_component);
}
 for (unsigned int i = 0; i < _ndisp; ++i)
if (jvar != _fluid_vel_var[i] && jvar !=  _disp_var[i])
   { 
  return 0.0;
  }
return 0.0;
}







