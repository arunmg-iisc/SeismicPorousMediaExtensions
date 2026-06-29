#pragma once

#include "Kernel.h"
#include "PorousFlowDictator.h"
class RelativeFluidInertia : public Kernel
{
public:
  static InputParameters validParams();

  RelativeFluidInertia(const InputParameters & parameters);
  protected: 
   virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override;
  private:
const Real _rho; // fluid density
const Real _gamma;
const VariableValue & _w; // Darcy velocity
const VariableValue & _w_old;
const VariableValue & _w_vel_old;
const VariableValue & _w_accel_old;
unsigned int _w_var_num; // id of the Darcy vel variable
};

