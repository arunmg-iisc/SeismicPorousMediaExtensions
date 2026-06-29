#pragma once

#include "AuxKernel.h"

class FluidAccelAux : public AuxKernel
{
public:
  static InputParameters validParams();
  FluidAccelAux(const InputParameters & parameters);
   virtual ~FluidAccelAux() {}

protected:
  virtual Real computeValue() override;
  const VariableValue & _w;
 const VariableValue & _w_old;
 // W is Darcy velocity
const VariableValue & _u_old;
Real _gamma;
};

