#include "Kernel.h"
#include "PorousFlowDictator.h"
#include "Material.h"
class FluidEquilibrium : public Kernel
{
public:
static InputParameters validParams();

 FluidEquilibrium(const InputParameters & parameters);
  protected:
   virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override;
  private:
  const Real _rho; // fluid density ;
  const MaterialProperty<Real> & _poro;
   const Real _perm; // Viscous Coupling Coefficiennt
   const VariableValue & _u; // skeleton displacement
const VariableValue & _u_old;
const VariableValue & _u_vel_old; // skeleton velocity
const VariableValue & _u_accel_old; // skeleton acceleration
const VariableValue & _w;
const VariableValue & _w_old;
const VariableValue & _w_accel_old; 
const VariableValue & _w_vel_old;  
unsigned int _u_var_num; // id of the solid displacement variable
const Real _gamma;
const Real _beta;
 };
  
