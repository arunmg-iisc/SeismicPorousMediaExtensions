#ifndef NONREFLECTINGBCFLUID_H
#define NONREFLECTINGBCFLUID_H

#include "IntegratedBC.h"
/**
 * NonReflecting BCPPressure sets traction on a given boundary in all the directions for 
 * a saturated porous medium
 */

class NonReflectingBCFluid : public IntegratedBC
{
public:
  static InputParameters validParams();
  NonReflectingBCFluid(const InputParameters & parameters);
   /**
   * Method for returning parameters that are shared between NonReflectingBCFluid and
   * NonReflectingBCFluidAction
   */
   static InputParameters commonParameters();
  protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override; 
   /// Direction in which the Lysmer damper is applied
  unsigned int _component;
  
   /// Number of displacement variables
  unsigned int _ndisp;
  
  /// Number of fluid_velocity variables
  unsigned int _nfvel;
  
  /// Vector of displacement variables
  std::vector<const VariableValue *> _disp;

  /// Unsigned integers representing the displacement variables
  std::vector<unsigned int> _disp_var;

  /// Vector of old displacement variables
  std::vector<const VariableValue *> _disp_old;

  /// Vector of old velocity variables
  std::vector<const VariableValue *> _vel_old;

  /// Vector of old acceleration variables
  std::vector<const VariableValue *> _accel_old;
  
   /// Vector of fluid_velocity variables
  std::vector<const VariableValue *> _fluid_vel;

  /// Unsigned integers representing the fluid_velocity variables
  std::vector<unsigned int> _fluid_vel_var;
  
  /// _beta Parameter for Newmark time integration scheme
  const Real _beta;

  /// _gamma Parameter for Newmark time integration scheme
  const Real _gamma;
  
   /// _alpha Parameter for HHT time integration scheme
  const Real _alpha;
  
  /// Density of the soil
  const Real & _density;

  /// P wave speed of the soil
  const Real & _p_wave_speed;

  /// Shear wave speed of the soil
  const Real & _shear_wave_speed;
  
    /// compressibility of the soil-fluid mixture
   const Real _comp;
  
  /// _lambda Parameter 
  const Real _lambda;

  /// _mu Parameter 
  const Real _mu;
   
   /// biot_coefficient of the soil
   const Real _bc;
   
 };
 #endif // NONREFLECTINGBCFLUID_H
 
 
