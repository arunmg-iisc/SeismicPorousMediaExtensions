class flowconservation : public Kernel
{
public:
  static InputParameters validParams();
  flowconservation(const InputParameters & parameters);

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override;

  Real computeQpJac(unsigned int jvar,
                    unsigned int pvar);

private:
  const PorousFlowDictator & _dictator;

  const Real _biot_coefficient;
  const MaterialProperty<Real> & _biot_modulus;

  const MaterialProperty<std::vector<Real>> & _pp;
  const MaterialProperty<std::vector<std::vector<Real>>> & _dpp_dvar;

  const MaterialProperty<Real> * const _vol_strain;
  const MaterialProperty<std::vector<RealGradient>> * const _dvol_total_strain_qp_dvar;

  unsigned int _w_x_var;
  unsigned int _w_y_var;
  unsigned int _w_z_var;
  const bool _var_is_porflow_var;
  const VariableGradient & _grad_w_x;
  const VariableGradient & _grad_w_y;
  const VariableGradient & _grad_w_z;
};
