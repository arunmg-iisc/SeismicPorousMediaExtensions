Custom C++ kernels and boundary conditions extending the
MOOSE/MASTODON framework for seismic analysis of fully
saturated porous media.

Developed as part of PhD research at IISc Bangalore:
*"Topographical Effects in Saturated Porous Media:
Modelling and Parametric Characterization"*

---

## Physics

The u-p-w formulation (Zienkiewicz et al.) governs dynamic
response of fully saturated porous media through three
coupled fields:
- **u** — solid skeleton displacement
- **p** — pore fluid pressure
- **w** — relative fluid displacement

The non-reflecting boundary conditions (Lysmer-Kuhlemeyer)
prevent spurious wave reflections at artificial domain
boundaries during seismic simulations.

## Kernels (PorousFlow Extension)

| Class | Description |
|---|---|
| `SolidMomentumUPW` | Solid phase momentum balance with u-p coupling |
| `FluidEquilibrium` | Fluid continuity with Darcy flow |
| `PressureUPW` | Pore pressure equation with compressibility |

## Boundary Conditions (MASTODON Extension)

| Class | Description |
|---|---|
| `SaturatedNRBC` | Lysmer-Kuhlemeyer non-reflecting BC for saturated media |
| `SaturatedNRBCAction` | Action for simplified input file syntax |

---

## How to Integrate

**PorousFlow kernels:**
```bash
cp porousflow/src/kernels/*.C \
   moose/modules/porous_flow/src/kernels/

cp porousflow/include/kernels/*.h \
   moose/modules/porous_flow/include/kernels/
```

Add to `PorousFlowApp.C`:
```cpp
registerMooseObject("PorousFlowApp", SolidMomentumUPW);
registerMooseObject("PorousFlowApp", FluidEquilibrium);
registerMooseObject("PorousFlowApp", PressureUPW);
```

**MASTODON BCs:**
```bash
cp mastodon/src/bcs/*.C     mastodon/src/bcs/
cp mastodon/src/actions/*.C mastodon/src/actions/
cp mastodon/include/bcs/*.h     mastodon/include/bcs/
cp mastodon/include/actions/*.h mastodon/include/actions/
```

Add to `MastodonApp.C`:
```cpp
registerMooseObject("MastodonApp", SaturatedNRBC);
```

Recompile:
```bash
cd moose/modules/porous_flow && make -j4
cd mastodon && make -j4
```

---

## Requirements

- [MOOSE Framework](https://mooseframework.inl.gov)
- [MASTODON](https://github.com/idaholab/mastodon)

---

## Publications

- George, A.M. and Veeraraghavan, S. (2024). A Numerical
  Investigation on the Frequency Response of the Saturated
  Porous Medium. *ICRAGEESD, Springer*, pp. 417–426.

- George, A.M. and Veeraraghavan, S. (2022). Effect of
  Saturated Porous Soil Medium on Seismic Wave Propagation.
  *SEE, Springer*, pp. 77–88.

- George, A.M. and Veeraraghavan, S. Improving Seismic Wave
  Amplification Estimates in Saturated Alluvial Valleys.
  *(Under Review)*

---

## Author

**Arun M George**
PhD Candidate, IISc Bangalore
arunmg@iisc.ac.in
[LinkedIn](https://www.linkedin.com/in/arun-m-george-96993b141/)

*Kernels developed 2022–2024. Repository made public 2026.*
EOF
