Contents
========

* [OilProps](#oilprops)

  * [What is OilProps?](#what-is-oilprops)
  * [Model limits](#model-limits)
  * [Reference checks](#reference-checks)
  * [Installation](#installation)
  * [Documentation](#documentation)
  * [Getting Started - Model Interface](#getting-started---model-interface)
  * [Getting Started - Simple Interface](#getting-started---simple-interface)
  * [Latest source code](#latest-source-code)
  * [Bug reports](#bug-reports)
  * [License information](#license-information)
  * [Citation](#citation)

OilProps
========

[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Pure Python Wheel](https://img.shields.io/badge/wheel-py3--none--any-brightgreen.svg)](#installation)

What is OilProps?
-----------------

OilProps is an open-source Python library for estimating the thermophysical
and transport properties of liquid petroleum products, hydrocarbon mixtures
and petroleum pseudocomponents.

You can start with five illustrative fuel presets or define a custom oil
using measured density and viscosity data. OilProps combines engineering
correlations and empirical models in a single Python API.

Use OilProps for preliminary engineering calculations, process modelling,
teaching and exploratory analysis. Accuracy depends on the model and input
data. Validate predictions against measurements for your fluid and operating
conditions before using them for design, operations or custody transfer.

1. **Pressure- and temperature-dependent density** ($\rho(T, P)$) using constant expansion and estimated compressibility for oils, or COSTALD for cuts.
2. **Temperature-dependent atmospheric density** ($\rho_0(T)$).
3. **Specific gravity & API gravity** ($SG(T, P)$, $SG_{60/60}$, $^{\circ}\text{API}$).
4. **Kinematic viscosity** ($\nu(T, P)$ in cSt and $\text{m}^2/\text{s}$).
5. **Viscosity–temperature charts & calibration** (a simplified two-point Walther fit based on ASTM D341, tabular chart generation, and inverse temperature solving).
6. **Dynamic viscosity** ($\mu(T, P)$ in $\text{Pa}\cdot\text{s}$ and cP) with Barus / Lucas pressure corrections.
7. **Temperature- and pressure-dependent property estimates** (`OilState`).
8. **Vapor pressure** ($P_v(T)$) via Antoine for fuel oils and `thermo` / Lee-Kesler $P_{sat}$ for defined hydrocarbons & pseudocomponents.
9. **Oil compressibility & acoustics** (bulk modulus $K(T, P)$, isothermal compressibility $\kappa_T = 1/K$, and approximate acoustic velocity $c \approx \sqrt{K/\rho}$).

It also includes **Refutas oil blending**, **sensible enthalpy $\leftrightarrow$ temperature inversion**, **thermal conductivity & Prandtl number**, and **unit conversions** (`°C/K/°F`, `bar/Pa/psi`, `API/SG`, `cSt/m²/s/SUS`).

OilProps ships as a platform-independent Python wheel (`py3-none-any.whl`).
Continuous integration is configured for Python 3.10–3.13 on Windows and Linux.

Model limits
------------

* Every built-in density, viscosity anchor, heat capacity, slope, Antoine
  coefficient, Barus coefficient, conductivity and bulk modulus parameter is
  an **estimate**. This also applies to defaults and empirical estimator
  coefficients in `presets.py`. No supplier grade or batch is implied.
* For presets and custom grades, atmospheric density uses
  `rho15 / (1 + beta * (T_C - 15))`. Presets use the same density-based
  beta estimator as custom oils. This approximation does not implement
  ISO 91-1 or API MPMS 11.1. Pressure corrections are estimates.
* The acoustic velocity estimate uses the isothermal bulk modulus. For
  sound propagation calculations, use an isentropic bulk modulus appropriate
  to the fluid and operating conditions.
* OilProps applies computational screening limits of 0–200 °C and
  `0 < P <= 200` bar absolute to oil grades, blends and pseudocomponents.
  The usable range for a specific oil may be narrower because of its pour
  point, thermal stability or the accuracy of the selected model.
  Grades with measured viscosity anchors outside this interval can still
  be fitted with the standalone Walther functions. Outside the two anchor
  temperatures, results are extrapolations. The Walther upper limit
  (default 1,000,000 cSt) now raises `ValueError` instead of clipping.
* Liquid state calls reject pressures at or below the estimated vapor
  pressure. Antoine estimates for grades are rough screens. Pure species
  and mixtures also require a liquid phase from `thermo`. Mixtures use
  a Raoult bubble pressure screen and exclude temperatures outside known
  pure component melting and critical bounds. This conservative check can
  exclude real blends with freezing point depression. Atmospheric reference
  fields can describe hypothetical liquids when only the compressed state
  is liquid.
* Mixture dynamic viscosity uses the mole-fraction weighted geometric mean
  of pure liquid viscosities at the requested pressure. Pressure response
  depends on the component models. No excess viscosity term is fitted.
* Cuts use [Twu (1985)](https://doi.org/10.1021/i200031a064) through
  [chemicals](https://chemicals.readthedocs.io/chemicals.viscosity.html#chemicals.viscosity.Twu_1985)
  with the 60 F density and supplied or inferred boiling point, followed
  by a Lucas pressure correction normalized at atmospheric pressure.
  Heat capacity and thermal conductivity for cuts are estimates.

Reference checks
----------------

Signed error is 100 times (prediction / reference - 1). Results below used
`thermo 0.6.1` and `chemicals 1.5.2`. Run
`python -m pytest tests/test_validation.py` to check the tolerances.

| Property | Temperature (°C) | Reference | OilProps | Error |
|---|---:|---:|---:|---:|
| Dodecane vapor pressure (bar) | 150 | 0.152431 | 0.152420 | -0.0074% |
| Dodecane vapor pressure (bar) | 180 | 0.391671 | 0.391683 | +0.0031% |
| Dodecane vapor pressure (bar) | 200 | 0.676443 | 0.676350 | -0.0137% |
| Dodecane liquid heat capacity (J/mol/K) | 25 | 376.00 | 376.83 | +0.22% |
| Shell Heat Transfer Oil S2 viscosity (cSt) | 200 | 1.40 | 1.3583 | -2.98% |

Dodecane references come from the NIST WebBook
[Antoine fit](https://webbook.nist.gov/cgi/cbook.cgi?ID=C112403&Mask=4)
and [Trejo et al. liquid heat capacity](https://webbook.nist.gov/cgi/cbook.cgi?ID=C112403&Mask=2).
The [Shell data sheet, section 9](https://www.epc.shell.com/DocumentManagement/BlobDocumentDownload?DocId=72789921)
gives 29 and 5.1 cSt at 40 and 100 °C. Only those two points enter
the Walther fit. The 200 °C point tests extrapolation.

These checks cover specific properties only. The Twu worked example in
the tests verifies conversion of units. The generic fuel presets, mixture
pressure response and inferred cuts still need matched laboratory data.

Installation
------------

Install the latest release with `pip`:

```bash
pip install oilprops
```

For local editable development including test and packaging tools:

```bash
pip install -e ".[dev]"
```

**Dependencies**:

- Python `>=3.10`
- `thermo>=0.4.0`
- `chemicals>=1.3.0`
- `numpy>=1.23.0`

Documentation
-------------

The `oilprops` package has four functional modules.

| Module                      | Purpose                                                                                                                                                                                                                    |
| :-------------------------- | :------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `oilprops.presets`        | `OilGradeSpec`, built-in presets (`hfo`, `hfo_180`, `ldo`, `diesel`, `kerosene`), `create_custom_oil`, `from_api_gravity`                                                                                  |
| `oilprops.properties`     | `OilState`, two-point Walther fitting and charts (`fit_astm_d341`, `generate_viscosity_temp_table`, `solve_temp_for_viscosity`), `blend_oils`, scalar `get_*` functions, enthalpy inversion                                |
| `oilprops.thermo_adapter` | ChEDL `thermo` / `chemicals` wrapper for pure hydrocarbons, mixtures, and Kesler-Lee pseudocomponents (`evaluate_hydrocarbon`, `evaluate_mixture`, `characterize_pseudocomponent`, `evaluate_pseudocomponent`) |
| `oilprops.units`          | Physical constants (`ATM_BAR`, `WATER_REF_60F_KG_M3`) and unit converters (`c_to_k`, `bar_to_pa`, `api_to_sg`, `cst_to_sus`, etc.)                                                                             |

All public symbols are re-exported directly from the top-level `oilprops` namespace.

Getting Started - Model Interface
------------------------------------

The model interface exposes explicit grade specifications (`OilGradeSpec`), full
multi-property state objects (`OilState`), viscosity–temperature chart tables, Refutas
blending, and ChEDL equation-of-state / pseudocomponent characterization:

```python
from oilprops import (
    characterize_pseudocomponent,
    create_custom_oil,
    evaluate_hydrocarbon,
    evaluate_mixture,
    evaluate_pseudocomponent,
    fit_astm_d341,
    generate_viscosity_temp_table,
    get_oil_properties,
    blend_oils,
    pseudocomponent_to_oil_spec,
)

# 1. Define a custom fuel oil using illustrative laboratory inputs
custom_oil = create_custom_oil(
    name="Marine Intermediate Fuel",
    rho_15_kg_m3=940.0,
    visc_t1_c=50.0,
    visc_1_cst=180.0,
    visc_t2_c=100.0,
    visc_2_cst=16.5,
)
state = get_oil_properties(custom_oil, temp_c=80.0, pressure_bar=25.0)
print(state.density_kg_m3, state.dynamic_viscosity_cp, state.bulk_modulus_bar)

# 2. Fit a two-point Walther curve and generate a viscosity-temperature chart
coeffs = fit_astm_d341(50.0, 380.0, 100.0, 25.0)
chart = generate_viscosity_temp_table("hfo", t_min_c=40.0, t_max_c=140.0, step_c=20.0)
for row in chart:
    print(f"{row.temp_c:5.1f} °C -> {row.kinematic_viscosity_cst:7.2f} cSt (Walther Y={row.walther_y:.4f})")

# 3. Blend two petroleum oils via Refutas VBN
blended = blend_oils([("hfo", 0.70), ("diesel", 0.30)], basis="mass")
print(get_oil_properties(blended, temp_c=50.0).kinematic_viscosity_cst)

# 4. Evaluate defined hydrocarbons, mixtures, and petroleum pseudocomponents via ChEDL
dodecane = evaluate_hydrocarbon("dodecane", temp_c=60.0, pressure_bar=50.0)
hydro_mix = evaluate_mixture(["decane", "hexadecane"], [0.5, 0.5], temp_c=60.0, pressure_bar=50.0)
cut = characterize_pseudocomponent(name="Heavy Gas Oil", mw_g_mol=310.0, sg_60=0.88)
cut_state = evaluate_pseudocomponent(cut, temp_c=90.0, pressure_bar=30.0)
fast_spec = pseudocomponent_to_oil_spec(cut)
```

Getting Started - Simple Interface
----------------------------------

For quick estimates, one-line preset evaluations, or direct scalar calls:

```python
from oilprops import (
    cst_to_sus,
    get_api_gravity,
    get_bulk_modulus,
    get_compressibility,
    get_density,
    get_dynamic_viscosity,
    get_enthalpy,
    get_kinematic_viscosity,
    get_oil_properties,
    get_specific_gravity,
    get_temperature_from_enthalpy,
    get_vapor_pressure,
    solve_temp_for_viscosity,
)

# Full property snapshot for HFO 380 at 80 °C, 16 bar
hfo = get_oil_properties("hfo", temp_c=80.0, pressure_bar=16.0)
print(hfo.density_kg_m3, hfo.kinematic_viscosity_cst, hfo.vapor_pressure_pa, hfo.compressibility_pa_inv)

# Direct scalar queries
rho = get_density("diesel", temp_c=40.0, pressure_bar=10.0)          # kg/m³
nu = get_kinematic_viscosity("hfo", temp_c=50.0)                     # cSt
mu = get_dynamic_viscosity("hfo", temp_c=80.0, pressure_bar=50.0)    # Pa·s
pv = get_vapor_pressure("diesel", temp_c=100.0)                      # Pa
k_mod = get_bulk_modulus("ldo", temp_c=25.0, pressure_bar=20.0)      # Pa
kappa = get_compressibility("ldo", temp_c=25.0, pressure_bar=20.0)   # Pa⁻¹
sg = get_specific_gravity("hfo", temp_c=60.0)                        # -
api = get_api_gravity("hfo")                                         # °API

# Required preheat temperature for HFO 380 to reach 15 cSt
t_heat = solve_temp_for_viscosity("hfo", target_nu_cst=15.0)

# Enthalpy <-> temperature inversion and Saybolt conversion
h_kj = get_enthalpy("hfo", temp_c=95.0)
t_c = get_temperature_from_enthalpy("hfo", h_kj)
sus = cst_to_sus(nu)
```

Latest source code
------------------

The latest source code can be cloned and verified locally:

```bash
git clone https://github.com/WarLord0401/oilprops.git
cd oilprops
python -m pip install -e ".[dev]"
pytest -v
python -m build
```

Bug reports
-----------

To report a bug, numerical discrepancy, or feature request, please open an issue at [https://github.com/WarLord0401/oilprops/issues](https://github.com/WarLord0401/oilprops/issues) including:

- Your Python version and OS (`python --version`)
- Installed `oilprops`, `thermo`, `chemicals`, and `numpy` versions
- A minimal reproducible snippet showing the oil specification, $(T, P)$ inputs, observed output, and expected physical value.

License information
-------------------

OilProps is MIT licensed. See [LICENSE](LICENSE) for the full text.

```text
Copyright (c) 2026 Kanishk Teotia
Permission is hereby granted, free of charge, to any person obtaining a copy of
this software under the terms of the MIT License.
```

Citation
--------

To cite OilProps in publications, technical reports, or engineering deliverables, please use (also available via [CITATION.cff](CITATION.cff)):

```bibtex
@software{oilprops,
  author = {Kanishk Teotia},
  title = {OilProps: Petroleum Oil Thermophysical and PVT Property Library in Python},
  year = {2026},
  url = {https://github.com/WarLord0401/oilprops}
}
```

### Upstream Libraries & Standards Acknowledgments

When using `oilprops.thermo_adapter` or publishing academic work, please also consider citing the upstream open-source libraries and correlations OilProps builds upon:

- **Thermo (ChEDL)**: Caleb Bell and Contributors (2016–2024). *Thermo: Chemical properties component of Chemical Engineering Design Library (ChEDL)*. [https://github.com/CalebBell/thermo](https://github.com/CalebBell/thermo)
- **Chemicals (ChEDL)**: Caleb Bell, Yoel Rene Cortes-Pena, and Contributors (2016–2025). *Chemicals: Chemical properties component of Chemical Engineering Design Library (ChEDL)*. [https://github.com/CalebBell/chemicals](https://github.com/CalebBell/chemicals)
- **NumPy**: Harris, C. R., et al. (2020). *Array programming with NumPy*. Nature, 585, 357–362.
- **Standards & Correlations**: simplified Walther viscosity–temperature fit based on ASTM D341, Refutas viscosity blending, Barus pressure-viscosity, Kesler–Lee (1976) petroleum characterization, and Hankinson–Thomson COSTALD (1979/1982).
