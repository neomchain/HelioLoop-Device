# Optical model and validation

## Verification criteria

The optical tests use fixed inputs. The analytical slab and reversed-stack checks require relative errors below 10⁻¹². The ASTM G173 integrals must agree within 0.1 W/m² of 1347.93, 1000.37 and 900.14 W/m² over 280–4000 nm. Per-wavelength closure must be within 2 × 10⁻¹³ for the standard-spectrum silicon test. Independent thin-film reference values for two absorbing films between air half-spaces are compared with absolute tolerance 2 × 10⁻¹¹ for both polarizations, including absorption in each film. Re-run with `python -m pytest -q tests/test_optics.py`.
