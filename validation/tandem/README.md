# Tandem reference data

The files `JV_Top_and_ bottom_subcell.csv` and `JV_tandem_interpolated.txt` are unchanged numerical exports of stages 6 and 7 from [SCAPS-1D Simulation Data: CsSnBr3/Si Tandem Solar Cell](https://data.mendeley.com/datasets/v8jhf7r6tf/1), Mendeley Data v1, 8 January 2026, [DOI 10.17632/v8jhf7r6tf.1](https://doi.org/10.17632/v8jhf7r6tf.1), distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The authors are Ezequiel Paz Totolhua, Mario Moreno Moreno, Alfredo Morales Sánchez, Luis Hernández Martínez, Gabriel Omar Mendoza Conde, Zaira Jocelyn Hernández Simón, Jesús Carrillo López, Javier Flores Méndez and Jose Alberto Luna Lopez.

| Original file | SHA-256 |
|---|---|
| `JV_Top_and_ bottom_subcell.csv` | `41598b2ebc8f7f1b7c32ad722211ade9a085dc0fea75dea1e001fc8c6074d03b` |
| `JV_tandem_interpolated.txt` | `22c5002f5b42f006af8410a9276ff36df66806a2a53afdabee5075a994085dbc` |

The validation driver changes signs and units in memory to match HelioLoop. The [series assembly test](../../TANDEM.md) compares numerical simulations, with no claim of experimental validation. From the repository root, run `python -m validation.tandem.check`. A failed acceptance criterion gives exit code 1.
