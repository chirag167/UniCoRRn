# data/ — fabricated test data

**Every file in this folder is FAKE.** The rate tables, mechanisms, and
Q-values were made up to exercise the code. They are not measured or
evaluated reaction rates and must not be used for science.

| File | What it is |
|---|---|
| `c12_pg_n13_rate.csv` | fabricated 6-point rate table, with uncertainties |
| `o16_ag_ne20_rate.csv` | fabricated 4-point rate table, no uncertainties |
| `mechanisms_c12.json`, `mechanisms_o16.json` | made-up mechanism lists (the two files are identical) |
| `cli_test.xml` | X(TAMU) file built from the files above by the README's example commands |

`o16_ag_ne20` deliberately stays underdetermined for the REACLIB fit (4 points,
5 floated coefficients), so `xml_to_reaclib.py` prints an `UNDERDETERMINED`
warning and exits with status 1 when run on `cli_test.xml`.
