# data/ — fabricated test data

**Every file in this folder is FAKE.** The rate tables were made up to
exercise the code. They are not measured or evaluated reaction rates and
must not be used for science.

| File | What it is |
|---|---|
| `c12_pg_n13_rate.csv` | fabricated 30-point rate table, with uncertainties. Built from a smooth non-resonant curve plus one resonance-shaped term at 0.42 MeV |
| `o16_ag_ne20_rate.csv` | fabricated 30-point rate table, no uncertainties. Built from a smooth curve plus resonance-shaped terms at 0.89 and 2.2 MeV |
| `cli_test.xml` | X(TAMU) file built from the files above by the README's example commands |

Because the tables were built from known terms, they show what the
automatic REACLIB fit does: for `c12_pg_n13` it infers one resonance at
0.420 MeV. For `o16_ag_ne20` it infers 0.890 and 2.200 MeV and also a
third, spurious one near 0.94 MeV, a reminder that inferred resonance
energies are fit results, not measurements.
