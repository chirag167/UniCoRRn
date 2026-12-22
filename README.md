# UniCoRRn

A universal **R**eaction **R**ate converter. UniCoRRn defines X, a generic reaction-rate XML format built on [xmlcoll](https://xmlcoll.readthedocs.io), and converts a lab's instance of it (e.g. X(TAMU)) into other formats used by nuclear astrophysics codes. Currently supported: X -> [Webnucleo](https://webnucleo.readthedocs.io) reaction XML, X -> [REACLIB](https://reaclib.jinaweb.org), and X -> [STARLIB](https://starlib.github.io/Rate-Library/).

The idea: put your measured rate(T9) into X once, then convert that same file into whichever downstream format you need (Webnucleo, Reaclib and STARLIB now; PRISM, FRUITY planned) without re-entering the data. The Python package is imported as `unicorrn` (lowercase, per Python convention).

## Setup

Requires Python 3 (developed and tested with Python 3.12).

```bash
git clone https://github.com/chirag167/UniCoRRn.git
cd UniCoRRn
python3.12 -m venv venv
./venv/bin/python -m pip install -r requirements.txt
```

All commands below run scripts with `./venv/bin/python`, so you don't need to activate the venv. There's also nothing to `pip install` for UniCoRRn itself: the scripts load the `unicorrn` package straight from `src/`.

`pynucastro` is required: every converter computes each reaction's Q-value from the AME2020 mass excesses it ships with (see "Q-values" below). `xml_to_reaclib.py --validate` also uses its REACLIB reader.

To run the tests:

```bash
./venv/bin/python -m pytest tests
```

The `venv/` folder is not committed (it's in `.gitignore`). If you move or rename the repo folder after creating it, the venv's scripts (e.g. `venv/bin/pip`) stop working because they store the venv's original path. Delete `venv/` and repeat the last two setup commands to rebuild it.

## Pipeline

```
                                                     --[convert_to_webnucleo.py]--> webnucleo XML
your_rate.csv --[csv_to_xml.py]--> X(TAMU) XML  <----[xml_to_reaclib.py]------> REACLIB text
                                                     --[xml_to_starlib.py]------> STARLIB text
```

`examples/build_example.py` is not part of this pipeline — it's a fixed demo/regression check for `src/unicorrn/reaction.py` and doesn't take real data.

## Step 1: the input CSV

The files in `data/` are fabricated test data, not real rates (see `data/README.md`).

One CSV file = **one reaction's rate table only**. Reactants, products, and all metadata (source, evaluator, date, status, STARLIB flag) are *not* read from the CSV — they're passed as command-line flags when you run `csv_to_xml.py`. This keeps the CSV to just the numbers you actually measured.

**If you have multiple reactions, you need one CSV per reaction** (see "Multiple reactions" below for how they combine into a single X(TAMU) file).

Format: a header row naming the columns, then one row per T9 grid point.

| Column | Required? | Meaning |
|---|---|---|
| `t9` | required | temperature in units of 10^9 K |
| `value` or `rate` | required (either name works) | the reaction rate at that `t9` |
| `sigma_low` | optional | lower uncertainty bound on the rate |
| `sigma_high` | optional | upper uncertainty bound on the rate |

Notes:
- Column order doesn't matter; column *names* (case-insensitive) do.
- Blank lines and lines starting with `#` are ignored — use `#` for a comment/provenance line at the top of the file.
- Default delimiter is comma; pass `--delimiter` to `csv_to_xml.py` if your file uses something else (e.g. whitespace or tabs).
- If `sigma_low`/`sigma_high` are omitted entirely, or a cell is left blank, they come through as absent (not zero) — the converters treat that as "no uncertainty reported," not "uncertainty is zero."

Example (the first rows of `data/c12_pg_n13_rate.csv`):

```
# FABRICATED numbers, for testing only -- not a real measured rate.
t9,value,sigma_low,sigma_high
0.010,1.102e-19,9.195e-20,1.322e-19
0.015,2.432e-16,2.029e-16,2.915e-16
0.020,3.065e-14,2.558e-14,3.672e-14
```

A file with no uncertainty columns is also valid (`data/o16_ag_ne20_rate.csv`):

```
t9,value
0.010,2.721e-69
0.015,2.640e-59
```

**How many points?** Webnucleo takes any table as it is. The REACLIB and STARLIB converters fit a curve to the table (Step 4), which needs at least 5 points and works better with more: about 17 or more lets the fit use everything it has.

## Step 2: CSV -> X(TAMU)

```bash
./venv/bin/python csv_to_xml.py <rate_file.csv> <reaction_name> \
  --reactants <r1,r2> --products <p1,p2> \
  [--source "<text>"] [--evaluator "<name>"] [--date <YYYY-MM-DD>] \
  [--status <recommended|upper_limit|placeholder|...>] \
  [--starlib-flag <v|w|g>] \
  [--delimiter <char>] [--lab <lab tag, default TAMU>] \
  -o <output.xml> [--append] [--validate]
```

| Argument | Meaning |
|---|---|
| `rate_file` | the CSV described above |
| `name` | a unique item name for this reaction, e.g. `c12_pg_n13` — must be unique within the output file |
| `--reactants` / `--products` | comma-separated species names, e.g. `c12,p` / `n13,gamma` (your own naming — X(TAMU) doesn't enforce a convention) |
| `--source`, `--evaluator`, `--date`, `--status` | free-text provenance metadata (all optional) |
| `--starlib-flag` | STARLIB's flag column: `v` (reverse rate from detailed balance), `w` (weak interaction) or `g` (gamma-ray transition); omit for an ordinary reaction (blank). Only used by `xml_to_starlib.py` |
| `-o, --output` | the X(TAMU) XML file to write |
| `--append` | add this reaction into an existing file at `-o` instead of overwriting it — this is how you combine reactions (see below) |
| `--validate` | check the result against xmlcoll's real schema (needs network access, since the schema imports a types file by URL) |

### Multiple reactions in one X(TAMU) file

Run the command once per reaction/CSV, reusing the same `-o` file with `--append` from the second call onward:

```bash
./venv/bin/python csv_to_xml.py data/c12_pg_n13_rate.csv c12_pg_n13 \
  --reactants c12,p --products n13,gamma \
  --source "TAMU placeholder run" --evaluator "C. Rathi" \
  --date 2026-09-03 --status placeholder \
  -o data/cli_test.xml --validate

./venv/bin/python csv_to_xml.py data/o16_ag_ne20_rate.csv o16_ag_ne20 \
  --reactants o16,he4 --products ne20,gamma \
  --status placeholder \
  -o data/cli_test.xml --append --validate
```

`data/cli_test.xml` now holds both reactions as separate items in one xmlcoll collection. Trying to `--append` a `name` that already exists in the file is an error (rename the reaction or fix the duplicate).

If a table has fewer than 5 points, `csv_to_xml.py` warns that the REACLIB and STARLIB converters will skip that reaction. The X file is still written and the exit status stays 0, since Webnucleo can use it.

That is everything the tool asks for. There is no Q-value option and no fitting input: every converter computes Q itself (see "Q-values" below), and the REACLIB fit is built automatically (Step 4).

X files written by earlier versions contain `mechanism` entries from the old `--mechanisms` option. They are ignored, with a one-line note.

## Q-values

All three converters compute each reaction's Q-value from AME2020 atomic mass excesses (shipped with pynucastro): Q = Σ mass excess(reactants) − Σ mass excess(products). Names are read the same way as for REACLIB (see Step 4, point 1), and photons (`gamma`/`g`/`photon`, any case) count as massless. A reaction whose Q can't be computed — a name that can't be translated, a nuclide with no AME2020 mass, or nuclides that don't conserve Z and A (e.g. a reaction involving electrons or neutrinos) — is skipped with an error by every converter; the rest of the file still converts and the script exits with status 1.

## Step 3: X(TAMU) -> Webnucleo

```bash
./venv/bin/python convert_to_webnucleo.py <x_tamu_file.xml> -o <output.xml> [--validate]
```

This reads *every* reaction item in the X(TAMU) file and writes them all into one webnucleo `reaction_data` XML file, using `wnutils`' own `Reaction`/`New_Xml` classes (no hand-built XML), then (with `--validate`) checks the result against libnucnet's real `reaction_data` schema offline.

```bash
./venv/bin/python convert_to_webnucleo.py data/cli_test.xml -o WebNucleo/webnucleo_reac.xml --validate
```

A few things happen automatically that are worth knowing about:

1. **Species names are translated** to webnucleo's nuclide-name convention (element symbol + mass number). Common shorthand is mapped automatically: `p`->`h1`, `d`->`h2`, `t`->`h3`, `a`/`alpha`->`he4`, `n`->`n1`, `g`->`gamma`, `e-`->`electron`, `e+`->`positron`. Anything else (e.g. `c12`, `ne20`) passes through unchanged — so use webnucleo-style names directly in `--reactants`/`--products` if you'd rather skip the alias table.
2. **Uncertainty is not carried over.** Webnucleo's native rate-table type only stores `(t9, rate, sef)` — there's no field for `sigma_low`/`sigma_high`. If your X(TAMU) reaction has uncertainties, the converter prints a warning and folds a note into the webnucleo file's `<source>` text, but the numbers themselves only remain machine-readable in the original X(TAMU) file. Keep that file as your record of uncertainty.
3. **The Q-value goes into `<source>`** as `Q = … MeV (AME2020)`, computed as described under "Q-values". A reaction whose Q can't be computed is skipped and the script exits with status 1.

## Step 4: X(TAMU) -> Reaclib

```bash
./venv/bin/python xml_to_reaclib.py <x_tamu_file.xml> -o <output.reaclib> [--label <4-char>] [--validate]
```

```bash
./venv/bin/python xml_to_reaclib.py data/cli_test.xml -o Reaclib/reaclib_test.reaclib --validate
```

Unlike Webnucleo (which can hold your rate table directly), REACLIB's format only stores a fitted formula per reaction — there's no tabulated-rate option at all. A REACLIB rate is a sum of "sets", each an exponential with 7 coefficients. So this conversion is a genuine **fit**, not a reshape. The fit is built automatically from your table and the reactants; you supply nothing else.

**How the fit is built.** It uses the physically-constrained set forms of Cyburt et al. (2010, the JINA REACLIB database paper, Table 1):

- **One non-resonant set** (REACLIB flag `n`), always present. Its form follows from the reactants: *charge-induced* if both are charged (three coefficients are fixed by the charges and reduced mass), *neutron-induced* if one is a neutron (the neutron's orbital angular momentum l can't be known from the names, so l = 0, 1 and 2 are each tried and the best is kept). Four coefficients are fitted.
- **Zero to six resonance-shaped sets** (flag `r`). Each has the shape of a narrow resonance, and two numbers are fitted: its strength and its **resonance energy**. The resonance energies are therefore *inferred from your table*.

The fit tries the smallest candidate first — the non-resonant set alone (4 fitted coefficients), then with 1, 2, … 6 resonance sets (6, 8, … 16 coefficients) — and keeps the first one whose largest deviation from your table is within 5%, REACLIB's own accuracy target. A candidate is only used if the table has more points than the candidate has fitted coefficients; otherwise the curve could pass through every point exactly and tell you nothing.

**Inferred resonance energies are fit results, not measurements.** On real rates they often land on known resonances (a test on rates from the STARLIB library recovered, for example, the 0.600 MeV resonance in 17F(p,γ)18Ne as 0.597 MeV), but a resonance set can also be just a term that helps the curve follow the data. The converter prints them, and writes them, with every set's coefficients and the fit's largest deviation, to `<output>.fit.json` next to the REACLIB file.

A few behaviors worth knowing about:

1. **Names are translated to REACLIB's spelling.** Case is ignored, and these shorthands are mapped: `a`/`alpha`/`he4` -> `he4`, `p`/`h1` -> `p`, `n`/`n1` -> `n`, `d`/`h2` -> `d`, `t`/`h3` -> `t`. Any other name must be an element symbol plus mass number (e.g. `C12` -> `c12`). A reaction with a name that can't be translated (e.g. `12c`, `C-12`) is skipped with an error. The X file keeps your names as typed; only the REACLIB output is translated.
2. **Only 2-reactant reactions are supported** (REACLIB chapters 4, 5, 6, 7). The set forms describe two-body entrance-channel physics; 1- or 3-reactant reactions (e.g. decays, triple-alpha) aren't implemented yet and are skipped with an error rather than silently mishandled.
3. **Emitted photons are dropped from the product list, not translated.** REACLIB doesn't track a photon as a nuclide token at all — `c12(p,g)n13` is chapter 4 with tokens `[c12, p, n13]`, not chapter 5 with an explicit `gamma`/`g` product. The converter strips `gamma`/`g`/`photon` (any case) from products before computing the chapter and writing the file.
4. **A table needs at least 5 points.** The smallest candidate fits 4 coefficients, so a table with 4 points or fewer can't be fitted meaningfully. Such a reaction is skipped with an error and the script exits with status 1.
5. **Fits that miss the 5% target are flagged, not hidden or rejected.** If no usable candidate is within 5%, the one with the smallest deviation is written, with a `DEVIATION` warning on stderr — mirroring REACLIB's own "deviations list" practice (exit status stays 0). This happens when the table is too short for enough resonance sets, or when the rate has a shape these sets don't describe well (rates of endothermic reactions are a known weak spot).
6. **Larger tables give better fits.** Each resonance set needs 2 more points. A table of 17 or more points lets the fit use all six.
7. **The Q-value is computed** from AME2020 masses (see "Q-values").
8. **`--validate`** reads the output back with pynucastro's real `ReacLibLibrary` reader and cross-checks its evaluated rate against this converter's own in-memory fit at the lowest, middle and highest T9 of each table — confirming the ASCII serialization round-trips correctly (not re-checking fit quality, which is reported separately per point 5).

## Step 5: X(TAMU) -> STARLIB

```bash
./venv/bin/python xml_to_starlib.py <x_tamu_file.xml> -o <output.starlib> --label <4-char> [--extra-fu <f.u.>] [--validate]
```

```bash
./venv/bin/python xml_to_starlib.py data/cli_test.xml -o StarLib/starlib_test.starlib --label tamu --validate
```

[STARLIB](https://starlib.github.io/Rate-Library/) (Sallaska et al. 2013, ApJS 207, 18) stores each reaction as a table rather than a fit: one header line, then the rate and its **factor uncertainty** (f.u.) on a fixed grid of 60 temperatures from T9 = 0.001 to 10. Rates are treated as lognormal: the rate column is the recommended (median) rate and f.u. = exp(σ). It's the only target that keeps your uncertainties.

| Argument | Meaning |
|---|---|
| `--label` | **required.** STARLIB's 4-character reference label. A longer label is cut to its first 4 characters, with a warning |
| `--extra-fu` | the f.u. used where your data can't give one: grid points outside your measured range, and points that depend on rows without both `sigma_low` and `sigma_high`. Must be ≥ 1; default 10 (STARLIB's own value for rates without experimental information) |
| `--validate` | re-read the written file with a separate column-position parser and check every entry: 70-character headers, every field in its column, 60 rows on the exact STARLIB grid, and the text identical to what was computed |

How each reaction is converted:

1. **Inside your measured T9 range**, the rate is interpolated linearly in log(rate) vs log(T9) between your neighbouring points. `sigma_low` and `sigma_high` are interpolated the same way, and f.u. = √(high / low). The rate column keeps your measured value (it is *not* replaced by √(low·high)).
2. **Missing uncertainties.** If a reaction has no `sigma_low`/`sigma_high` at all, every grid point gets `--extra-fu` and a warning says so (exit status stays 0). If only some rows have both bounds, any grid point that depends on a row without both gets `--extra-fu`, again with a warning.
3. **Outside your measured range**, the rate comes from the reaction's automatic REACLIB fit (Step 4); the f.u. there is `--extra-fu`. The converter says how many grid points were extrapolated, and warns when the fit it used contains inferred resonance sets, since those are fit results and extrapolating them deserves care (exit status stays 0). If that fit misses REACLIB's 5% target (`DEVIATION`), the reaction is still written, with a warning, and the script exits with status 1. The fits used are written to `<output>.fit.json`; no report is written if no reaction needed extrapolating.
4. **Very small and very large values.** STARLIB's format only has 2-digit exponents. A rate below 1e-99 is written as `0.000E+00` with f.u. `1.000E+00`, exactly as the STARLIB library itself does. A value of 1e100 or more (only possible from a bad extrapolation) is clamped to `9.999E+99` with an `OVERFLOW` warning, and the script exits with status 1.
5. **Header.** Chapter as in REACLIB; names translated as for REACLIB (Step 4, point 1), photons dropped; reactants and products each sorted by mass number, then charge, as in the STARLIB library (`12C(p,γ)13N` is written `p  c12  n13`); flag from `--starlib-flag` (blank if not set); Q-value computed (see "Q-values"). Layout (1-based columns): chapter 1–2, six right-aligned 5-character nuclide fields 6–35, label 44–47 (right-aligned), flag 48, Q-value 53–64, padded to 70 characters. This was checked against the published library file `starlib_v610_120222.dat`.
6. **Bad tables are skipped with an error:** fewer than 5 points (as in Step 4), a non-positive T9, rate or bound, a repeated T9, or `sigma_low` > `sigma_high` (none can be put on a log scale or turned into an f.u.).

## Output conventions in this repo

- `data/` — input CSVs and X(TAMU) XML files (the bundled ones are fabricated; see `data/README.md`)
- `tests/` — pytest tests
- `WebNucleo/` — converted webnucleo XML files (point `convert_to_webnucleo.py -o` here directly)
- `Reaclib/` — converted REACLIB text files (point `xml_to_reaclib.py -o` here directly), each with its `.fit.json` fit report
- `StarLib/` — converted STARLIB text files (point `xml_to_starlib.py -o` here directly)

## Files

| File | Role |
|---|---|
| `src/unicorrn/reaction.py` | shared read/write logic (`build_reaction_item`, `read_reaction_item`) all CLI scripts build on |
| `src/unicorrn/reaclib_fit.py` | REACLIB chapter lookup, name translation, and the automatic fit (non-resonant set plus inferred resonance sets) |
| `src/unicorrn/qvalue.py` | Q-values from AME2020 mass excesses, used by every converter |
| `src/unicorrn/starlib.py` | STARLIB grid, interpolation, number/header formatting, and the reader used by `--validate` |
| `csv_to_xml.py` | CLI: CSV -> X(TAMU) XML |
| `convert_to_webnucleo.py` | CLI: X(TAMU) XML -> webnucleo `reaction_data` XML |
| `xml_to_reaclib.py` | CLI: X(TAMU) XML -> REACLIB text |
| `xml_to_starlib.py` | CLI: X(TAMU) XML -> STARLIB text |
| `examples/build_example.py` | fixed demo/regression check, not part of the real pipeline |
| `tests/` | pytest tests (REACLIB name translation, automatic fit, Q-values, STARLIB conversion) |
