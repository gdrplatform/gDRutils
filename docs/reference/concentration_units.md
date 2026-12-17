# Concentration units

Helpers for the unit of a drug concentration: the spelling table, the
family of a unit and the conversion between molar units.

## Usage

``` r
normalize_unit(x)

unit_family(unit)

unit_to_uM_factor(unit)

get_default_concentration_unit()

format_unit(unit, plotmath = FALSE)

convert_concentration(x, from, to = get_default_concentration_unit())
```

## Arguments

- x:

  `character` vector of unit spellings (`normalize_unit()`) or `numeric`
  vector of concentrations (`convert_concentration()`).

- unit:

  `character` vector of units (any spelling that `normalize_unit()`
  accepts).

- plotmath:

  `logical`, whether `format_unit()` returns an `expression` vector for
  plotmath instead of `character` text. Defaults to `FALSE`.

- from, to:

  `character`, the unit of `x` and the unit to convert to; length one,
  or as long as `x`. `to` is `get_default_concentration_unit()` when it
  is not given.

## Value

`normalize_unit()`: `character` vector of canonical units.
`unit_family()`: `character` vector, `"molar"` or `"mass"`.
`unit_to_uM_factor()`: `numeric` vector, the factor that takes the unit
to uM, `NA` for a mass concentration. `convert_concentration()`:
`numeric` vector, `x` in the unit `to`.
`get_default_concentration_unit()`: the default unit, a string.
`format_unit()`: `character` vector of the length of `unit`, or with
`plotmath = TRUE` an `expression` vector of that length.

## Details

The units that gDRutils knows are

- molar: `M`, `mM`, `uM`, `nM`, `pM`, `fM`, with the factors to `uM`
  1e6, 1e3, 1, 1e-3, 1e-6 and 1e-9;

- mass concentration: `g/mL`, `mg/mL`, `ug/mL`, `ng/mL`, `pg/mL`. They
  have no factor and are never converted.

`normalize_unit()` maps a spelling to the canonical unit. The micro sign
(U+00B5), the Greek mu (U+03BC), `um`, `UM` and `microM` all give `uM`;
`nm`, `NM` and `nanoM` give `nM`, and so on for `pM` and `fM`; the
spellings `mol/L`, `mmol/L`, `umol/L` and the like, and `ml` for `mL`,
are accepted. Surrounding white space is ignored. Case matters for `M`
and `mM`: `m`, `mm` and `MM` are refused, because they could be a metre,
a millimetre or a millimolar. A string that is not a known spelling, an
empty string and `NA` are an error that lists the known units.

`get_default_concentration_unit()` is the one default unit of the
package: the unit that
[`get_drug_units()`](https://gdrplatform.github.io/gDRutils/reference/drug_units.md)
assumes for a drug with no recorded unit, and the unit that
`convert_concentration()` converts to when `to` is not given.

`format_unit()` gives the text of a unit as it is shown on an axis, in a
legend or in a table: the canonical spelling with the prefix `u` written
as the micro sign (U+00B5), so that `uM` and `ug/mL` are shown with the
micro sign in place of the `u`; every other unit is shown as it is. It
is the one rule of the gDR packages for the micro sign. Any spelling
that `normalize_unit()` accepts is read first, so `"UM"` and the Greek
mu give the same text, and a missing value gives a missing value. With
`plotmath = TRUE` the result is an `expression` vector with one element
per unit, to be drawn by plotmath: the prefix is the symbol `mu`
followed by the rest of the unit as a string (`mu * "M"`), and every
other unit is a string.

`convert_concentration()` converts between molar units only. A mass
concentration, or an unknown unit, on either side is an error. A value
that a user typed (a decimal number with at most 15 significant digits)
is converted to the double nearest to the exact decimal result, so that
`1.2e-9` M gives the number `1.2e-3` uM and converting back gives
`1.2e-9` with [`identical()`](https://rdrr.io/r/base/identical.html).
This holds when the last significant digit of the value and of the
result is at a decimal place between 1e-22 and 1e22: a value with 15
digits needs a magnitude of at least 1e-8 in both units, a value with
fewer digits reaches lower. Any other value, for example one computed by
a dilution series (`10 / 3^(0:8)`), is converted by one multiplication
or division by a power of ten, which can differ from the original by one
unit in the last place after a round trip: compare such values with a
tolerance.

## Examples

``` r
normalize_unit(c("\u00b5M", "UM", "nm", "mg/ml"))
#> [1] "uM"    "uM"    "nM"    "mg/mL"
unit_family(c("nM", "ug/mL"))
#> [1] "molar" "mass" 
unit_to_uM_factor(c("nM", "mM", "ug/mL"))
#> [1] 1e-03 1e+03    NA
convert_concentration(c(0.5, 10, 1000), from = "nM", to = "uM")
#> [1] 5e-04 1e-02 1e+00
convert_concentration(c(0.5, 10), from = "uM", to = "nM")
#> [1]   500 10000
get_default_concentration_unit()
#> [1] "uM"
format_unit(c("uM", "nM", "ug/mL"))
#> [1] "µM"    "nM"    "µg/mL"
format_unit("uM", plotmath = TRUE)
#> expression(mu * "M")
label <- bquote(Concentration ~ "[" * .(format_unit("nM", plotmath = TRUE)[[1L]]) * "]")
```
