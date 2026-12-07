# What each fixed-name derived column means

These are the columns this package creates under a name of its own,
rather than by suffixing a source column. The registry is kept beside
the suffix registry so that adding a derivation and forgetting to
describe it is one obvious omission rather than a silent one.

## Usage

``` r
eml_fixed_registry()
```

## Value

a named list of `definition`, `unit`, and optionally `number` and
`scale`

## Details

An entry may also carry `scale`, the EML measurement scale, where that
is not `"ratio"`. It is `"nominal"` for a flag or label, `"ordinal"` for
a ranked category and `"interval"` for a quantity with an arbitrary
zero.
