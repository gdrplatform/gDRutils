# Get the record of one experiment type

Get the record of one experiment type

## Usage

``` r
get_experiment_type(name)
```

## Arguments

- name:

  string; the name (`"single-agent"`) or the key (`"sa"`) of the type.

## Value

A named list, the record of the type. It holds plain strings, flags and
lists of strings, so it converts to JSON and back. Its fields are

- `schema_version`:

  Integer; the version of the layout of the record.

- `name`, `key`:

  The name of the experiment in a `MultiAssayExperiment` and its short
  key.

- `status`:

  `"live"`, or `"legacy"` for a type that only keeps old objects valid.

- `group`:

  The experiment group, see
  [`get_experiment_groups`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_groups.md).

- `description`:

  Human-readable description.

- `nested_roles`:

  Identifier *roles* (keys of `names(get_default_identifiers())`) that
  index the rows inside each assay cell. A role is mapped to a column
  name by
  [`get_env_identifiers`](https://gdrplatform.github.io/gDRutils/reference/identifiers.md),
  so a record never holds a column name. For a built-in record the roles
  are the `nested_cols` of the first fit profile, with one exception:
  `time-course` lists the concentration and the duration, the roles of
  the cells of `RawTreated`, `Controls` and `LogFoldChange`, while its
  first fit profile (`time-course-standard`) nests the concentration
  only, because `Normalized`, `Averaged` and `Metrics` hold one value
  per time window (the column `period`) and have no duration.

- `layouts`:

  `NULL`, or `attribute`, `values` and `per`: a label that tells apart
  layouts inside one experiment (for combination, the label of
  [`get_combo_layout`](https://gdrplatform.github.io/gDRutils/reference/get_combo_layout.md)).

- `assays`:

  The assays the type has, by stage: `raw`, `controls`, `normalized`,
  `averaged`, `metrics` and `other`.

- `required_assays`:

  The assays the validators demand. A subset of `assays`; a registered
  type must keep the subset rule (an exception can be named in
  `invariant_exceptions`, which no built-in record uses). The built-in
  `time-course` record requires `RawTreated`, `Controls` and
  `LogFoldChange`, the assays
  [`validate_SE`](https://gdrplatform.github.io/gDRutils/reference/validate_SE.md)
  demands of a time-course SE. It also declares `Normalized`, `Averaged`
  and `Metrics`, which the standard pipeline makes; they are not
  required yet, because the stored time-course objects hold only the
  first three, and `validate_SE` validates them when they are present.
  They become required once objects are regenerated.

- `required_metadata`:

  The metadata the validators demand.

- `partner_drug_allowed`:

  May the rows carry a partner drug?

- `fit_profiles`:

  Names of the fit profiles of the type, see
  [`get_fit_profile`](https://gdrplatform.github.io/gDRutils/reference/get_fit_profile.md).
  The `input_assay` of a profile is one of the declared `assays`. The
  first profile is the one the standard fit of the type uses (the record
  of `time-course` lists `time-course-standard`, which reads `Averaged`
  and slices on `normalization_type` and `period`, the window). The
  profiles `time-course` and `time-course-metrics` belong to the legacy
  `fit_SE.timecourse()`, whose `GrowthRates` is no assay of the
  `MultiAssayExperiment`; no record lists them.

- `profiles`:

  `NULL` for a built-in type. For a registered type the bodies of its
  fit profiles as they were when the type was registered, so that a
  stored record is complete.

- `normalizations`:

  The normalizations the type is analysed with, an unnamed list with one
  entry per normalization. An entry has `id` (unique in the record; the
  value of `normalization_type`, for example `"RV"`), `label` (the label
  of an axis), `description`, `requires` (a character vector of the data
  the normalization needs besides the readouts and the controls, for
  example `"cellline_ref_div_time"`, an identifier role where the data
  is an identifier; empty when it needs nothing more), `direction`
  (`"lower_is_stronger"`, `"higher_is_stronger"` or `"none"`: the
  direction of a stronger effect on the scale of the normalization) and
  `unit`, the scale of the normalized value: `"dimensionless"` (a plain
  number, whatever its anchors, which the description states: RV and GR
  are ratios or indices), `"percent"` (the same ratio times 100) or `""`
  (not declared, the default of a registered type; a unit is never
  assumed). Every slicing value of a fit profile of the type that slices
  by `normalization_type` is declared here. Use
  [`get_experiment_normalizations`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_normalizations.md)
  for the ids alone. A normalization that can be computed from
  alternative data lists in `requires` the data of the fallback and says
  in its `description` what the alternative is: `GR` uses the day 0
  readouts when every well has one, and otherwise needs the reference
  division time of the cell line and the treatment duration. gDRcore
  reads the entries for the normalizations a step works on, and gDRplots
  for the default normalization of a plot and the label of its response
  axis.

- `metrics`:

  The columns of the `Metrics` assay that the type declares, an unnamed
  list with one entry per column. An entry has `name` (the name of the
  column, for example `"xc50"`), `label`, `better` (`"lower"` or
  `"higher"`: the direction of a stronger effect; `"none"` for a value
  that does not measure the strength of an effect, such as a count or
  the quality of a fit) and `normalizations` (the ids of the
  normalizations the metric applies to; empty when it applies to all the
  normalizations of the record). The concentration-derived metrics
  (`xc50`, `ec50`, `maxlog10Concentration`) are expressed in the
  concentration unit of the data; a metric has no unit field. gDRplots
  reads the label for the y axis of the single-agent metric boxplots.

- `report`:

  Does the analysis report handle the type?

- `fixed_headers`:

  Headers of tables the pipeline creates that are not identifier roles
  and cannot be customized.

- `invariant_exceptions`:

  The invariants of a record that this record breaks on purpose, from
  `"required_assays_subset_of_assays"` (a required assay that is not a
  declared assay) and `"fit_profile_input_assays_declared"` (a fit
  profile that reads an assay that is not declared). Empty for every
  built-in record. A consistency test reads this field to tell an
  intended disagreement from a mistake. Only a built-in record may list
  an exception.

- `steps`:

  `NULL`; reserved for the step functions of a type.

Stops, and lists the valid names, if the type does not exist.

## JSON form of a record

A record is exported to JSON in one shape, the one of the file
`inst/extdata/experiment_types.json`: every character field
(`nested_roles`, `required_assays`, `required_metadata`, `fit_profiles`,
`fixed_headers`, `invariant_exceptions`, each stage of `assays`,
`layouts$values`, the `requires` of every normalization, the
`normalizations` of every metric and the `slicing_cols`,
`slicing_values` and `nested_cols` of a profile body) is a JSON array,
whether it holds one element or several, so that a consumer outside R
sees one type per field. `normalizations` and `metrics` are arrays of
objects. Strings are strings, flags are `true` or `false`,
`schema_version` is a number and `NULL` is `null`. The internal helper
`gDRutils:::.experiment_record_json()` writes this form (compact, the
fields in the order above), and `gDRutils:::.experiment_entry_json()`
does the same for a stored entry. Do not use
`jsonlite::toJSON(rec, auto_unbox = TRUE)` alone: it writes a
one-element vector as a string. Read a record back with
`jsonlite::fromJSON(json, simplifyVector = FALSE)`.

The `record_id` of a stored record is the first 12 characters of the
hexadecimal xxhash64 digest (R package digest, `algo = "xxhash64"`,
`serialize = FALSE`) of the UTF-8 bytes of that JSON, so a consumer that
writes the same JSON gets the same id. A stored record whose id does not
match its content is refused.

## See also

[`get_experiment_types`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_types.md),
[`register_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/register_experiment_type.md),
[`get_experiment_normalizations`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_normalizations.md)

## Examples

``` r
get_experiment_type("single-agent")$nested_roles
#> [1] "concentration"
get_experiment_type("combo")$layouts
#> $attribute
#> [1] "combo_layout"
#> 
#> $values
#> [1] "matrix"      "cotreatment" "codilution" 
#> 
#> $per
#> [1] "drug pair and cell line"
#> 
vapply(get_experiment_type("single-agent")$normalizations, function(n) n$label, character(1))
#> [1] "Relative Viability" "GR value"          
```
