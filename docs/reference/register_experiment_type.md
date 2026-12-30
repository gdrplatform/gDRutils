# Register an experiment type

Declares a new experiment type for the current R session. The type is
listed by
[`get_supported_experiments`](https://gdrplatform.github.io/gDRutils/reference/get_supported_experiments.md)
and
[`get_experiment_groups`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_groups.md)
and its record is returned by
[`get_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_type.md).
Nothing is saved: register the type again after restarting R. To
register a type for the duration of one call, run the registration
inside
[`with_experiment_types`](https://gdrplatform.github.io/gDRutils/reference/local_experiment_types.md),
which removes it on exit.

## Usage

``` r
register_experiment_type(
  name,
  key,
  nested_roles,
  assays,
  fit_profiles,
  group = name,
  required_assays = NULL,
  required_metadata = c("experiment_metadata", "Keys"),
  partner_drug_allowed = FALSE,
  layouts = NULL,
  report = FALSE,
  description = "",
  normalizations = NULL,
  metrics = NULL
)
```

## Arguments

- name:

  string; the name of the experiment in a `MultiAssayExperiment`.

- key:

  string; a short name, unique among the names and keys of all types.

- nested_roles:

  character; the identifier roles that index the rows inside each assay
  cell (for instance `"concentration"`).

- assays:

  named list of character vectors, the assays of the type by stage. Any
  of `raw`, `controls`, `normalized`, `averaged`, `metrics` and `other`;
  a stage left out has no assay.

- fit_profiles:

  character; names of existing fit profiles.

- group:

  string; the experiment group. Defaults to `name`.

- required_assays:

  character; the assays the validators demand, a subset of `assays` (a
  registered type has no exception to this rule). Defaults to the
  `normalized`, `averaged` and `metrics` assays.

- required_metadata:

  character; the metadata the validators demand. Defaults to
  `experiment_metadata` and `Keys`, as
  [`validate_SE`](https://gdrplatform.github.io/gDRutils/reference/validate_SE.md)
  asks for; leave `Keys` out for data that is built without `gDRcore`.

- partner_drug_allowed:

  flag; may the rows carry a partner drug?

- layouts:

  `NULL`, or a list of `attribute`, `values` and `per` that names the
  label which tells apart layouts inside the experiment.

- report:

  flag; does the analysis report handle the type?

- description:

  string; human-readable description.

- normalizations:

  `NULL`, or an unnamed list with one entry per normalization, each a
  list with `id` (a string without spaces, the value of
  `normalization_type`) and `label` (the label of an axis), and
  optionally `description` (a string, default empty), `requires` (a
  character vector of the data the normalization needs besides the
  readouts and the controls, default none), `direction`
  (`"lower_is_stronger"`, `"higher_is_stronger"` or `"none"`, the
  default) and `unit` (`"dimensionless"`, `"percent"` or `""`, the
  default: not declared). `NULL` derives the normalizations from the
  slicing values of the fit profiles (see Details); a list, even an
  empty one, declares them and must cover every slicing value.

- metrics:

  `NULL` for no metric, or an unnamed list with one entry per column of
  the `Metrics` assay, each a list with `name` and `label`, and
  optionally `better` (`"lower"`, `"higher"` or `"none"`, the default:
  the direction of a stronger effect) and `normalizations` (the ids of
  the normalizations the metric applies to, default all of the record).

## Value

Invisibly, the record that was registered.

## Details

Registration is per R session, and per process: a type registered in the
main process is not known to every worker. With BiocParallel,
`MulticoreParam` workers are forked from the main process and see the
type; `SnowParam` workers are new R processes that know the four
built-in types only, so
[`get_supported_experiments`](https://gdrplatform.github.io/gDRutils/reference/get_supported_experiments.md)
and
[`validate_MAE`](https://gdrplatform.github.io/gDRutils/reference/validate_MAE.md)
fail there for a registered type. Until the definitions are resolved in
the main process and handed to the workers, register the type in each
worker (or use `MulticoreParam`).

The record names identifier *roles*, not columns: `nested_roles` must be
keys of `names(get_default_identifiers())`, for example
`"concentration"`. Users map a role to the name of their own column with
[`set_env_identifier`](https://gdrplatform.github.io/gDRutils/reference/identifiers.md).

The names of the built-in types (see
[`get_experiment_types`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_types.md))
are reserved and cannot be registered. A key must not be the name or key
of another type, because a name and a key are accepted in the same
places. Registering a name again replaces the record of the earlier
registration.

The fit profiles named in `fit_profiles` must exist
([`register_fit_profile`](https://gdrplatform.github.io/gDRutils/reference/register_fit_profile.md));
their bodies are copied into the record, so a record that is stored with
an object does not depend on the session. A fit profile that was
registered for the type is not removed when
[`with_experiment_types`](https://gdrplatform.github.io/gDRutils/reference/local_experiment_types.md)
exits (nor by
[`unregister_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/unregister_experiment_type.md)):
the fit-profile registry is separate and has neither a scoped form nor a
function to remove a profile, so the profile stays registered for the
rest of the session (registering it again replaces it).

A record declares the normalizations it is analysed with and the metrics
it reports. Relative viability (`"RV"`) and growth-rate inhibition
(`"GR"`) make sense for cell-growth screens only; a biochemical type
needs its own, for example enzyme inhibition (`"EI"`), as in the last
example. With `normalizations = NULL` (the default) they are derived
from the `slicing_values` of the fit profiles named in `fit_profiles`,
with the id as label, no requirement and the direction `"none"`, and
`metrics` stays empty. An explicit list overrides: it must declare every
slicing value of every fit profile of the type, and a missing one is
reported by name. The slicing values of a fit profile that slices by
`normalization_type` are read as normalization ids, as the built-in fit
profiles do; a fit profile that slices by another column (for example
`assay_type`) is not held to this, and its values are not derived as
normalizations. An entry without an `id` or without a `label` is
refused, and the ids are unique. gDRcore reads the normalizations for
what a step works on; gDRplots reads them for the default normalization
of a plot and the label of its response axis, and the metrics for the
label of the y axis of the single-agent metric boxplots. The analysis
report reads neither yet.

A normalization declares the scale of its value in `unit`:
`"dimensionless"` (a plain number, whatever its anchors, which the
description states), `"percent"` (the same ratio times 100) or `""` (not
declared, the default: a unit is never assumed). A metric has no unit
field: the concentration-derived metrics (`xc50`, `ec50`,
`maxlog10Concentration`) are expressed in the concentration unit of the
data.

A record that is registered, and a record that an object carries, meet
the same rules: the name and the key collide with no other type (the
built-in names and keys included), `required_assays` is a subset of
`assays`, the bodies of the fit profiles are there, every slicing value
of a fit profile that slices by `normalization_type` is a declared
normalization, the ids of the normalizations and the names of the
metrics are unique, and no invariant is broken on purpose (see
`invariant_exceptions` in
[`get_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_type.md)).

## See also

[`get_experiment_types`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_types.md),
[`unregister_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/unregister_experiment_type.md),
[`with_experiment_types`](https://gdrplatform.github.io/gDRutils/reference/local_experiment_types.md),
[`get_experiment_normalizations`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_normalizations.md)

## Examples

``` r
with_experiment_types({
  register_fit_profile("biochemical", slicing_cols = "normalization_type",
                       input_assay = "Averaged")
  register_experiment_type(
    name = "biochemical", key = "bio",
    nested_roles = "concentration",
    assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
    fit_profiles = "biochemical"
  )
  get_supported_experiments()
})
#> [1] "single-agent" "combination"  "co-dilution"  "time-course"  "biochemical" 

# A biochemical type with its own normalization, enzyme inhibition (EI), and two metrics: the
# record of the section "Bring your own experiment type" of the custom-fitting vignette of
# gDRcore. The value is the enzyme activity left, 1 without inhibitor. The slicing value of the
# fit profile is the id of the normalization.
with_experiment_types({
  register_fit_profile("enzyme-inhibition", slicing_cols = "normalization_type",
                       slicing_values = "EI", input_assay = "Averaged")
  register_experiment_type(
    name = "enzyme-inhibition", key = "ei",
    nested_roles = "concentration",
    assays = list(averaged = "Averaged", metrics = "Metrics"),
    fit_profiles = "enzyme-inhibition",
    required_metadata = character(0),
    normalizations = list(
      list(id = "EI", label = "Enzyme activity (fraction of control)",
           description = "Enzyme activity relative to the uninhibited control: 1 without inhibitor",
           direction = "lower_is_stronger", unit = "dimensionless")
    ),
    metrics = list(
      list(name = "ec50", label = "IC50", better = "lower"),
      list(name = "h", label = "Hill coefficient")
    ),
    description = "Compounds x targets, enzyme activity over a dilution series"
  )
  get_experiment_normalizations("enzyme-inhibition")
})
#> [1] "EI"
```
