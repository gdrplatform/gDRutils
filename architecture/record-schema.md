# Record schema: versions, new fields and the regression gate

Several planned changes edit the experiment-type record, the role record or the objects that carry them: ST-12 (the object carries its record), ST-12S (one schema pass), ST-10 (step contract), ST-11 (detection), N1 (normalization functions), CM-08 (CurveFits assay), ID-T03 (one record reader) and RL-3 (the object carries its roles). This note fixes the decisions they share, so that the record is bumped once and the golden objects are regenerated once. Each item starts with the decision.

Checked against `main` of gDRutils `75e21b11` (1.13.42). The record layout of version 1 is described at the top of `R/experiment_types.R`.

## 1. Versions

There are three versions, and each is introduced by one ticket only. The unit record `metadata(se)$drug_units` has its own `schema_version` (1); none of the changes here touches it.

- **Object format**, `metadata(se)$gdr_format`, an integer: introduced by ST-12 as 1. `create_SE()` and every other constructor write it. An object without it is version 0 and still loads; an object of a newer version is refused with a message that names both versions. ST-12 changes no assay, so it re-pins no gate file.
- **Experiment-type record**, `schema_version`: raised from 1 to 2 once, in ST-12S, and in no other ticket. The reader of version 2 also reads version 1 and fills the fields of item 2 with their defaults, so both readings mean the same. The stored entry (`schema_version`, `record_id`, `record`) gets a fourth field, `min_gdrutils`, the lowest gDRutils version that reads it. It sits outside `record`, so it does not enter the `record_id`. The `record_id` of a stored version 1 entry is checked on the record as stored, before the defaults are filled in. The id is the hash of the whole record, `schema_version` included, so the same type has a different id in version 1 and in version 2. Ids are therefore compared only between entries of the same `schema_version`: a version 1 entry is first read as version 2, and its id is recomputed on the filled record.
- **Role record**, `metadata(se)$identifiers`: keeps its shape (role name to column name or names) and gets `attr(, "schema_version") <- 1L` in ST-12S. It is an attribute and not a list element because the current readers take every element as a role. An object without the attribute holds version 1; every object saved before ST-12S lacks it, and a writer that rebuilds the `identifiers` list sets it again. ID-T03 and RL-3 read this version and do not bump it unless they change the shape. The original column names that `apply_input_identifiers()` keeps after standardization go to a separate slot, `metadata(se)$input_identifiers`, and not into the role record. That slot carries no version of its own, follows the version of the role record and is read by the same reader of ID-T03.

## 2. Fields added in schema_version 2

ST-12S adds the fields below in one change. Each one is reserved (item 4) until the ticket in the last column lands, so none of those tickets bumps the record again.

| Field | Shape | Default, which is what a version 1 record means | Consumer |
|---|---|---|---|
| `normalizations[].fn` | string, the name of a registered normalization function | single-agent, combination, co-dilution: `"ratio_to_control"` for RV, `"GR"` for GR; time-course: `"window_rv"`, `"window_gr"`; a registered type: `"ratio_to_control"` | N1 |
| `normalizations[].controls` | character, control role names (item 3) | RV: `"vehicle"`; GR: `"vehicle"`, `"day0"` | N1 |
| `normalizations[].params` | named list of JSON values | empty | N1 |
| `input` | list of `required_roles` and `optional_roles`, role names only | `NULL`: the built-in detection | ST-11 |
| `steps` | ordered list; a step has `id`, `stage`, `fn`, `package`, `min_version`, `reads`, `writes`, `slicing`, `params` | `NULL`: the built-in step groups | ST-10 |
| `assays$curve_fits` | string, the name of the CurveFits assay | absent | CM-08 |

The GR function keeps its fallback to the reference division time when a day 0 readout is missing; that is a parameter of the function and not a control role.

## 3. Control roles

A normalization entry names its controls by control role, and the identifier record says which rows carry each control role. The experiment-type record never names a column or a tag.

- `vehicle`: the rows whose drug columns hold one of the values of the `untreated_tag` role.
- `day0`: the rows at duration 0, read through the `duration` role.

N1 implements these two. A new control role, for example `no_enzyme`, is added through the role registration of ID-T06. The identifier tickets record roles and do not add any here.

## 4. Reserved fields

A field without a consumer is validated and documented as reserved. A value other than its default is refused with an error that names the field and the plan step that brings the consumer, for example `"normalizations[].fn is reserved until N1; only the default is accepted"`. The messages use plan step ids, because the linter refuses tracker keys in code. The step that brings the consumer removes the refusal as part of its done-when: N1 for the three normalization fields, ST-11 for `input`, ST-10 for `steps` and CM-08 for `assays$curve_fits`.

## 5. Role-reading helper

ST-12S adds `role_columns(x, roles)` to gDRutils. It is exported with `@keywords internal`, because gDRcore calls it and gDRcore does not use `:::`. ST-10, ST-11 and N1 read role columns only through it, and none of them adds another reader of the session.

- `x` is a SummarizedExperiment, read through `metadata(x)$identifiers`, or a table, read through its role record attribute. A role that `x` does not record is taken from the session, as `get_SE_identifiers()` does now.
- It returns a named list, one element per role in `roles`, each the column name or names.
- ID-T03 later replaces its body with the single record reader; the name and the signature stay.

## 6. Regression gate

Bartek owns the edits to the gate files listed in item 8. A re-pin is a commit of its own, and its message gives the reason. The gate compares assays and never metadata, so a change that only writes metadata (ST-12, the role record version) needs no re-pin.

The golden objects are regenerated once, in ST-12S, in this order: the golden objects of gDRtestData, then the gDRcore baselines, then the gDRutils baselines, each in its own commit after the code. The identity references are pinned on the reference platform (R 4.6.2 with FlexiBLAS OpenBLAS), and a change that must not move any output is checked there before it is merged.

Two corrections go in before ST-12S, each in a commit of its own:

- `regression_gate_pipeline.json` of gDRcore was pinned on R 4.5.0. On R 4.6.2 the unit `regen::generateComboNoNoiseData3::combination::Metrics` fails on `main` too: the sums of `h` move by 1.7 % and those of `rss` by 2.7 %, against an rtol of 1 %. The file is re-pinned on the reference platform, so that the tolerance and the identity baselines come from one platform.
- The digest comparison of CI drops `record_id` in the time-course units only. The identity check drops it in every unit and compares `fit_id`. The digest comparison follows the same rule.

## 7. Release freeze

No Bioconductor devel push and no version tag of gDRutils, gDRcore or gDRtestData happen between the merges of ST-12 and ST-12S. A release between them would ship objects that are regenerated again a few days later.

## 8. Gate files

| Package | Tests | Baselines and pin scripts (`tests/testthat/fixtures/`) |
|---|---|---|
| gDRcore | `test-finalMAE_combo.R`, `test-finalMAE_medium.R`, `test-finalMAE_small_no_noise.R`, `test-finalMAE_wLigand.R` (the golden objects of ST-9), `test-regression_gate.R`, `test-regression_gate_identity.R`, `helper-regression_gate*.R` | `regression_gate_pipeline.json`, `regression_gate_identity.rds`, `regression_gate_timing.json`, `pin_regression_gate.R`, `pin_regression_identity.R`, `time_fit_golden.R` |
| gDRutils | `test-regression_gate.R`, `test-regression_gate_identity.R`, `helper-regression_gate*.R` | `regression_gate_stored.json`, `regression_gate_identity.rds`, `pin_regression_gate.R`, `pin_regression_identity.R` |
| gDRtestData | (none) | the golden objects `inst/testdata/finalMAE_*.qs2` |

The identity and timing files come with CM-00 and exist on `main` once its two pull requests are merged.
