# Composable Data Processing

Perform data transformations, or set up chains of transformations and
operations to be applied to matrix type data or to a `giotto` object.
`processData()` is a generic for which methods can be defined off both
`x` (the data to transform), and `param` (the transform operation). On
an object, `key =` names the input, which is processed and set back.

## Usage

``` r
# S4 method for class 'ANY,list'
processData(x, param, ...)

# S4 method for class 'gAny,processParam'
processData(
  x,
  param,
  key = NULL,
  name = NULL,
  spat_unit = NULL,
  feat_type = NULL,
  return_gobject = TRUE,
  ...
)

# S4 method for class 'gAny,list'
processData(
  x,
  param,
  key = NULL,
  name = NULL,
  spat_unit = NULL,
  feat_type = NULL,
  return_gobject = TRUE,
  ...
)

# S4 method for class 'giottoLargeImage,list'
processData(x, param, name = NULL, ...)

# S4 method for class 'giottoLargeImage,processParam'
processData(x, param, name = NULL, ...)

# S4 method for class 'exprObj,list'
processData(x, param, name = "scaled", ...)

# S4 method for class 'exprObj,normParam'
processData(x, param, name = "normalized", ...)

# S4 method for class 'exprObj,scaleParam'
processData(x, param, name = "scaled", ...)

# S4 method for class 'exprObj,adjustParam'
processData(x, param, name = "custom", ...)

# S4 method for class 'SpatRaster,list'
processData(x, param, ...)

# S4 method for class 'allMatrix,list'
processData(x, param, ...)
```

## Arguments

- x:

  data to transform

- param:

  S4 parameter class defining the transform operation and params
  affecting it. Can also be a list of several of these objects, acting
  as a pipeline.

- ...:

  additional params to pass

- key:

  \[GiottoClass::gkey()\], or its string form, naming the input on a
  \`giotto\` object. \`NULL\` (default) is the \`raw\` expression.
  \`spat_unit\` and \`feat_type\`, when given, take precedence over the
  key's

- name:

  character (optional). [Object
  name](https://giotto-suite.github.io/GiottoClass/reference/giotto_schema.html)
  to assign to the output. Default `name` changes based on `param`
  input:

  - when `param` is `list` or `scaleParam`: `name = "scaled"`

  - when `param` is `normParam`: `name = "normalized"`

  - when `param` is `adjustParam`: `name = "custom"`

  - when `param` is `osmFISHNormParam`: `name = "custom"`

  - when `param` is `pearsonResidNormParam`: `name = "scaled"`

- spat_unit, feat_type:

  character (optional). On an object, the spatial unit and feature type
  of the input

- return_gobject:

  logical. On an object, whether to return it with the result set
  (default), or the processed subobject

## Value

The same class as `x`; on an object, the object with the result set, or
with `return_gobject = FALSE` the processed subobject

## See also

[process_param](https://giottosuite.com/dev/reference/process_param.md)
for processing operations that can be performed through `processData()`

## Examples

``` r
m <- matrix(c(0, 0, 3, 2, 0, 5, 4, 0, 0, 1, 12, 0), nrow = 3)

# single operation
lib_norm <- normParam("library")
lib_norm$scalefactor <- 5000 # alter a default param of library norm
processData(m, lib_norm)

# chained operations
log_norm <- normParam("log")
zscore_rows <- scaleParam("zscore", MARGIN = 1)
zscore_cols <- scaleParam("zscore")
# this is essentially the same as the default giotto normalization
# only difference is the library norm scalefactor change.
processData(m, list(lib_norm, log_norm, zscore_rows, zscore_cols))

# on a giotto object: the raw expression by default, set back
g <- GiottoData::loadGiottoMini("visium")
g <- processData(g, normParam("library"), name = "library")
# another input, named by its key
processData(g, normParam("log"),
    key = gkey(slot = "expression", name = "library"),
    return_gobject = FALSE)
```
