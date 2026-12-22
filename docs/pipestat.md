# Pipestat

Since pypiper v0.13.0, [pipestat](https://pep.databio.org/pipestat/) is the only way pypiper reports pipeline results. `pm.report_result()` calls pipestat for you, and the full pipestat API is available as `pm.pipestat`.

Pipestat standardizes reporting of pipeline results. It provides 1) a standard specification for how pipeline outputs should be stored; and 2) an implementation to easily write results to that format from within Python or from the command line.

## What pipestat adds

1. **Database results storage:** results can be stored either in a YAML-formatted results file or in a database. A pypiper pipeline running in an ephemeral compute environment can report its results to the database and exit. There is no need to sync results with a central results storage.
2. **Results definition:** a [pipestat results schema](https://pep.databio.org/pipestat/pipestat-schema/) lists the results a pipeline can report, with a type and a description for each. Other tools can read the schema to learn what a pipeline produces.
3. **Results validation:** when you provide a schema, pipestat checks each reported result against it.
4. **Unified, pipeline-agnostic results interface:** other pipelines, possibly created with different pipeline frameworks, can read and write results via the Python API or the command line interface.

## Setup

You do not need to set anything up. By default, pypiper stores results in a YAML file called `stats.yaml` in the pipeline `outfolder`, and accepts any result you report.

To define and validate your results, write a [pipestat results schema](https://pep.databio.org/pipestat/pipestat-schema/):

```yaml
pipeline_name: my_pipeline
samples:
  my_int_result:
    type: integer
    description: "This is my first result"
  my_str_result:
    type: string
    description: "This is my second result"
```

Then pass its path to the `PipelineManager`:

```python
pm = pypiper.PipelineManager(
  name="my_pipeline",
  outfolder="results",
  pipestat_schema="pipestat_results_schema.yaml",
)
```

Pypiper does not look for a schema on its own. You have to pass the path.

When a pipeline stops, pypiper reports two results of its own: `Time` (the run time) and `Success` (a timestamp). Both are strings. If your schema forbids results it does not list (`additionalProperties: false`), list these two as well, or the pipeline will fail at the end with `Can't report result 'Time'; not defined in schema`.

### Advanced features

#### Configure custom pipestat options

You can configure pipestat by passing arguments to the `pypiper.PipelineManager` constructor:

```python
pm = pypiper.PipelineManager(
  ...,
  pipestat_schema="custom_results_schema.yaml",
  pipestat_results_file="custom_results_file.yaml",
  pipestat_record_identifier="my_record",
  pipestat_pipeline_type="sample",
  pipestat_config="custom_pipestat_config.yaml",
)
```

For any other pipestat option, pass `pipestat_kwargs`, a dictionary that is handed straight to pipestat using pipestat's own argument names:

```python
pm = pypiper.PipelineManager(
  ...,
  pipestat_kwargs={"project_name": "my_project", "flag_file_dir": "flags"},
)
```

A key in `pipestat_kwargs` wins over the value pypiper would have passed.

If your pipeline uses `add_pypiper_args` with the `pipestat` group, users can also set these on the command line, for example with `--pipestat-schema` and `--pipestat-results-file`. See [Automatic command-line arguments](cli.md).

#### Use a database to store reported results

To store results in a database, write a [pipestat configuration file](https://pep.databio.org/pipestat/config/) that describes the database connection, and pass its path as `pipestat_config`. The pipestat documentation describes the format of this file.

#### Highlight results

The pipestat results schema can include additional attributes for results. One example is *results highlighting*.

When a result in the schema has the attribute `highlight: true`, pipestat clients can retrieve it through the `PipelineManager.pipestat.highlighted_results` property, which returns a list of result identifiers.

### Usage

A `PipestatManager` instance for the pipeline run is attached to the `PipelineManager` object as `pm.pipestat`, so all the public pipestat API can be used. Please refer to the [pipestat API documentation](https://pep.databio.org/pipestat/code/python-api/) to read about all the available features.

Here are the most commonly used features:

- results reporting

*report results and overwrite any previously reported values*

```python
results = {
  "my_int_result": 10,
  "my_str_result": "test"
}
pm.pipestat.report(
  values=results,
  strict_type=True,
  force_overwrite=True
)
```

- results retrieval

```python
pm.pipestat.retrieve_one(result_identifier="my_int_result")
```

- results schema exploration

```python
pm.pipestat.schema
```

- exploration of the [jsonschema](https://json-schema.org/) representation of each result

```python
pm.pipestat.result_schemas
```
