# Pipeline configuration files

A pipeline config file holds the settings that are not about the input sample: paths to tools, reference resources, and the flags passed to each tool. Keeping them in a file lets you adjust a pipeline for a similar project without changing its code.

## Loading the file

Add pypiper's `config` argument and pass the parsed arguments to `PipelineManager`:

```python
parser = pypiper.add_pipeline_args(parser, args=["config"])
args = parser.parse_args()
pm = pypiper.PipelineManager(name="my_pipeline", outfolder=outfolder, args=args)
```

Pypiper loads the `yaml` file that has the same name as the pipeline script, so `my_pipeline.yaml` for `my_pipeline.py`. A user can pass a different file with `-C` / `--config`.

## Declaring the settings your pipeline uses

A pipeline lists the settings it expects on small classes, one for each section of the file. By convention the sections are `tools`, `parameters` and `resources`, but you can add others.

`my_pipeline.yaml`:

```yaml
tools:
  samtools: samtools
  bowtie2: /home/user/tools/bowtie2

parameters:
  bowtie2:
    params: "--very-sensitive -X 2000"

resources:
  blacklist: /data/resources/hg38_blacklist.bed
```

`my_pipeline.py`:

```python
from pypiper import Section, ToolParams


class Tools(Section):
    samtools: str
    bowtie2: str


class Parameters(Section):
    bowtie2: ToolParams


class Resources(Section):
    genome_index: str
    blacklist: str | None = None


tools = pm.load_config(Tools, "tools")
param = pm.load_config(Parameters, "parameters")
res = pm.load_config(Resources, "resources")
res.genome_index = args.genome_index

cmd = f"{tools.bowtie2} {param.bowtie2.params} -x {res.genome_index} ..."
```

What pypiper checks:

- **A setting in the file that the class does not list** stops the pipeline at `load_config()` with a `ConfigError`, such as `tools: unknown keys: bowtie2`. A typo in the file cannot pass unnoticed.
- **A setting with no default is required.** It can come from the file, or the pipeline can set it after loading, as `res.genome_index` is set from a command-line argument above. Before it runs the first command, pypiper checks that every required setting has a value. If one does not, it stops with a `ConfigError` that names it, such as `config keys not set: resources.genome_index`.
- **A setting with a default**, such as `blacklist: str | None = None`, is optional.
- **`ToolParams`** reads a tool's `params:` block. Any `Section` can be nested the same way, for a group of settings under one key.
- The type after the colon is only a label. Pypiper does not check it.

## The old way: reading `pm.config` directly

`pm.config` holds the whole file as a dictionary. Older pipelines read settings from it as attributes, such as `pm.config.tools.samtools`. This still works in pypiper 0.16, with a warning, and pypiper 0.17 removes it. It also hides mistakes: a setting that is missing from the file comes back as its own name, so a typo like `pm.config.tools.samtols` gives the text `samtols` instead of an error.

To move a pipeline to the new way, list the settings it reads on `Section` classes as shown above, and replace `pm.config.tools.samtools` with `tools.samtools`. Reading `pm.config` as a dictionary, such as `pm.config["tools"]`, is not deprecated.
