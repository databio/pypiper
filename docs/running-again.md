# Running a pipeline again

Pipelines get run more than once in the same output folder: a job fails and you fix the cause, you add a step, or you change a setting and want fresh results. Pypiper does not guess which of these you mean. When a pipeline finds its own previous run in the output folder, you choose what happens. There are three cases.

## 1. No previous run

The pipeline just runs. You need no option.

## 2. A previous run, and you want to continue: `--resume`

```console
python my_pipeline.py --resume
```

Pypiper reuses every finished result: a command whose target file exists is skipped. It also clears the lock files a failed run left behind, so the command that failed runs again and the pipeline goes on from there. Use this after a failure, or after adding steps to the end of a pipeline.

`--resume` does not notice that you changed a setting or the pipeline code. Old results are reused as they are. If the old results are no longer right, use `--force`.

## 3. A previous run, and you want to start over: `--force`

```console
python my_pipeline.py --force
```

Pypiper runs every command again and overwrites the existing results. It also clears old lock files. `--force` has no short letter, so results cannot be overwritten by a one-key slip.

## What happens with neither option

The pipeline stops before it writes anything, with an error like this:

```
Found a previous run of pipeline 'my_pipeline' in 'out/':
  out/my_pipeline_DEFAULT_SAMPLE_NAME_failed.flag
  out/my_pipeline_profile.tsv
Nothing was changed. Choose how to run again:
  resume=True (CLI: --resume): continue the previous run, reuse finished results and clear old locks.
  force=True (CLI: --force): start over and overwrite existing results.
```

The error is a `PreviousRunError`. `--resume` and `--force` cannot be used together.

## How pypiper finds a previous run

Pypiper looks only for files that belong to this pipeline: its status flag file (`<pipeline>_<sample>_<status>.flag`) and its profile file (`<pipeline>_profile.tsv`). Other files in the folder do not count. Several pipelines can share one sample folder, and the first run of one of them is not stopped by the results of another.

If your pipestat configuration file keeps status flags in a different folder, pypiper cannot see them at start-up and relies on the profile file, which is written as soon as the first command finishes.

## Details

- **Interrupted jobs continue by themselves.** If a job is stopped by SIGINT or SIGTERM, for example when a cluster preempts it, pypiper leaves a recovery marker (`recover.<pipeline>`) in the output folder. The next run sees the marker and continues without `--resume`. The marker is used once.
- **A previous run that still says `running`.** A plain run stops with the error above. This is also what you see after a hard crash (the job was killed or the node went down), because the status was never updated. `--resume` and `--force` clear its lock files and log a warning. Make sure the other run is not still alive first, or the two runs will write the same files.
- **`--start-point` implies `--resume`.** A run that starts at a named stage continues earlier work by nature. `--stop-before` and `--stop-after` do not imply it.
- **Test mode (`-T`) skips the check.** A dry run changes no results and no status, so it is always allowed. It shows what `--resume` would do; add `--force` to see what a fresh start would run.
- **From Python**, pass `resume=True` or `force=True` to `PipelineManager`.
- **With looper**, the pipeline interface decides when to pass `--resume` or `--force` to the pipeline.
