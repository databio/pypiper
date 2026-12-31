# Running a pipeline again

Pipelines get run more than once in the same output folder: a job fails and you fix the cause, you add a step, or you change a setting and want fresh results. Pypiper does not guess which of these you mean. When a pipeline finds its own previous run in the output folder, you choose what happens. There are three cases.

In pypiper 0.16 the choice is not yet required: a run with neither option warns and goes on as before. From 0.17, it stops (see below).

## 1. No previous run

The pipeline just runs. You need no option.

## 2. A previous run, and you want to continue: `--resume`

```console
python my_pipeline.py --resume   # or -R
```

Pypiper reuses every finished result: a command whose target file exists is skipped. It also clears the lock files a failed run left behind, so the command that failed runs again and the pipeline goes on from there. Use this after a failure, or after adding steps to the end of a pipeline.

`--resume` does not notice that you changed a setting or the pipeline code. Old results are reused as they are. If the old results are no longer right, use `--force`.

## 3. A previous run, and you want to start over: `--force`

```console
python my_pipeline.py --force
```

Pypiper runs every command again and overwrites the existing results. It also clears old lock files. `--force` has no short letter, so results cannot be overwritten by a one-key slip.

## What happens with neither option

In pypiper 0.16, the pipeline logs a warning like this and goes on as before 0.16: it reuses finished results and waits on lock files it finds.

```
Found a previous run of pipeline 'my_pipeline' in 'out/':
  out/my_pipeline_DEFAULT_SAMPLE_NAME_failed.flag
  out/my_pipeline_profile.tsv
Continuing it as before, reusing finished results. From pypiper 0.17 a run like this stops instead. Choose how to run again:
  resume=True (CLI: --resume or -R): continue the previous run. Finished results are reused as they are and old locks are cleared.
  force=True (CLI: --force): start over and overwrite existing results.
```

From pypiper 0.17, the pipeline stops before it writes anything, with a `PreviousRunError`. `--resume` and `--force` cannot be used together.

## How pypiper finds a previous run

Pypiper looks only for files that belong to this pipeline: its status flag file (`<pipeline>_<sample>_<status>.flag`) and its profile file (`<pipeline>_profile.tsv`). Other files in the folder do not count. Several pipelines can share one sample folder, and the first run of one of them is not stopped by the results of another.

If your pipestat configuration file keeps status flags in a different folder, pypiper cannot see them at start-up and relies on the profile file, which is written as soon as the first command finishes.

## Details

- **Interrupted jobs need `--resume` too.** A job stopped by Ctrl-C, by a cluster time limit or by preemption is a previous run like any other. In 0.16 such a job still continues by itself when started again, with the warning above; from 0.17 you say so with `-R`.
- **Preemptible queues and requeued jobs.** Put `-R` in the command you submit, from the first submission. `--resume` in a folder with no previous run just runs, so it is safe to leave on. Every restart of the job then continues from where it stopped, whether it was preempted, ran out of time, or the node died. The cost is that a changed setting no longer triggers the warning (the error from 0.17): with `-R` always on, old results are reused, and `--force` is how you start over.
- **A previous run that still says `running`.** A plain run warns, then waits on that run's lock files; from 0.17 it stops with the error above. This is also what you see after a hard crash (the job was killed or the node went down), because the status was never updated. `--resume` and `--force` clear its lock files and log a warning. Make sure the other run is not still alive first, or the two runs will write the same files.
- **Files deleted when a run finished.** Files registered with `clean_add` are deleted when a run succeeds, and pypiper lists them in `<pipeline>_cleaned.tsv`. `--resume` counts the commands that made them as done, so resuming a finished run does not stop on a step whose input was deleted too. A new step that needs one of those files fails; use `--force` to make them again. `--force` also clears the list.
- **`--start-point` implies `--resume`.** A run that starts at a named stage continues earlier work by nature. `--stop-before` and `--stop-after` do not imply it.
- **Test mode (`-T`) skips the check.** A dry run changes no results and no status, so it is always allowed. It shows what `--resume` would do; add `--force` to see what a fresh start would run.
- **From Python**, pass `resume=True` or `force=True` to `PipelineManager`. Each is on if either the constructor or the command line turns it on.
- **With looper**, the pipeline interface decides when to pass `--resume` or `--force` to the pipeline.
