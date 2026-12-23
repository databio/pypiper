# Parallel commands in pypiper

Pypiper runs the commands in a pipeline one after another. This page explains why, and then shows what to do when you really do need two commands to run at the same time.

## Why pypiper runs commands in order

Most pipeline frameworks ask you to describe your pipeline as a graph of tasks, and then run independent tasks in parallel. Pypiper does not. A pypiper pipeline is a script that runs top to bottom.

We parallelize by *sample* instead. One job runs the whole pipeline for one sample, and [looper](https://pep.databio.org/looper/) submits one job for each sample. With a hundred samples you already have a hundred things running at once, so running tasks side by side within a sample gains little. The cores you would give to a second task are usually better spent on another sample.

What you get in return is a pipeline that is easy to write, read, change and debug. There is one order of events, the log reads in that order, and a restart picks up at the step that failed. For pipelines that are still changing, which is most of them, this is worth more than the time a task graph would save. There is more on this in our post on [parallelism in bioinformatics](https://databio.org/posts/2017-08-21-paralellism_in_bioinformatics/).

Many tools are also parallel on the inside. If a command takes a threads option, pass it `pm.cores`. That is the simplest way to use more than one core.

## When you still need it

Sometimes a pipeline does need more than one command running at once. There are two options, and each fits a different case:

1. **Group the commands in one `run()` call.** For a few slow tasks that do not depend on each other.
2. **Turn off waiting with `pm.wait = False`.** For a helper process that has to be running while the main command runs.

## Option 1: group the commands in one `run()` call

Use this for tasks that do not depend on each other. For example, after alignment you call small variants, copy number changes and structural variants from the same BAM file.

Let the shell start the tasks together and wait for all of them, inside a single `run()` call:

```python
cmd = (
    "{snv} & p1=$!; {cnv} & p2=$!; {sv} & p3=$!; "
    "wait $p1; r1=$?; wait $p2; r2=$?; wait $p3; r3=$?; "
    "exit $((r1 || r2 || r3))"
).format(snv=snv_cmd, cnv=cnv_cmd, sv=sv_cmd)

pm.run(cmd, [snv_vcf, cnv_vcf, sv_vcf], shell=True)
```

Each task is started with `&`, its process ID is saved, and `wait` collects its exit code. The last part makes the whole command fail if any task failed.

Pypiper sees this as one step:

- If any task fails, the step fails and the pipeline stops, as usual.
- The step is skipped on a restart only when all the targets exist. After a failure, a restart runs all the tasks again.
- The profile has one line for the group. Its memory figure is the total for the group.

## Option 2: turn off waiting with `pm.wait = False`

Use this for a helper process that has to be running while the main command runs. For example, a program that reads from a named pipe (a FIFO) while an aligner writes to it.

`PipelineManager` has a switch named `wait`. When it is `False`, `run()` starts the command and returns at once, without waiting for it to finish. Set it back to `True` before the next command:

```python
pm.wait = False
pm.run(reader_cmd, filtered_fastq)   # starts and returns at once
pm.wait = True
pm.run(aligner_cmd, filtered_fastq)  # writes to the FIFO the reader is reading
```

Here the aligner cannot finish until the reader has taken everything from the FIFO, so waiting for the aligner also waits for the reader.

Use this only for that kind of helper. Pypiper does not look after a command it did not wait for:

- It does not check whether the command succeeded.
- It does not hold the lock file while the command runs, and it writes no line for it in the profile.
- It does not wait for it at the end. If the pipeline reaches the end first, it is marked completed while the command is still running.

So `wait = False` is safe only when a later command, one that pypiper does wait for, cannot finish unless the helper has finished too. For independent tasks, use option 1.
