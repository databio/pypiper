# Cleaning up intermediate files

Many pipelines produce intermediate files along the way. Should you retain these files or delete them?

On the one hand, you may not necessarily want to delete them *immediately* after creating them, because what if a later pipeline step fails and you need to inspect an intermediate file? On the other hand, you may not want those intermediate files sticking around forever because they waste valuable disk space.

Pypiper solves this problem with the concept of a *clean list*. The clean list is simply a list of files that are flagged for eventual cleanup. A pipeline developer adds to this list using `pm.clean_add(filename)`. Files on the clean list are *not* cleaned immediately; instead, they are **removed as soon as the pipeline is completed successfully** (in other words, after `pm.complete_pipeline()` is called). The advantage is that intermediate files will always be available as long as a pipeline has not completed successfully.

In case a user of a pipeline instead wants to retain these files indefinitely, he or she may simply add `--dirty` when invoking the pipeline script. This instructs pypiper to *not* clean the intermediate files, even after a successful pipeline run. In this case, `pypiper` will produce a shell script (`clean.sh`), which can be run to remove all flagged files at a later point.

## Files that another pipeline may share

Several pipelines can run on the same sample in the same output folder, and they may share intermediate files. For example, two pipelines may both start from the same converted FASTQ file. If the first pipeline to finish deleted that file, the other one would break.

For such files, add them to the clean list with `conditional=True`:

```python
pm.clean_add("fastq/*.fastq", conditional=True)
```

When the pipeline ends, pypiper looks at the status flags in the output folder. If every other pipeline there is completed, the conditional files are deleted like any others. If another pipeline has a flag that is not completed (running, waiting, or failed), pypiper keeps the conditional files, says so in the log, and names the flag file. It also adds the files to the cleanup script (`PIPELINE_cleanup.sh` in the output folder), so you can delete them yourself once the other pipeline is done.

Pypiper cannot tell whether the other pipeline really uses the files. A failed flag left behind by an unrelated pipeline will keep them in place until you run the cleanup script or clear that flag.

## Compressing files you keep

Some intermediate files are too useful to delete, but they take a lot of disk space. For these, pypiper has a *compress list*. Add a file to it with `pm.compress_add(filename)`:

```python
pm.run(cmd, target="aligned.sam")
pm.compress_add("aligned.sam")
```

Like the clean list, the compress list takes a filename or a glob pattern, and nothing happens right away. When the pipeline completes successfully, pypiper first deletes the files on the clean list, then compresses the files on the compress list with gzip (or `pigz`, if it is installed and the pipeline has more than one core). Each file is replaced by a `.gz` file with the same name. Nothing is compressed if the pipeline fails or halts, or if it was run with `--dirty`. A file on both lists is deleted.

Pypiper remembers which files it compressed, in a file named `PIPELINE_compressed.txt` in the output folder. On a rerun, a target that pypiper compressed counts as done, so its command is skipped, just as if the plain file were there. A `.gz` file that pypiper did not make itself never stands in for a target.

If a later command does have to run on a rerun, it may need to read one of the compressed files. So before the first command that really runs, pypiper restores (decompresses) the compressed targets it has skipped so far. At the end of the run they are compressed again. A rerun with nothing to do restores nothing.

There are three limits:

- Only commands run through `pm.run()`, `pm.callprint()` or `pm.checkprint()` trigger a restore. If your pipeline reads a file directly in Python code, pypiper cannot know, and on a rerun the file may still be compressed. Do not put such a file on the compress list.
- Pypiper does not know which command reads which file. A command with no target, and every `pm.checkprint()` call, always runs, so on a rerun it restores the compressed targets checked before it, and they are compressed again at the end. Compression saves the most time in pipelines where a finished rerun runs no commands.
- Do not compress a file that another pipeline in the same folder reads. The other pipeline would not find the plain file.
