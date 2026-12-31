# Changelog

## [0.17.0] -- unreleased
This release removes everything 0.16 deprecated. A pipeline that runs on 0.16 with no warnings runs on 0.17 unchanged.

### Changed
- Running a pipeline again needs an explicit choice ([#227](https://github.com/databio/pypiper/issues/227)). When a pipeline finds its own previous run in the output folder and was given neither `--resume` nor `--force`, it stops before it writes anything and raises `PreviousRunError`. A run stopped by SIGINT or SIGTERM is a previous run like any other and needs `--resume`. A job that is waiting on a lock still moves on when the lock's owner is interrupted.
- `PipelineManager` raises `TypeError` on a keyword argument it does not know.
- `pm.config` is a plain dictionary. Reading it as attributes, such as `pm.config.tools.samtools`, raises `AttributeError`. Declare the config with `Section` classes and `pm.load_config()`, or read `pm.config["tools"]`.

### Removed
- `--recover` and the `recover` argument of `PipelineManager`. Use `--resume` / `resume`.
- `--new-start` / `-N` and the `new_start` argument and attribute of `PipelineManager`. Use `--force` / `force`.
- `--force-follow` / `-F` and the `force_follow` argument and attribute of `PipelineManager`. Use `--always-follow` / `always_follow`.
- `NGSTk.calc_frip()`, `simple_frip()` and `calculate_frip()`. Use `count_reads_in_peaks()`.
- `NGSTk.bam2fastq()`. Use `bam_to_fastq()`.
- `EchoDict`.

## [0.16.0] -- unreleased
This is a transition release. It adds new ways of doing things and keeps the old ones working, each with a warning that says what replaces it. pypiper 0.17 removes the old ways. A pipeline that runs on 0.16 with no warnings also runs on 0.17.

### Added
- Strict declared config. A pipeline lists the config keys it expects on `Section` classes and loads them with `pm.load_config()`. A key in the config file that the pipeline does not declare is an error. A required key must be set, by the file or by the pipeline, before the first command runs; the manager checks this by itself. `ToolParams` covers a tool's `{params: "..."}` block, and `ConfigError` is raised on a mismatch. Reading `pm.config` still works for pipelines that do not use this (see Deprecated).
- Two options for running a pipeline again in the same output folder ([#227](https://github.com/databio/pypiper/issues/227)). `--resume` (`-R`, `resume=True`) continues the previous run: it reuses finished results and clears the locks a failed run left behind. `--force` (`force=True`) starts over and overwrites existing results; it also clears old lock files. `--resume` in a folder with no previous run just runs, so jobs on preemptible queues can keep `-R` in the command they submit. `--start-point` implies `--resume`. See "Running a pipeline again" in the docs.
- `--always-follow` (`always_follow`), the new name of `--force-follow`, so it no longer reads as a variant of `--force`. It has no short option.
- `NGSTk.count_reads_in_peaks()`, which replaces three methods that did the same job under misleading names: `calc_frip()`, `simple_frip()` and `calculate_frip()`. It builds a command that prints the number of reads that overlap a peak file, and its `tool` argument picks `samtools` (the default) or `sambamba`.
- `testmode` is now a real argument of `PipelineManager`.
- A docs page, "Running a pipeline again".

### Changed
- The `NGSTk` counting functions now all return an integer: `count_lines()`, `count_lines_zip()`, `count_reads()`, `count_mapped_reads()`, `count_flag_reads()`, `count_uniquelymapping_reads()` and `count_concordant()`. Before, most returned the count as text, and `count_reads()` returned a float for FASTQ files. Code that wrapped the result in `int()` keeps working.

### Deprecated
Each of these still works in 0.16 and gives a warning. pypiper 0.17 removes them.
- Running a pipeline again with neither `--resume` nor `--force`. When a pipeline finds its own previous run in the output folder, it logs a warning and goes on as before, reusing finished results. From 0.17 it stops before it writes anything and raises `PreviousRunError`. This includes a run stopped by SIGINT or SIGTERM, which still continues by itself in 0.16. A first run in a folder needs neither option, files from other pipelines in the same folder do not count, and test mode (`-T`) skips the check.
- `--recover` and the `recover` argument of `PipelineManager`. Use `--resume` / `resume`. The short option `-R` now means `--resume`.
- `--new-start` / `-N` and the `new_start` argument and attribute of `PipelineManager`. Use `--force` / `force`.
- `--force-follow` / `-F` and the `force_follow` argument and attribute of `PipelineManager`. Use `--always-follow` / `always_follow`.
- `NGSTk.calc_frip()`, `simple_frip()` and `calculate_frip()`. Replace `ngstk.simple_frip` with `ngstk.count_reads_in_peaks`. For `calculate_frip(bam, bed, output)`, use `count_reads_in_peaks(bam, bed, tool="sambamba") + " > " + output`.
- `NGSTk.bam2fastq()`. Use `bam_to_fastq()`.
- A keyword argument that `PipelineManager` does not know. It is still dropped, now with a warning, and from 0.17 it raises `TypeError`. Before, it was dropped without a word; `testmode=True`, for example, ran the pipeline for real.
- Reading `pm.config` as attributes, such as `pm.config.tools.samtools`. Reading a setting this way now gives a `DeprecationWarning`. A key that is not set, which pypiper fills with the key's own name, now gives a `FutureWarning`, because that hides typos and missing settings. Both will be removed in 0.17. Declare the config with `Section` classes and `pm.load_config()` instead (see Added). Reading `pm.config` as a dictionary, such as `pm.config["tools"]`, stays.

### Fixed
- The on/off arguments of `PipelineManager` (`dirty`, `resume`, `force`, `always_follow`, `testmode`) are no longer switched off when `args` is also passed and the matching command-line flag was not given.
- Test mode no longer writes checkpoint files, which made a later real run skip those stages.
- A lock's recovery file is removed when `--resume` or `--force` takes the lock over. A leftover file could make a later run treat a live lock as dead.
- A SIGTERM or SIGINT that arrives after the pipeline has completed no longer marks it as failed.
- `--resume` on a run that finished no longer stops at the first command whose target was deleted by `clean_add` when that run finished, such as a BAM index that PEPATAC's `--lite` removes. Pypiper lists the deleted files in `<pipeline>_cleaned.tsv` and counts the commands that made them as done. `--force` clears the list.
- `PipelineManager._kill_child_process()` no longer fails with `UnboundLocalError` when it has no process name to report.
- Test mode (`-T`) no longer runs follow functions. A dry run makes no files, so a follow function that read its command's output, such as `NGSTk.check_fastq()`, crashed the dry run.
- `NGSTk.plot_atacseq_insert_sizes()` works with current matplotlib and SciPy; it used functions both have removed. The areas it writes for the 2nd, 3rd and 4th nucleosome now use each peak's own weight, not the weight of the 1st.

### Removed
- Docker support, deprecated in 0.15.3: `PipelineManager.get_container()`, `remove_container()`, and the `container` argument of `run()` and `callprint()`. It worked only with Docker on Linux, and it hid the real tool from pypiper's memory and process tracking. To run tools in containers, use [bulker](https://bulker.io) or run the whole pipeline inside a container. If you passed `default_return_code` to `run()` by position, pass it by name now.

## [0.15.3] -- 2026-12-22
### Added
- `PipelineManager(pipestat_kwargs={...})`: a dictionary of extra options handed straight to pipestat, by pipestat's own names. Use it for pipestat options that have no pypiper argument, such as `project_name` or `flag_file_dir`.
- A docs guide, "Parallel commands in pypiper": why pypiper runs commands in order, and how to run commands at the same time when you need to.
- `PipelineManager.compress_add()`: mark files to be compressed with gzip when the pipeline completes, for files that are worth keeping but large. On a rerun, a target that pypiper compressed is decompressed in place of repeating its command, and compressed again at the end. See "Compressing files you keep" in the cleanup docs.
- `Pipeline.failed`: the stages marked `nofail` that failed during `run()`. When there are any, the pipeline logs a warning that names them before it finishes.

### Deprecated
- Docker support: `PipelineManager.get_container()`, `remove_container()`, and the `container` argument of `run()` and `callprint()`. Using them now logs a warning. They will be removed in 0.16. To run tools in containers, use [bulker](https://bulker.io) or run the whole pipeline inside a container.

### Changed
- The end-of-run summary line "Total elapsed time (all runs)" is now "Total process time (all runs)". It sums the time of the commands that ran, not wall-clock time, so it can be shorter than the elapsed time of one run.
- The log message for conditional cleanup is clearer. When files added with `clean_add(..., conditional=True)` are kept because another pipeline in the folder is not completed, the log now lists the kept files, names the flag file that caused it, and gives the path of the cleanup script. The cleanup docs now describe conditional cleanup.
- Memory figures in the log now all use one format (GB, four decimal places). Before, the per-command lines and the end-of-run "Peak memory" line were rounded differently, so they could disagree.
- Python 3.10 is no longer supported; it reached end of life in October 2026. Pypiper now needs Python 3.11 or newer.
- The profile file (`*_profile.tsv`) gets its run header with the first command that runs. A run that reuses every target no longer adds an empty header to the file.
- The "Failure reason" log line now includes the exception type, for example `Failure reason: KeyError: 'z_px'`.

### Fixed
- The `checkpoint` argument group of `add_pypiper_args()` now adds `--start-point`, along with `--stop-before` and `--stop-after`.
- `Pipeline.run()` now respects `new_start` (`-N`): it reruns every stage instead of skipping stages that have a checkpoint file.
- `add_pypiper_args()` no longer fails with `ArgumentError: --silent` on a parser that already has the logmuse options from `logmuse.add_logging_options()`.
- `NGSTk.calc_frip()` now runs the whole samtools command. Before, it ran `samtools` with no arguments. Its docstring now says it returns the count of reads in peaks, not a fraction.
- `NGSTk.calculate_frip()` now counts reads with `sambamba view -c -L`. Before, it summed column 5 of `sambamba depth region`, which is the read count only for a 3-column BED file, so a peak file with more columns gave a wrong number. It also wrote an empty file when there were no peaks. The new count takes each read once, where the old one counted a read once for every peak it overlapped.
- `NGSTk.macs2_call_peaks()` and `macs2_call_peaks_atacseq()` now accept the effective genome size as a number, or a MACS2 shortcut (`hs`, `mm`, `ce`, `dm`), in the `genome` argument. Before, any genome outside a fixed list of five names failed with a `KeyError`. An unknown name now gives a `ValueError` that lists the choices.
- Test mode (`-T`, `--testmode`) no longer marks the pipeline as completed. A dry run used to write a `completed` status flag, report `Time` and `Success`, and delete files on the clean list, even though it ran nothing. Looper would then skip the sample as done. Test mode now leaves all of these alone. It is also now in the docs.
- Total elapsed time no longer counts a piped command once for each process in the pipe.
- Checkpoint files are written correctly when the output folder is a relative path. Before, the folder name was added twice and the run failed with `FileNotFoundError`.

## [0.15.2] -- 2026-11-17
### Fixed
- A pipestat config whose `results_file_path` contains `{record_identifier}` (one results file per sample) works again. `PipelineManager` now passes the record identifier when it builds the pipestat manager, so the path is filled in before the first `report_result()`. This broke in 0.15.0.

## [0.15.1] -- 2026-03-05
### Changed
- Updated for logmuse 0.3.0 compatibility

## [0.15.0] -- 2026-02-13

### Changed
- Migrated from setup.py to pyproject.toml with hatchling backend
- Replaced Black/isort with Ruff for linting and formatting
- Updated GitHub Actions to v4/v5 with Python 3.10-3.14 CI matrix
- Removed Python 2 compatibility code and legacy packaging files
- Version now sourced from importlib.metadata (removed _version.py)
- Converted all docstrings to Google-style formatting
- Consolidated documentation into pepspec; removed local docs/ and mkdocs.yml
- Updated README badges and documentation links

### Added
- `clean_add()` now accepts None values, enabling safe use with conditionally-assigned variables
- Pipestat version displayed in pipeline version log output

### Removed
- Removed magic schema discovery (`default_pipestat_output_schema()`)

### Improved
- Test quality: added missing assertions, removed permanently-skipped tests, added shared fixtures

## [0.14.5] -- 2025-09-22
### Changed
- Remove veracitools dependency [#233](https://github.com/databio/pypiper/issues/233)

## [0.14.4] -- 2025-02-25
### Changed
- Fixed warnings for Python >3.12
- Updated version of Python to 3.13 in pytests

## [0.14.3] -- 2024-10-02
### Changed
- bump requirements to require pipestat>=0.11.0

## [0.14.2] -- 2024-05-07
### Changed
- Addresses [#218](https://github.com/databio/pypiper/issues/218)

## [0.14.1] -- 2024-04-19
### Changed
- remove pipestat_project_name from PipelineManager parameters
- refactor pipestat_sample_name to pipestat_record_identifier in PipelineManager parameters
- update requirements for pipestat 0.9.0, ubiquerg 0.8.0, and yacman 0.9.3
- set `force_overwrite` to default to true, Issue #209

## [0.14.0] -- 2023-12-22
### Changed
- refactor for pipestat v0.6.0 release
- drop python 2.7
- updated requirements
- changed message_raw to be a value_dict when reporting to conform to pipestat

### Fixed
- fixed #196 and #197

### Added
- added `force_overwrite` to `report_result` and `report_object`
- added pipestat_pipeline_type, defaulting to sample-level

## [0.13.2] -- 2023-08-02
### Fixed
- fixed self.new_start overriding checkpoints.

## [0.13.1] -- 2023-07-14
### Fixed
- added _safe_write_to_file back into pypiper for Pepatac backwards compatibility

## [0.13.0] -- 2023-06-29
### Added

- [pipestat](http://pipestat.databio.org/en/latest/) support 

## [0.12.3] -- 2022-01-25

### Fixed
- A few bugs with compatibility with Python version 3.9

## [0.12.2] -- 2021-12-20

### Fixed
- Removed use2to3 for compatibility with setuptools 58

## [0.12.1] -- 2019-08-29

### Fixed
- Increased requirement for logmuse

### Changed
- Sort argument outputs in logs
- Fail messages can now be a string (previously required an Exception).

## [0.12.0] -- 2019-08-14

### Added
- Use profile to determine total elapsed time
- `logging` functions directly on `PipelineManager`
- Re-export `add_logging_options` from `logmuse`, for direct use by a pipeline author.
- `logger_via_cli` that defaults to the `strict=False` behavior of the same-named function from `logmuse`
- Use logging for pypiper-generated output.

### Fixed
- Fix childless processes memory monitoring issue
- Fix problems with runtime reading from pipeline profile TSV formatted according to two styles
- Fix problems running containerized executables that would sometimes hang
- Fix inaccurate elapsed time accumulation 
- Fixed a bug that caused hanging when running in singularity containerized executables
- Fixed bugs with merging bamfiles using samtools

### Changed
- The hashes in the pipeline profile are produced from the entire original command, even if it is a pipe  
- Changed output to simplify and improve log readability
 
## [0.11.3] -- 2019-06-17
### Fixed
- Fixed a bug that caused an OSError removing lock files for some filesystems.

## [0.11.2] -- 2019-06-06
### Fixed
- Elevate `attmap` dependency bound to require inclusion of improved path expansion behavior.

## [0.11.1] -- 2019-05-30
### Fixed
- Elevate `attmap` dependency bound to require inclusion of a bugfix there.

## [0.11.0] -- 2019-05-13
- Improve python3 handling of integers and strings
- Fixed a bug with cleanup scripts in `dirty` mode
- Restructured profile output with hash and processID, and made lock paths relative
- Streamlined some logging outputs
- Allows nested parentheses and braces for piped commands
- Fixed a bug that would have split a pipe within a braced command
- Some performance improvements for ngstk functions
- Allow `ngstk.input_to_fastq` to yield gzipped fastq files

## [0.10.0] -- 2019-03-22
- Fixed a bug that raised exception with empty commands
- Fixed the pipeline profiling issues
- Major updates to internal systems: Switch to `attmap`
- Revamped way of handling child subprocesses which should lead to more
efficient memory monitoring of piped subprocesses, and more consistent
handling of rogues subprocesses during pipeline failure.
- Added force mode to ngstk `gzip` and `pigz` use.
- Changed documentation from sphinx to mkdocs.
- Fixed a bug with python3 output buffering
- Implement multi-target commands
- Fixed a bug that had prevented new start mode from working in certain cases.
- Allow user to change units of memory passed in with default pypiper cli.

## [0.9.4] -- 2019-01-31

- Point release to PyPI for README rendering.

## [0.9.3] -- 2019-01-31

- Simple point release update to fix PyPI landing page.

## [0.9.2] -- 2019-01-30

- Never echo protected-looking attribute request.

## [0.9.1] -- 2019-01-29

- Fixed a bug in NGSTk that caused errors for read counting functions on 
MACOS. MACOS `wc` returns leading whitespace, which caused these functions
to fail.

## [0.9.0] -- 2018-11-19

- Use `psutil` to track aggregate memory usage for processes that spawn
children. This results in accurate memory records for these processes.
- Individual commands in a string of commands connected by shell pipes are
now treated as individual commands, and and monitored individually for
time and memory, and if a single component, fails, the entire string will
fail. Previously, only the final return command was recorded, as in `bash`.
- Various other small improvements (like waiting checking for dynamic recover
flags)


## [0.8.1] -- 2018-09-20

- Fixed a bug that caused a problem for some pipelines adding groups of pypiper args.
- Improved the `run` waiting method to immediately stop upon job
  completion, rather than minute-increment polling. This should improve
  performance particularly in pipelines with many, medium-runtime steps, and
  improve accuracy of timing profiles.


## [0.8.0] -- 2018-06-15

- Implemented 'new start' mode.
- Improved error messages and exception handling for missing child software.
- Clarified the built-in required vs. optional args by allowing pipeline authors to specify which of the pypiper args are required. The command-line help UI now displays these correctly as 'required arguments' instead of incorrectly as 'optional arguments'.
- Corrected the sort order of added arguments, so they are listed in the help menu more naturally.
- Fixed a bug that caused an erroneous error message indicating missing pypiper args.
- Clarified the license is BSD2
- Fixed a bug that neglected to list pyyaml as a dependency

## [0.7.2] -- 2018-06-05

- Implemented the 'report object' function.
- Cleanup files are now relative, so a moved folder could still be cleaned.
- Fixed a bug that prevented install if pypandoc was not installed
- Fixed a bug that caused an error in containers where /proc wasn't accessible


## [0.7.1] -- 2018-02-27

- Package cleanup for Pypi.

## [0.7.0] -- 2017-12-12

- Standardize `NGSTk` function naming.
- Introduce `Stage` as a model for a logically related set of pipeline processing steps.
- Introduce `Pipeline` framework for automated processing phase execution and checkpointing.
- Add ability to start and/or stop a pipeline at arbitrary checkpoints.
- Introduce new state for a paused/halted pipeline.
- Improve spawned process shutdown to avoid zombie processes.

## [0.6.0] -- 2017-08-24

- Adds 'dynamic recovery' capability. For jobs that are terminated by an interrupt, such as a SIGINT or SIGTERM (as opposed to a failed command), pypiper will now set a dynamic recovery flags. These jobs, when restarted, will automatically pick up where they left off, without requiring any user intervention. Previously, the user would have to specify recover mode (`-R`). Now, recover mode forces a recover regardless of failure type, but interrupted pipelines will auto-recover.
- Pypiper now appropriately adds cleanup files intermediate files for failed runs. It adds them to the cleanup script.
- Improves error messages so only a single exception is raised with a more direct relevance to the user/
- Pypiper will automatically remove existing flags when the run starts, eliminating the earlier issue of confusion due to multiple flags present on runs that were restarted.
- Fixes a bug that caused a pipeline to continue if a SIGTERM is given during a process that was marked `nofail`.
- Pypiper now can handle multiple SIGTERMs without one canceling the shutdown procedure begun by the other.
- Major improvements to documentation and tutorials.
- Adds `report_figure` function.

## [0.5.0] -- 2017-07-21

- Adds preliminary support for handling docker containers
- Updates docs, adds Hello World example
- Adds 'waiting' flag
- Eliminates extra spaces in reported results
- Pypiper module is version aware
- Updates Success time format to eliminate space
- Improves efficiency in some ngstk merging functions

## [0.4.0] -- 2017-01-23

- First major public release!
- Revamps pypiper args
- Adds parallel compression/decompression with pigz
- Various small bug fixes and speed improvements
