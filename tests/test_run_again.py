"""Tests for running a pipeline again in a folder that holds a previous run."""

import os
from argparse import ArgumentParser

import pytest

import pypiper
from pypiper.exceptions import SubprocessError

NAME = "again"


def _count(path: str) -> int:
    """Number of lines in a counter file, which is how many times a command ran."""
    if not os.path.exists(path):
        return 0
    with open(path) as f:
        return len(f.readlines())


def _snapshot(folder: str) -> dict[str, tuple[int, bytes]]:
    """Name, modification time and content of every file in a folder."""
    snap = {}
    for name in sorted(os.listdir(folder)):
        path = os.path.join(folder, name)
        with open(path, "rb") as f:
            snap[name] = (os.stat(path).st_mtime_ns, f.read())
    return snap


def _manager(out: str, cli: list[str] | None = None, **kwargs) -> pypiper.PipelineManager:
    """Build a manager, taking its restart options from the command line if given."""
    if cli is not None:
        parser = pypiper.add_pypiper_args(ArgumentParser(), groups=["pypiper", "checkpoint"])
        kwargs["args"] = parser.parse_args(cli)
    return pypiper.PipelineManager(NAME, out, **kwargs)


def _step(pm: pypiper.PipelineManager, out: str, step: str, fail: bool = False) -> None:
    """Run one command that counts its real runs and writes a target file."""
    target = os.path.join(out, step + ".txt")
    cmd = f"echo ran >> {out}/{step}.count; " + ("false" if fail else f"echo data > {target}")
    pm.run(cmd, target=target, shell=True)


def _failed_run(out: str) -> None:
    """Leave a run that finished step one, then failed in step two with its lock in place."""
    pm = _manager(out)
    _step(pm, out, "one")
    with pytest.raises(SubprocessError):
        _step(pm, out, "two", fail=True)
    assert os.path.isfile(os.path.join(out, "lock.two.txt"))


def _completed_run(out: str) -> None:
    pm = _manager(out)
    _step(pm, out, "one")
    pm.stop_pipeline()


def _log(pm: pypiper.PipelineManager) -> str:
    with open(pm.pipeline_log_file) as f:
        return f.read()


def test_bare_run_after_previous_run_warns_and_reuses_results(tmp_path):
    # pypiper 0.17 stops here with PreviousRunError.
    out = str(tmp_path)
    _completed_run(out)

    pm = _manager(out)
    _step(pm, out, "one")
    pm.stop_pipeline()

    assert _count(os.path.join(out, "one.count")) == 1
    assert "From pypiper 0.17 a run like this stops" in _log(pm)


def test_bare_run_ignores_another_pipelines_files(tmp_path):
    out = str(tmp_path)
    other = pypiper.PipelineManager("other", out, multi=True)
    _step(other, out, "theirs")
    other.stop_pipeline()

    pm = _manager(out, multi=True)
    _step(pm, out, "one")
    pm.stop_pipeline()

    assert _count(os.path.join(out, "one.count")) == 1


def test_resume_continues_a_failed_run(tmp_path):
    out = str(tmp_path)
    _failed_run(out)

    pm = _manager(out, cli=["--resume"])
    _step(pm, out, "one")
    _step(pm, out, "two")
    pm.stop_pipeline()

    # The finished target was reused; the failed step ran again past its old lock.
    assert _count(os.path.join(out, "one.count")) == 1
    assert _count(os.path.join(out, "two.count")) == 2
    assert os.path.isfile(os.path.join(out, "two.txt"))
    assert not os.path.exists(os.path.join(out, "lock.two.txt"))


def test_force_starts_over(tmp_path):
    out = str(tmp_path)
    _failed_run(out)

    pm = _manager(out, cli=["--force"])
    _step(pm, out, "one")
    _step(pm, out, "two")
    pm.stop_pipeline()

    assert _count(os.path.join(out, "one.count")) == 2
    assert os.path.isfile(os.path.join(out, "two.txt"))


def test_resume_with_force_raises(tmp_path):
    with pytest.raises(ValueError, match="resume and force"):
        _manager(str(tmp_path), resume=True, force=True)
    assert os.listdir(tmp_path) == []


def test_start_point_implies_resume(tmp_path):
    out = str(tmp_path)
    _completed_run(out)

    pm = _manager(out, cli=["--start-point", "later"])
    pm.stop_pipeline()

    assert pm.resume


def test_interrupted_run_continues_with_a_warning(tmp_path):
    out = str(tmp_path)
    pm = _manager(out)
    _step(pm, out, "one")
    # The job is killed while step two holds its lock.
    lock = os.path.join(out, "lock.two.txt")
    pm._create_file(lock)
    pm.locks.append(lock)
    with pytest.raises(KeyboardInterrupt):
        pm._signal_term_handler(None, None)

    # pypiper 0.17 needs -R here.
    pm = _manager(out)
    _step(pm, out, "one")
    _step(pm, out, "two")
    pm.stop_pipeline()

    assert _count(os.path.join(out, "one.count")) == 1
    assert _count(os.path.join(out, "two.count")) == 1
    # Nothing is left that could excuse a later, live lock.
    assert not [f for f in os.listdir(out) if f.startswith(("lock.", "recover."))]


def test_resume_with_no_previous_run_just_runs(tmp_path):
    out = str(tmp_path)
    pm = _manager(out, cli=["--resume"])
    _step(pm, out, "one")
    pm.stop_pipeline()
    assert _count(os.path.join(out, "one.count")) == 1


def test_constructor_switch_survives_unset_cli_flag(tmp_path):
    out = str(tmp_path)
    _completed_run(out)
    pm = _manager(out, cli=[], force=True)
    assert pm.force
    _step(pm, out, "one")
    pm.stop_pipeline()
    assert _count(os.path.join(out, "one.count")) == 2


def test_unknown_constructor_argument_warns(tmp_path):
    with pytest.warns(FutureWarning, match="no_such_option"):
        _manager(str(tmp_path), no_such_option=True)


@pytest.mark.parametrize(
    ("flag", "switch"),
    [("--recover", "resume"), ("-N", "force"), ("--new-start", "force"), ("-F", "always_follow")],
)
def test_old_flags_turn_on_the_new_switch(tmp_path, flag, switch):
    pm = _manager(str(tmp_path), cli=[flag])
    assert {s for s in ("resume", "force", "always_follow") if getattr(pm, s)} == {switch}
    pm.stop_pipeline()
    assert "is deprecated and will be removed in pypiper 0.17" in _log(pm)


@pytest.mark.parametrize(
    ("old", "switch"),
    [("recover", "resume"), ("new_start", "force"), ("force_follow", "always_follow")],
)
def test_old_constructor_names_turn_on_the_new_switch(tmp_path, old, switch):
    with pytest.warns(DeprecationWarning, match=old):
        pm = _manager(str(tmp_path), **{old: True})
    assert {s for s in ("resume", "force", "always_follow") if getattr(pm, s)} == {switch}


def _cleaned_run(out: str) -> None:
    """Leave a finished run whose step one target was deleted by clean_add."""
    pm = _manager(out)
    _step(pm, out, "one")
    pm.clean_add(os.path.join(out, "one.txt"))
    pm.stop_pipeline()
    assert not os.path.exists(os.path.join(out, "one.txt")), "clean_add should have deleted it"


def test_resume_counts_a_cleaned_target_as_done(tmp_path):
    # Files registered with clean_add are deleted when a run succeeds and
    # cannot be restored. A resumed run must not run the step that made one
    # again, because its inputs may be gone too. PEPATAC's --lite runs hit
    # this: -R on a finished run failed indexing a BAM that --lite deleted.
    out = str(tmp_path)
    _cleaned_run(out)
    assert "one.txt" in open(os.path.join(out, NAME + "_cleaned.tsv")).read()

    pm = _manager(out, cli=["-R"])
    _step(pm, out, "one")
    _step(pm, out, "two")
    pm.stop_pipeline()

    assert _count(os.path.join(out, "one.count")) == 1
    assert _count(os.path.join(out, "two.count")) == 1


def test_force_runs_a_cleaned_step_again(tmp_path):
    out = str(tmp_path)
    _cleaned_run(out)

    pm = _manager(out, cli=["--force"])
    assert not os.path.exists(os.path.join(out, NAME + "_cleaned.tsv"))
    _step(pm, out, "one")
    pm.stop_pipeline()

    assert _count(os.path.join(out, "one.count")) == 2
    assert os.path.isfile(os.path.join(out, "one.txt"))
