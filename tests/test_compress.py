"""Tests for the compress list: compress_add and restoring files on a rerun."""

import gzip
import os

import pytest

import pypiper


def _lines(path):
    """Number of lines in a counter file, which is how many times a command ran."""
    if not os.path.exists(path):
        return 0
    with open(path) as f:
        return len(f.readlines())


def _pipeline(out, later_step=False, clean=False, compress=True, **kwargs):
    """Run a small pipeline: make big.txt, optionally read it in a later step.

    Each command adds a line to its own counter file when it really runs.
    """
    big = os.path.join(out, "big.txt")
    later = os.path.join(out, "later.txt")
    pm = pypiper.PipelineManager("comp", out, multi=True, **kwargs)
    pm.run(f"echo ran >> {out}/made.count; echo data > {big}", target=big)
    if clean:
        pm.clean_add(big)
    if compress:
        pm.compress_add(big)
    if later_step:
        pm.run(f"echo ran >> {out}/later.count; cat {big} > {later}", target=later)
    return pm, big, later


def test_completed_run_compresses_and_rerun_skips(tmp_path):
    """The file is compressed at the end; a rerun does not repeat its command."""
    out = str(tmp_path)
    pm, big, _ = _pipeline(out)
    pm.stop_pipeline()

    assert not os.path.exists(big)
    with gzip.open(big + ".gz", "rt") as f:
        assert f.read() == "data\n"

    # On the rerun the target is restored at its step, so pipeline code that
    # reads the file directly finds it. It is compressed again at the end.
    pm, big, _ = _pipeline(out, resume=True)
    with open(big) as f:
        assert f.read() == "data\n"
    pm.stop_pipeline()

    assert _lines(os.path.join(out, "made.count")) == 1
    assert not os.path.exists(big)
    assert os.path.isfile(big + ".gz")


def test_rerun_restores_file_for_a_later_step(tmp_path):
    """A later step that must run gets the plain file, which is compressed again."""
    out = str(tmp_path)
    pm, big, later = _pipeline(out)
    pm.stop_pipeline()

    pm, big, later = _pipeline(out, later_step=True, resume=True)
    pm.stop_pipeline()

    assert _lines(os.path.join(out, "made.count")) == 1
    assert _lines(os.path.join(out, "later.count")) == 1
    with open(later) as f:
        assert f.read() == "data\n"
    assert not os.path.exists(big)
    assert os.path.isfile(big + ".gz")

    # A third run has nothing to do and still sees the first target as done.
    pm, big, later = _pipeline(out, later_step=True, resume=True)
    pm.stop_pipeline()

    assert _lines(os.path.join(out, "made.count")) == 1
    assert _lines(os.path.join(out, "later.count")) == 1
    assert not os.path.exists(big)


def test_failed_run_compresses_nothing(tmp_path):
    out = str(tmp_path)
    pm, big, _ = _pipeline(out)
    with pytest.raises(RuntimeError):
        pm.fail_pipeline(RuntimeError("boom"))

    assert os.path.isfile(big)
    assert not os.path.exists(big + ".gz")


def test_file_on_clean_list_is_deleted_not_compressed(tmp_path):
    out = str(tmp_path)
    pm, big, _ = _pipeline(out, clean=True)
    pm.stop_pipeline()

    assert not os.path.exists(big)
    assert not os.path.exists(big + ".gz")


def test_dirty_compresses_nothing(tmp_path):
    out = str(tmp_path)
    pm, big, _ = _pipeline(out, dirty=True)
    pm.stop_pipeline()

    assert os.path.isfile(big)
    assert not os.path.exists(big + ".gz")


def test_gz_that_pypiper_did_not_make_is_not_a_target(tmp_path):
    """A pipeline's own .gz file does not stand in for the missing target."""
    out = str(tmp_path)
    with gzip.open(os.path.join(out, "big.txt.gz"), "wt") as f:
        f.write("made by something else\n")

    pm, big, _ = _pipeline(out, compress=False)
    pm.stop_pipeline()

    assert _lines(os.path.join(out, "made.count")) == 1
    with open(big) as f:
        assert f.read() == "data\n"
