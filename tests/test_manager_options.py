"""Tests for test mode, pipestat pass-through options and failed-stage tracking."""

import argparse
import glob
import os

import pypiper
from pypiper import Pipeline, Stage


def _flags(folder):
    return sorted(os.path.basename(f) for f in glob.glob(os.path.join(folder, "*.flag")))


def test_testmode_leaves_status_results_and_files_alone(tmp_path):
    """A dry run must not mark a sample completed or delete its files."""
    out = str(tmp_path)
    keep = os.path.join(out, "intermediate.txt")
    target = os.path.join(out, "made.txt")
    with open(keep, "w") as f:
        f.write("from an earlier real run")

    parser = pypiper.add_pypiper_args(argparse.ArgumentParser(), groups=["pypiper"])
    pm = pypiper.PipelineManager("dry", out, args=parser.parse_args(["--testmode"]), multi=True)
    pm.run("echo hi > " + target, target=target)
    pm.clean_add(keep)
    pm.stop_pipeline()

    assert not os.path.exists(target)
    assert os.path.exists(keep)
    assert _flags(out) == []
    assert pm.get_stat("Success") is None


def test_testmode_skips_follow_functions(tmp_path):
    """A dry run makes no files, so it must not call the function that reads them."""
    out = str(tmp_path)
    target = os.path.join(out, "made.txt")
    called = []

    def follow():
        called.append(True)
        open(target).close()

    parser = pypiper.add_pypiper_args(argparse.ArgumentParser(), groups=["pypiper"])
    pm = pypiper.PipelineManager("dry", out, args=parser.parse_args(["--testmode"]), multi=True)
    pm.run("echo hi > " + target, target=target, follow=follow)
    pm.stop_pipeline()

    assert called == []


def test_pipestat_kwargs_reach_pipestat(tmp_path):
    """Options given in pipestat_kwargs are used when pipestat is set up."""
    out = str(tmp_path / "out")
    flag_dir = str(tmp_path / "flags")
    os.makedirs(flag_dir)
    pm = pypiper.PipelineManager("kw", out, multi=True, pipestat_kwargs={"flag_file_dir": flag_dir})
    pm.stop_pipeline()

    assert _flags(out) == []
    assert len(_flags(flag_dir)) == 1


def test_pipeline_records_nofail_stages_that_failed(tmp_path):
    """A nofail stage that fails is listed in Pipeline.failed, and the run goes on."""
    ran = []

    def good():
        ran.append("good")

    def bad():
        raise RuntimeError("boom")

    class P(Pipeline):
        def stages(self):
            return [Stage(bad, name="bad", nofail=True), Stage(good, name="good")]

    p = P(name="st", outfolder=str(tmp_path), multi=True)
    p.run()

    assert ran == ["good"]
    assert [s.name for s in p.failed] == ["bad"]
