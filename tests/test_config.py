"""Strict config sections: load() rejects unknown keys, validate() requires the rest."""

import pytest

from pypiper import ConfigError, Section, ToolParams


class Tools(Section):
    samtools: str
    picard: str


class Parameters(Section):
    mito_names: list
    samtools: ToolParams


class Resources(Section):
    genome_config: str
    genome_index: str
    blacklist: str | None = None


def test_values_come_from_the_file():
    tools = Tools.load({"samtools": "/opt/samtools", "picard": "${PICARD}"}, "tools")
    tools.validate()
    assert tools.samtools == "/opt/samtools"
    assert tools.picard == "${PICARD}"  # environment variables are left alone
    assert tools.items() == [("samtools", "/opt/samtools"), ("picard", "${PICARD}")]


def test_nested_tool_params():
    param = Parameters.load({"mito_names": ["chrM"], "samtools": {"params": "-q 10"}})
    param.validate()
    assert param.samtools.params == "-q 10"


def test_unknown_key_fails_at_load():
    with pytest.raises(ConfigError, match="tools: unknown keys: samtols"):
        Tools.load({"samtools": "s", "picard": "p", "samtols": "typo"}, "tools")


def test_unknown_nested_key_names_the_path():
    with pytest.raises(ConfigError, match=r"parameters\.samtools: unknown keys: parms"):
        Parameters.load({"mito_names": [], "samtools": {"parms": "-q 10"}}, "parameters")


def test_key_set_at_run_time_satisfies_validate():
    res = Resources.load({"genome_config": "g.yaml"}, "resources")
    with pytest.raises(ConfigError, match="not set: resources.genome_index$"):
        res.validate()
    res.genome_index = "/genomes/hg38"
    res.validate()
    assert res.blacklist is None  # a key with a default may stay as it is


def test_validate_reports_every_unset_key_including_nested():
    param = Parameters.load({"samtools": {}}, "parameters")
    with pytest.raises(
        ConfigError, match="not set: parameters.mito_names, parameters.samtools.params"
    ):
        param.validate()


def test_reading_an_unset_key_is_an_error():
    res = Resources.load({}, "resources")
    with pytest.raises(ConfigError, match="resources.genome_index is not set"):
        res.genome_index


def test_undeclared_key_cannot_be_set_or_read():
    res = Resources.load({"genome_config": "g.yaml"}, "resources")
    with pytest.raises(AttributeError, match="no config key 'genome_idx'"):
        res.genome_idx = "typo"
    with pytest.raises(AttributeError, match="no config key 'genome_idx'"):
        res.genome_idx


def test_file_may_set_a_key_the_pipeline_usually_fills():
    res = Resources.load({"genome_config": "g.yaml", "genome_index": "/pinned"}, "resources")
    res.validate()
    assert res.genome_index == "/pinned"


def test_null_does_not_satisfy_a_required_key():
    res = Resources.load({"genome_config": "g.yaml", "genome_index": None}, "resources")
    with pytest.raises(ConfigError, match="not set: resources.genome_index$"):
        res.validate()


def test_unset_key_looks_absent_to_hasattr_and_getattr_default():
    res = Resources.load({}, "resources")
    assert not hasattr(res, "genome_index")
    assert getattr(res, "genome_index", "fallback") == "fallback"


def test_mutable_default_is_rejected():
    with pytest.raises(TypeError, match="Shared.names"):

        class Shared(Section):
            names: list = []


class TestManagerValidatesConfig:
    """The manager checks loaded sections before it runs the first command."""

    @pytest.fixture
    def pm(self, get_pipe_manager, tmp_path):
        cfg = tmp_path / "pipe.yaml"
        cfg.write_text("tools:\n  samtools: samtools\nresources:\n  genome_config: g.yaml\n")
        pm = get_pipe_manager(name="cfg-validate", config_file=str(cfg))
        yield pm
        pm.stop_pipeline()

    def test_first_command_fails_while_a_required_key_is_unset(self, pm, tmp_path):
        res = pm.load_config(Resources, "resources")
        target = tmp_path / "out.txt"
        with pytest.raises(ConfigError, match="not set: resources.genome_index"):
            pm.run(f"touch {target}", target=str(target))
        assert not target.exists()
        res.genome_index = "/genomes/hg38"
        pm.run(f"touch {target}", target=str(target))
        assert target.exists()

    def test_unknown_key_in_file_fails_at_load_config(self, pm):
        with pytest.raises(ConfigError, match="tools: unknown keys: samtools"):
            pm.load_config(ToolParams, "tools")

    def test_missing_section_loads_empty(self, pm):
        param = pm.load_config(Parameters, "parameters")
        assert param.items() == []
        param.mito_names = ["chrM"]
        param.samtools = ToolParams(params="-q 10")
