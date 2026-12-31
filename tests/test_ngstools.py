"""Tests for NGSTools class."""

from pypiper.ngstk import NGSTk, NGSTools


class TestNGSTools:
    """Test the NGSTools class functionality."""

    def test_default_echo_behavior(self):
        """Test that missing tools return their own name (echo behavior)."""
        tools = NGSTools()
        assert tools.samtools == "samtools"
        assert tools.java == "java"
        assert tools.picard == "picard"
        assert tools.bedtools == "bedtools"

    def test_config_override(self):
        """Test that configured tools use the provided paths."""
        tools = NGSTools({"samtools": "/usr/local/bin/samtools", "java": "/usr/bin/java"})
        assert tools.samtools == "/usr/local/bin/samtools"
        assert tools.java == "/usr/bin/java"
        # Non-configured tools still echo
        assert tools.picard == "picard"
        assert tools.bedtools == "bedtools"

    def test_all_annotations_present(self):
        """Test that all 18 expected tool annotations exist."""
        expected_tools = {
            "samtools",
            "java",
            "picard",
            "bedtools",
            "bowtie2",
            "tophat",
            "sambamba",
            "kallisto",
            "macs2",
            "Rscript",
            "spp",
            "fastqc",
            "skewer",
            "trimmomatic",
            "genomeCoverageBed",
            "bedGraphToBigWig",
            "python",
            "scripts_dir",
        }
        assert set(NGSTools.__annotations__.keys()) == expected_tools
        assert len(NGSTools.__annotations__) == 18

    def test_all_tools_initialized(self):
        """Test that all annotated tools are initialized."""
        tools = NGSTools()
        for attr in NGSTools.__annotations__:
            assert hasattr(tools, attr)
            assert getattr(tools, attr) == attr  # echo behavior


class TestNGSTkWithNGSTools:
    """Test NGSTk integration with NGSTools."""

    def test_ngstk_standalone(self):
        """Test NGSTk with no pm or config_file."""
        tk = NGSTk()
        assert isinstance(tk.tools, NGSTools)
        assert tk.tools.samtools == "samtools"
        assert tk.tools.java == "java"

    def test_ngstk_command_building(self):
        """Test that NGSTk builds commands correctly with default tools."""
        tk = NGSTk()
        cmd = tk.samtools_index("test.bam")
        assert cmd == "samtools index test.bam"

    def test_ngstk_with_custom_tools(self):
        """Test NGSTk with a mock pm that has custom tool paths."""

        class MockConfig:
            def __init__(self):
                self.tools = {"samtools": "/opt/samtools/bin/samtools"}
                self.parameters = {}

        class MockPM:
            def __init__(self):
                self.config = MockConfig()
                self.cores = 1

        pm = MockPM()
        tk = NGSTk(pm=pm)
        assert tk.tools.samtools == "/opt/samtools/bin/samtools"
        # Non-configured tools still echo
        assert tk.tools.java == "java"

    def test_ngstk_parameters_are_dict(self):
        """Test that parameters is a plain dict."""
        tk = NGSTk()
        assert isinstance(tk.parameters, dict)
        assert tk.parameters == {}

    def test_ngstk_with_none_config(self):
        """Test NGSTk handles pm with None config gracefully."""

        class MockPM:
            def __init__(self):
                self.config = None
                self.cores = 1

        pm = MockPM()
        tk = NGSTk(pm=pm)
        assert isinstance(tk.tools, NGSTools)
        assert tk.tools.samtools == "samtools"


def test_count_reads_in_peaks_builds_command_for_each_tool():
    """Both tools count reads with -c -L, so the count ignores BED columns (#85)."""
    import pytest

    tk = NGSTk()
    assert (
        tk.count_reads_in_peaks("reads.bam", "peaks.bed", threads=2)
        == "samtools view -@ 2 -c -L peaks.bed reads.bam"
    )
    tk.tools.sambamba = "sambamba"
    assert (
        tk.count_reads_in_peaks("reads.bam", "peaks.bed", threads=2, tool="sambamba")
        == "sambamba view -t 2 -c -L peaks.bed reads.bam"
    )
    with pytest.raises(ValueError):
        tk.count_reads_in_peaks("reads.bam", "peaks.bed", tool="bedtools")


def test_old_frip_methods_build_the_same_commands():
    """The names removed in 0.17 must count reads exactly as before."""
    import pytest

    tk = NGSTk()
    tk.tools.sambamba = "sambamba"
    with pytest.warns(DeprecationWarning, match="simple_frip"):
        assert tk.simple_frip("r.bam", "p.bed", 2) == "samtools view -@ 2 -c -L p.bed r.bam"
    with pytest.warns(DeprecationWarning, match="calculate_frip"):
        assert (
            tk.calculate_frip("r.bam", "p.bed", "out.txt", 2)
            == "sambamba view -t 2 -c -L p.bed r.bam > out.txt"
        )


def test_macs2_genome_size_accepts_names_and_numbers():
    """The -g value comes from the name table, or is the number given."""
    import pytest

    tk = NGSTk()
    assert " -g 2700000000.0 " in tk.macs2_call_peaks("t.bam", "out", "s1", "hg38")
    assert " -g 2652783500 " in tk.macs2_call_peaks("t.bam", "out", "s1", 2652783500)
    assert " -g 1.2e8 " in tk.macs2_call_peaks_atacseq("t.bam", "out", "s1", "1.2e8")
    assert " -g mm " in tk.macs2_call_peaks_atacseq("t.bam", "out", "s1", "mm")
    with pytest.raises(ValueError, match="mm39"):
        tk.macs2_call_peaks("t.bam", "out", "s1", "mm39")


def test_counting_functions_return_integers(tmp_path):
    """Counts come back as int, so callers can do arithmetic on them (#43)."""
    fastq = tmp_path / "reads.fastq"
    fastq.write_text("@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n")
    tk = NGSTk()
    assert tk.count_lines(str(fastq)) == 8
    assert isinstance(tk.count_lines(str(fastq)), int)
    assert tk.count_reads(str(fastq), paired_end=False) == 2
    assert isinstance(tk.count_reads(str(fastq), paired_end=False), int)
    assert tk.count_reads(str(fastq), paired_end=True) == 4
    assert tk.count_reads(str(tmp_path / "reads.txt"), paired_end=False) == -1
