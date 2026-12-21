"""Tests for add_pypiper_args."""

import argparse

import logmuse

from pypiper import add_pypiper_args


def test_composes_with_logmuse_options():
    """A parser that already has the logmuse options is accepted (#192)."""
    parser = add_pypiper_args(logmuse.add_logging_options(argparse.ArgumentParser()))
    for opt in logmuse.LOGGING_CLI_OPTDATA:
        assert sum("--" + opt in a.option_strings for a in parser._actions) == 1
    assert parser.parse_args(["--silent"]).silent is True
