"""CLI surface smoke tests.

These exist because of a real miss: `cli.py` was the one module no test imported, so a
syntax error in it survived a fully green suite and only surfaced when a long run
crashed on startup. Importing the module and building the parser is cheap and catches
that whole class of failure.
"""

from __future__ import annotations

import pytest

from sirna_ot import cli

EXPECTED_COMMANDS = {
    "doctor",
    "fetch",
    "verify",
    "extract",
    "enumerate",
    "labels",
    "score",
}


def test_module_imports_and_parser_builds():
    parser = cli.build_parser()
    assert parser is not None


def test_every_command_is_registered_and_has_a_handler():
    parser = cli.build_parser()
    subparsers = [
        action
        for action in parser._actions
        if isinstance(action, __import__("argparse")._SubParsersAction)
    ]
    assert subparsers, "the CLI should expose subcommands"
    choices = subparsers[0].choices
    assert EXPECTED_COMMANDS <= set(choices), sorted(set(choices))
    for name, sub in choices.items():
        parsed = sub.parse_known_args([])[0]
        assert hasattr(parsed, "func"), f"{name} has no handler"


@pytest.mark.parametrize(
    "argv",
    [
        ["labels", "--split", "test"],
        ["score", "--label-strategy", "transcript_level"],
        ["score", "--with-near-match"],
        ["enumerate", "--guide", "ACGT"],
        ["extract", "--species", "human_refseq"],
    ],
)
def test_representative_invocations_parse(argv):
    args = cli.build_parser().parse_args(argv)
    assert callable(args.func)


def test_score_rejects_an_unknown_split_choice():
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["score", "--split", "nonsense"])


def test_every_command_handler_is_callable_on_the_module():
    """Catches a handler renamed in one place and not the other."""
    for name in EXPECTED_COMMANDS:
        attr = f"cmd_{name}"
        assert hasattr(cli, attr), f"missing {attr}"
        assert callable(getattr(cli, attr))
