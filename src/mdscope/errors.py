"""Expected, user-correctable failures reported by the CLI without a traceback.

Raise these only at input boundaries (config loading, topology/selection
preflight, optional-backend imports, CLI arguments). Each subclass keeps its builtin base so library
callers that catch ``ValueError``/``FileNotFoundError`` still work.
"""


class UserInputError(Exception):
    """Base marker; ``mdscope`` prints ``mdscope <command>: ...`` and exits 2."""


class ConfigError(UserInputError, ValueError):
    """Invalid configuration file, option, or topology selection."""


class InputPathError(UserInputError, FileNotFoundError):
    """A configuration or configured input file does not exist."""


def needs(what, charge, budget):
    """Say what does not fit: ``charge`` bytes are needed and ``budget`` are available."""
    return f"{what} need {charge:,} bytes of memory, but {budget:,} are available"


class ResourceRefusal(ValueError):
    """One figure needs more bytes than its budget admits.

    Raised only by a figure's own presentation, numerical-read and page-receipt
    budgets. Publication records that figure as skipped and draws the others;
    nothing about the saved evidence is wrong. Integrity and scientific
    compatibility failures are never this type and stay fatal.
    """
