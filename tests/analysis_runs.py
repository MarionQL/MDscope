"""Group programmatically built runs into the ``analyses`` hierarchy.

Many tests build one family's runs in a loop or from a helper that also
chooses each run's estimator, carrying it as an ``estimator`` entry beside
the options. ``nested`` places those runs where the YAML puts them,
``{family: {estimator: {run: options}}}``; the configuration itself has no
``estimator`` key.
"""


def nested(family, runs):
    """``{family: {estimator: {run: options}}}`` from ``{run: {"estimator": estimator, **options}}``."""
    out = {}
    for name, run in runs.items():
        options = dict(run)
        out.setdefault(options.pop("estimator"), {})[name] = options
    return {family: out}
