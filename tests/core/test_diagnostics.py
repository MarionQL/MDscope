import io
import logging

import pytest

from mdscope.core.diagnostics import CommandHandler, Progress


@pytest.mark.parametrize("tty", [True, False])
def test_progress_rate_eta_and_logging_between_updates(tty):
    class Stream(io.StringIO):
        def isatty(self):
            return tty

    output = Stream()
    logger = logging.Logger("test-progress", logging.INFO)
    logger.addHandler(CommandHandler(output))
    now = 0
    progress = Progress(logger, "sampled frames", 20, committed=5, clock=lambda: now)
    assert "5/20" in output.getvalue() and "5 already committed" in output.getvalue()
    assert "ETA" not in output.getvalue()
    now = 0.5
    progress.update(6)
    assert "6/20" not in output.getvalue()
    now = 4
    progress.update(7)
    assert ("7/20  elapsed 0:04  ETA 0:26" in output.getvalue()) is tty
    logger.warning("important")
    now = 32
    progress.update(13)
    progress.update(20)
    body = output.getvalue()
    assert "WARNING important\n" in body
    assert "13/20  elapsed 0:32  ETA 0:28" in body
    assert body.endswith("20/20  elapsed 0:32\n")
    assert ("\r" in body) is tty
    assert ("\x1b" in body) is tty
