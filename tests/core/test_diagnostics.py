import io
import logging
from threading import Event, enumerate as enumerate_threads

import pytest

from mdscope.core.diagnostics import CommandHandler, Progress, phase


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


class Watched(io.StringIO):
    """A text stream that is or is not a terminal."""

    def __init__(self, tty):
        super().__init__()
        self.tty = tty

    def isatty(self):
        return self.tty


def _phase(tty, seconds, *, level=logging.INFO, fail=False):
    """The output of a phase that reports three times, ``seconds`` apart on a controlled clock."""
    output, reported, times = Watched(tty), Event(), []

    class Counted(CommandHandler):
        def emit(self, record):
            super().emit(record)
            if len(times) >= 4:
                reported.set()

    def clock():
        times.append(seconds * len(times))
        return times[-1]

    logger = logging.Logger("test-phase", level)
    logger.addHandler(Counted(output))
    with phase(logger, "reading", clock=clock, interval=.001):
        if level <= logging.INFO:
            assert reported.wait(10)
        if fail:
            raise ValueError("unreadable")
    return output.getvalue()


def test_a_terminal_shows_a_running_phase_and_clears_it():
    body = _phase(True, 1)
    assert "reading  elapsed 0:01\r" in body and "reading  elapsed 0:02\r" in body
    assert body.endswith("\r\x1b[2K") and "\n" not in body


def test_a_job_log_reports_only_phases_that_last_and_no_more_than_every_30_seconds():
    lines = _phase(False, 20).splitlines()
    assert lines[0] == "INFO reading  elapsed 0:40"
    assert "INFO reading  elapsed 1:00" not in lines  # 20 seconds after the previous line
    assert "finished" in lines[-1] and not any("\r" in line or "\x1b" in line for line in lines)
    assert _phase(False, .001) == ""


def test_a_quiet_or_failed_phase_leaves_no_reporting_thread():
    assert _phase(True, 1, level=logging.WARNING) == ""
    with pytest.raises(ValueError, match="unreadable"):
        _phase(True, 1, fail=True)
    assert not [thread for thread in enumerate_threads() if thread.name == "mdscope-elapsed-time"]
