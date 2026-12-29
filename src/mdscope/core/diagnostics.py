"""Shared command diagnostics. Scientific evidence and identities do not depend on them."""
from contextlib import contextmanager
import logging
from threading import Event, Thread
from time import monotonic

PLAIN_SECONDS = 30  # shortest time between progress lines in job logs


def warning(logger, code, message, **context):
    """Log one diagnostic and return the same structured record for the owning receipt."""
    record = {"code": code, "message": message, "context": context}
    log_warning(logger, record)
    return record


def log_warning(logger, record):
    code, message, context = record["code"], record["message"], record["context"]
    label = " ".join(f"{key}={value}" for key, value in context.items())
    logger.warning("%s%s: %s", code, f" ({label})" if label else "", message,
                   extra={"diagnostic": record})


def _duration(seconds):
    minutes, seconds = divmod(int(seconds + 0.5), 60)
    hours, minutes = divmod(minutes, 60)
    return f"{hours}:{minutes:02d}:{seconds:02d}" if hours else f"{minutes}:{seconds:02d}"


class Progress:
    """Rate-limited progress for a known work count, starting at committed work."""

    def __init__(self, logger, label, total, *, committed=0, clock=monotonic):
        self.logger, self.label, self.total = logger, label, total
        self.committed, self.clock = committed, clock
        self.active = logger.isEnabledFor(logging.INFO)
        self.started = self.last = clock()
        self._report(committed, self.started)

    def update(self, done):
        if not self.active:
            return
        now = self.clock()
        if done == self.total or now - self.last >= 1:
            self._report(done, now)

    def _report(self, done, now):
        if not self.active:
            return
        elapsed, advanced = now - self.started, done - self.committed
        eta = (elapsed * (self.total - done) / advanced
               if advanced >= 2 and elapsed >= 2 and done < self.total else None)
        message = f"{self.label}  {done}/{self.total}  elapsed {_duration(elapsed)}"
        if eta is not None:
            message += f"  ETA {_duration(eta)}"
        if done == self.committed and self.committed:
            message += f"  ({self.committed} already committed)"
        self.logger.info(message, extra={"progress": (done, self.total), "progress_time": now,
                                         "progress_initial": done == self.committed})
        self.last = now


@contextmanager
def phase(logger, label, *, clock=monotonic, interval=1):
    """Report the elapsed time of work without a measurable total, from a thread, while the block runs.

    A failed block reports nothing more: its error follows.
    """
    if not logger.isEnabledFor(logging.INFO):
        yield
        return
    started, stop = clock(), Event()

    def report(finished=False):
        now = clock()
        logger.info(f"{label}{'  finished' if finished else ''}  elapsed {_duration(now - started)}",
                    extra={"phase": (now - started, finished), "progress_time": now})

    def beat():
        while not stop.wait(interval):
            report()

    thread = Thread(target=beat, name="mdscope-elapsed-time", daemon=True)
    thread.start()
    try:
        yield
    finally:
        stop.set()
        thread.join()
    if clock() - started >= interval:
        report(finished=True)


class CommandHandler(logging.StreamHandler):
    """Use a single terminal line for progress, or periodic plain lines in job logs."""

    def __init__(self, stream):
        super().__init__(stream)
        self.terminal = stream.isatty()
        self.line = False
        self.last_plain = float("-inf")
        self.setFormatter(logging.Formatter("%(levelname)s %(message)s"))

    def emit(self, record):
        self.clear_progress()
        if hasattr(record, "phase"):
            self._emit_phase(record)
            return
        progress = getattr(record, "progress", None)
        if not progress:
            super().emit(record)
            return
        done, total = progress
        if not self.terminal:
            if record.progress_initial or done == total or record.progress_time - self.last_plain >= PLAIN_SECONDS:
                super().emit(record)
                self.last_plain = record.progress_time
            return
        filled = 20 * done // max(1, total)
        ending = "\n" if done == total else "\r"
        self.stream.write(f"[{'#' * filled}{'-' * (20 - filled)}] {record.getMessage()}{ending}")
        self.flush()
        self.line = ending == "\r"

    def _emit_phase(self, record):
        """A terminal shows the running phase on its transient line; a job log only phases that last."""
        elapsed, finished = record.phase
        if self.terminal:
            if not finished:
                self.stream.write(f"{record.getMessage()}\r")
                self.flush()
                self.line = True
            return
        if elapsed >= PLAIN_SECONDS and (finished or record.progress_time - self.last_plain >= PLAIN_SECONDS):
            super().emit(record)
            self.last_plain = record.progress_time

    def clear_progress(self):
        if self.line:
            self.stream.write("\r\x1b[2K")
            self.flush()
            self.line = False
