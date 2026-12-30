"""Small live console display with a line-oriented fallback for logs."""

import os
import shutil
import sys
import time
from contextlib import contextmanager


@contextmanager
def terminal(stream):
    """Use cursor movement only on a terminal that supports it."""
    if not stream.isatty():
        yield False
        return
    if os.name != "nt":
        yield os.environ.get("TERM") != "dumb"
        return
    import ctypes
    import msvcrt
    from ctypes import wintypes

    console = ctypes.windll.kernel32
    handle = wintypes.HANDLE(msvcrt.get_osfhandle(stream.fileno()))
    mode = wintypes.DWORD()
    if not console.GetConsoleMode(handle, ctypes.byref(mode)):
        yield False
        return
    enabled = console.SetConsoleMode(handle, mode.value | 4)
    try:
        yield bool(enabled)
    finally:
        if enabled:
            console.SetConsoleMode(handle, mode.value)


def duration(seconds):
    if seconds < 1:
        return f"{seconds:.2f} seconds"
    seconds = round(seconds)
    return "1 second" if seconds == 1 else f"{seconds} seconds"


class Progress:
    """Each stage has an active label, a completion label and a relative weight."""

    def __init__(self, stages, live, stream=None):
        self.stream = stream or sys.stdout
        self.live = live
        self.stages = stages
        self.total = sum(weight for _, _, weight in stages)
        self.completed = []
        self.weight = self.percent = self.lines = 0
        self.detail = ""
        self.started = time.monotonic()
        self.last_draw = self.last_log = -1
        try:
            "✓⏳○🟩⬜✗".encode(self.stream.encoding or "utf8")
            self.ok, self.busy, self.pending, self.error = "✓", "⏳", "○", "✗"
            self.full, self.empty, self.sep = "🟩", "⬜", " — "
        except UnicodeEncodeError:
            self.ok, self.busy, self.pending, self.error = "[OK]", "[..]", "[ ]", "[X]"
            self.full, self.empty, self.sep = "#", "-", " - "

    def _write(self, lines):
        if self.live:
            # Leave a margin for wide glyphs. Wrapping would move the cursor.
            width = max(1, shutil.get_terminal_size().columns - 3)
            prefix = f"\033[{self.lines}A" if self.lines else ""
            for i, line in enumerate(lines):
                if i == 1 and self.full == "🟩":
                    line = line[:width // 2]
                line = line[:width]
                if not i:
                    line = f"\033[1m{line}\033[0m"
                lines[i] = "\r\033[2K" + line
            lines[0] = prefix + lines[0]
            self.lines = len(lines)
        print("\n".join(lines), file=self.stream, flush=True)

    def _draw(self, force=False, failed=None):
        now = time.monotonic()
        if self.live and not force and now - self.last_draw < 0.15:
            return
        n = len(self.completed)
        done = n == len(self.stages)
        active = "" if done else self.stages[n][0]
        if self.detail:
            active += self.sep + self.detail
        if not self.live:
            if failed:
                self._write([f"{self.error} {failed}{self.sep}{active}"])
            elif not done and (force or self.percent >= self.last_log + 10):
                self._write([f"{self.busy} {active} ({self.percent}%)"])
                self.last_log = self.percent
            return
        elapsed = now - self.started
        filled = self.percent // 10
        heading = failed or ("Reproduction complete" if done else "Reproduction in progress")
        lines = [
            f"{heading}{self.sep}{self.percent}%",
            self.full * filled + self.empty * (10 - filled),
            "Elapsed: " + duration(elapsed),
            "",
            *[f"{self.ok} {item}" for item in self.completed],
        ]
        if not done:
            lines.append(f"{self.error if failed else self.busy} {active}")
            lines.extend(f"{self.pending} {label}" for label, _, _ in self.stages[n + 1:])
        self._write(lines)
        self.last_draw = now

    def start(self):
        self._draw(force=True)

    def update(self, fraction, detail):
        weight = self.stages[len(self.completed)][2]
        value = 100 * (self.weight + weight * min(1, fraction)) / self.total
        self.percent = max(self.percent, min(99, int(value)))
        self.detail = detail
        self._draw()

    def advance(self, detail=""):
        _, label, weight = self.stages[len(self.completed)]
        self.completed.append(label + (self.sep + detail if detail else ""))
        self.weight += weight
        self.detail = ""
        self.percent = int(100 * self.weight / self.total)
        if not self.live:
            self._write([f"{self.ok} {self.completed[-1]} ({self.percent}%)"])
        self._draw(force=True)

    def fail(self, interrupted=False):
        self._draw(force=True, failed="Reproduction interrupted" if interrupted else "Reproduction failed")

    def summary(self, fields):
        if len(self.completed) != len(self.stages):
            raise RuntimeError("Verification incomplete")
        title = self.ok + " Computationally reproduced"
        if self.live:
            title = f"\033[1m{title}\033[0m"
        lines = [title, ""]
        for key, value in fields:
            lines.append(key + self.sep + str(value))
        lines.append("Duration" + self.sep + duration(time.monotonic() - self.started))
        print("\n" + "\n".join(lines), file=self.stream, flush=True)
