"""Starts the worker outside Blender and follows it. Blender stays usable while Moris runs."""

from __future__ import annotations

import json
import os
import queue
import subprocess
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path


def tools_folder() -> Path | None:
    """The folder ``tools`` of the checkout this add-on was installed from, if it is still in one."""
    folder = Path(__file__).resolve().parents[3]
    return folder if (folder / "moris_cad/addon/worker.py").is_file() else None


@dataclass
class Run:
    """One run of the worker. ``update`` has to be called now and then to hear from it."""

    folder: Path
    stage: str = "Starting"
    warnings: list[str] = field(default_factory=list)
    part: dict | None = None  # the report of the whole part, before an optimization
    designs: list[dict] = field(default_factory=list)  # of an optimization, as they come
    error: str = ""
    done: dict | None = None
    started: float = field(default_factory=time.monotonic)
    _process: subprocess.Popen | None = None
    _stopped: bool = False
    _lines: queue.Queue = field(default_factory=queue.Queue)

    @property
    def busy(self) -> bool:
        return self.done is None and not self.error

    @property
    def seconds(self) -> float:
        return time.monotonic() - self.started

    def start(self, python: str, tools: Path, options: list[str]) -> None:
        """Start the worker with the interpreter ``python``."""
        command = [python, "-m", "moris_cad.addon.worker", str(self.folder), "--with-parent", *options]
        # Settings of Blender's own Python would break another one.
        environment = {key: value for key, value in os.environ.items() if key not in ("PYTHONHOME", "PYTHONPATH")}
        environment |= {"PYTHONPATH": str(tools), "PYTHONUNBUFFERED": "1", "PYTHONIOENCODING": "utf-8"}
        hidden = {"creationflags": subprocess.CREATE_NO_WINDOW} if os.name == "nt" else {}
        try:
            # The worker ends itself and Moris when its input closes. That also happens if Blender crashes.
            self._process = subprocess.Popen(command, env=environment, cwd=self.folder, stdin=subprocess.PIPE,
                                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8",
                                             errors="replace", **hidden)
        except OSError as error:
            self.error = f"Cannot start {python}: {error.strerror}. Set Python in the add-on's preferences."
            return
        threading.Thread(target=self._listen, args=(self._process,), daemon=True).start()

    def _listen(self, process: subprocess.Popen) -> None:
        for line in process.stdout:
            self._lines.put(line.rstrip())
        process.wait()
        self._lines.put(None)

    def update(self) -> None:
        """Take in what the worker printed since the last call."""
        other = []
        while self.busy:
            try:
                line = self._lines.get_nowait()
            except queue.Empty:
                return
            if line is None:
                self.error = "Stopped." if self._stopped else "The worker stopped without a result. " + " ".join(other[-3:])
                return
            try:
                message = json.loads(line)
            except ValueError:
                message = None
            if not isinstance(message, dict):
                other.append(line)  # a traceback, or a missing package
                continue
            if self._stopped:
                continue
            self.stage = message.get("stage", self.stage)
            self.error = message.get("error", self.error)
            self.done = message.get("done", self.done)
            self.part = message.get("part", self.part)
            if "design" in message:
                self.designs.append(message["design"])
            if "warning" in message:
                self.warnings.append(message["warning"])

    def stop(self) -> None:
        """Ask the worker to end Moris and itself. The run is busy until it has, so that the next one does not meet its remains."""
        if self._process is not None and self.busy:
            self.stage, self._stopped = "Stopping", True
            self._process.stdin.close()
