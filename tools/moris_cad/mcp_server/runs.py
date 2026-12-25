"""Starts Moris runs and reports on them."""

import json
import os
import re
import secrets
import shutil
import socket
import subprocess
import sys
import threading
import time
import xml.etree.ElementTree as ElementTree
from pathlib import Path, PurePosixPath, PureWindowsPath

from . import exodus, supervisor
from .config import Config
from .workspace import Workspace, WorkspaceError

RUN_ID = re.compile(r"\d{8}-\d{6}-[0-9a-f]{6}")
FINAL_STATES = {"succeeded", "failed", "cancelled"}
# The supervisor touches its heartbeat several times a second, except while it
# stops a run, which can take a little over a minute with a slow Docker daemon.
LOST_AFTER_S = 90
MAX_XML_BYTES = 10 * 1024**2
MAX_WAIT_S = 30
MESHGEN_ROOT = "MeshGenerationParameterList"


class RunError(ValueError):
    """The request cannot be carried out."""


def _error_lines(log: str) -> list[str]:
    """The last Moris error block, or the message of an uncaught exception."""
    start = log.rfind("Moris encountered an error")
    if start >= 0:
        lines = []
        for line in log[start:].splitlines()[1:]:
            text = line.partition("***")[2].strip()
            if text.startswith("----"):
                break
            if text:
                lines.append(text)
        return lines[:20]
    return [line.strip() for line in log.splitlines() if "what():" in line][-1:]


class RunManager:
    def __init__(self, config: Config, workspace: Workspace):
        self.config, self.workspace = config, workspace
        self._lock = threading.Lock()
        self._supervisors: list[subprocess.Popen] = []

    @property
    def folder(self) -> Path:
        # Resolved on each use, so a link put here later cannot redirect runs.
        return self.workspace.resolve("runs")

    # -- starting ----------------------------------------------------------

    def start(
        self,
        input_file: str,
        extra_files: list[str] | None = None,
        processes: int = 1,
        time_limit_s: int | None = None,
    ) -> dict:
        config = self.config
        if not 1 <= processes <= config.max_processes:
            raise RunError(f"processes must be between 1 and {config.max_processes}")
        limit = config.default_time_limit_s if time_limit_s is None else time_limit_s
        if not 1 <= limit <= config.max_time_limit_s:
            raise RunError(f"time_limit_s must be between 1 and {config.max_time_limit_s}")
        program = config.executable()
        if program is None:
            wanted = "docker" if config.backend == "docker" else config.moris_binary
            raise RunError(f"{wanted!r} was not found, so nothing can be run")

        source = self.workspace.file(input_file)
        files, mode = self._collect_inputs(source)
        for name in extra_files or []:
            path = self.workspace.file(name)
            files[self._name_beside(source, path)] = path

        with self._lock:
            active = [run["run_id"] for run in self.all() if run["state"] not in FINAL_STATES | {"lost"}]
            if len(active) >= config.max_concurrent_runs:
                raise RunError(f"already running: {', '.join(active)}. Wait for it or cancel it first")

            run_id = f"{time.strftime('%Y%m%d-%H%M%S', time.gmtime())}-{secrets.token_hex(3)}"
            folder = self.folder / run_id
            work = folder / "work"
            command, environment, stop_command = self._command(program, run_id, work, source.name, mode, processes)
            work.mkdir(parents=True)
            for name, path in files.items():
                (work / name).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, work / name)

            supervisor.write_json(
                folder / "request.json",
                {
                    "input_file": self.workspace.relative(source),
                    "mode": mode,
                    "backend": config.backend,
                    "processes": processes,
                    "inputs": sorted(files),
                    "command": command,
                    "stop_command": stop_command,
                    "environment": environment,
                    "time_limit_s": limit,
                    "max_run_bytes": config.max_run_bytes,
                },
            )
            supervisor.write_json(folder / "state.json", {"state": "starting", "started_at": time.time()})
            self._launch_supervisor(folder)
        return self.status(run_id)

    def _launch_supervisor(self, folder: Path) -> None:
        detach = {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP} if os.name == "nt" else {"start_new_session": True}
        with (folder / "supervisor.txt").open("wb") as errors:
            process = subprocess.Popen(
                # -I keeps files in the workspace from being imported as modules.
                [sys.executable, "-I", os.path.abspath(supervisor.__file__), str(folder)],
                cwd=folder,
                stdin=subprocess.DEVNULL,
                stdout=errors,
                stderr=errors,
                **detach,
            )
        self._supervisors = [old for old in self._supervisors if old.poll() is None] + [process]

    def _name_beside(self, source: Path, path: Path) -> str:
        """Where `path` goes in the run folder, relative to the input file."""
        if not path.is_relative_to(source.parent):
            raise RunError(f"{path.name} must be in the same folder as {source.name} or below it")
        return path.relative_to(source.parent).as_posix()

    def _collect_inputs(self, source: Path) -> tuple[dict[str, Path], str]:
        """The input file and the files it names, keyed by place in the run folder, and the mode."""
        files = {source.name: source}
        if source.suffix == ".so":
            if not self.config.allow_shared_objects:
                raise RunError(
                    "a .so input runs native code, which this server does not allow. "
                    "Set allow_shared_objects in its settings to permit it"
                )
            return files, "analysis"
        if source.suffix != ".xml":
            raise RunError("the input must be an .xml or .so file")

        if source.stat().st_size > MAX_XML_BYTES:
            raise RunError(f"the input is larger than {MAX_XML_BYTES} bytes")
        text = source.read_bytes()
        if b"<!DOCTYPE" in text or b"<!ENTITY" in text:
            raise RunError("the input must not contain a DOCTYPE or entities")
        try:
            root = ElementTree.fromstring(text)
        except ElementTree.ParseError as error:
            raise RunError(f"the input is not valid XML: {error}") from error

        for element in root.iter():
            for value in (element.text or "", *element.attrib.values()):
                for word in filter(None, map(str.strip, re.split(r"[,;\n]", value))):
                    self._add_reference(source, element.tag, word, files)
        return files, "meshgen" if root.tag == MESHGEN_ROOT else "analysis"

    def _add_reference(self, source: Path, tag: str, word: str, files: dict[str, Path]) -> None:
        posix, windows = PurePosixPath(word), PureWindowsPath(word)
        if posix.is_absolute() or windows.root or ".." in posix.parts + windows.parts:
            raise RunError(f"<{tag}> must name files relative to the input, without '..': {word!r}")
        try:
            path = self.workspace.resolve(str(source.parent / word))
            if path.is_file():
                files[posix.as_posix()] = path
            elif tag == "FileName":
                raise RunError(f"<{tag}> names a file that does not exist: {word!r}")
        except WorkspaceError as error:
            raise RunError(f"<{tag}>: {error}") from error
        except OSError:
            pass  # too long to be a file name, so it is ordinary text

    def _command(
        self, program: str, run_id: str, work: Path, input_name: str, mode: str, processes: int
    ) -> tuple[list[str], dict[str, str], list[str] | None]:
        """The argument list, extra environment, and a command that stops the run."""
        config = self.config
        # "./" keeps a file name that starts with "-" from being read as a flag.
        arguments = (["--meshgen"] if mode == "meshgen" else []) + [f"./{input_name}"]
        launcher = [word.replace("{n}", str(processes)) for word in config.mpi_launcher] if processes > 1 else []

        # Moris reads PWD to find its input, and prints USER and HOSTNAME without
        # checking that they are set.
        if config.backend == "local":
            environment = {
                "PWD": str(work),
                "USER": os.environ.get("USER") or "moris",
                "HOSTNAME": os.environ.get("HOSTNAME") or socket.gethostname(),
            }
            return [*launcher, program, *arguments], environment, None

        if "," in str(work):
            raise RunError("Docker cannot mount a workspace whose path contains a comma")
        name = f"moris-cad-{run_id}"
        inside = [*launcher, config.docker_binary, *arguments]
        command = [
            program, "run", "--rm", "--init", "--name", name,
            "--network", "none",
            "--cap-drop", "ALL",
            "--security-opt", "no-new-privileges",
            "--memory", config.docker_memory,
            "--cpus", str(config.docker_cpus),
            "--pids-limit", "512",
            "--shm-size", "1g",  # Open MPI fails with Docker's 64 MB default
            "--mount", f"type=bind,source={work},target=/work",
            "--workdir", "/work",
            "--env", "PWD=/work",
            "--env", "USER=moris",
            "--env", "HOSTNAME=moris",
        ]  # fmt: skip
        if hasattr(os, "getuid"):
            # Otherwise the output files belong to root.
            command += ["--user", f"{os.getuid()}:{os.getgid()}"]
        command += ["--entrypoint", inside[0], config.docker_image, *inside[1:]]
        return command, {}, [program, "rm", "--force", name]

    # -- reporting ---------------------------------------------------------

    def _run_folder(self, run_id: str) -> Path:
        if not RUN_ID.fullmatch(run_id) or not (self.folder / run_id / "state.json").is_file():
            raise RunError(f"unknown run {run_id!r}")
        return self.workspace.resolve(f"runs/{run_id}")

    @staticmethod
    def _read(path: Path) -> dict:
        return json.loads(path.read_text(encoding="utf-8"))

    def all(self) -> list[dict]:
        """Every run in the workspace, newest first."""
        if not self.folder.is_dir():
            return []
        names = sorted((entry.name for entry in self.folder.iterdir() if RUN_ID.fullmatch(entry.name)), reverse=True)
        return [self._state(self.folder / name) for name in names if (self.folder / name / "state.json").is_file()]

    def _state(self, folder: Path) -> dict:
        state = self._read(folder / "state.json")
        request = self._read(folder / "request.json")
        if state["state"] not in FINAL_STATES:
            beat = folder / "heartbeat"
            last = beat.stat().st_mtime if beat.exists() else state["started_at"]
            if time.time() - last > LOST_AFTER_S:
                state.update(state="lost", reason="the process that watched this run is gone, so its result is unknown")
        result = {
            "run_id": folder.name,
            "state": state["state"],
            "reason": state.get("reason"),
            "exit_code": state.get("exit_code"),
            "elapsed_s": round(state.get("finished_at", time.time()) - state["started_at"], 1),
            "input_file": request["input_file"],
            "mode": request["mode"],
            "backend": request["backend"],
            "folder": self.workspace.relative(folder),
        }
        return result

    def status(self, run_id: str, wait_s: float = 0) -> dict:
        folder = self._run_folder(run_id)
        deadline = time.monotonic() + min(max(wait_s, 0), MAX_WAIT_S)
        state = self._state(folder)
        while state["state"] in ("starting", "running") and time.monotonic() < deadline:
            time.sleep(0.1)
            state = self._state(folder)
        log = supervisor.read_tail(folder / "log.txt", supervisor.LOG_SCAN_BYTES)
        state["iteration"] = supervisor.last_iteration(log)
        state["last_line"] = next((line.strip()[:500] for line in reversed(log.splitlines()) if line.strip()), None)
        return state

    def tail(self, run_id: str, lines: int = 50, from_byte: int | None = None) -> dict:
        path = self._run_folder(run_id) / "log.txt"
        limit = self.config.max_log_reply_bytes
        size = path.stat().st_size if path.exists() else 0
        if from_byte is None:
            text = supervisor.read_tail(path, limit)
            kept = text.splitlines()[-max(lines, 1) :]
            return {"text": "\n".join(kept), "next_byte": size, "log_bytes": size}
        start = min(max(from_byte, 0), size)
        data = b""
        if size:
            with path.open("rb") as file:
                file.seek(start)
                data = file.read(limit)
        return {"text": data.decode("utf-8", "replace"), "next_byte": start + len(data), "log_bytes": size}

    def cancel(self, run_id: str) -> dict:
        folder = self._run_folder(run_id)
        if self._state(folder)["state"] in ("starting", "running"):
            (folder / "cancel").touch()
        return self.status(run_id, wait_s=supervisor.GRACE_S + 3)

    def outputs(self, run_id: str) -> dict:
        folder = self._run_folder(run_id)
        found = supervisor.find_outputs(folder, self._read(folder / "request.json")["inputs"])
        for output in found:
            output["path"] = self.workspace.relative(folder / output["path"])
        state = self._state(folder)["state"]
        return {"run_id": run_id, "state": state, "complete": state in FINAL_STATES, "outputs": found}

    def summarize(self, run_id: str) -> dict:
        status = self.status(run_id)
        folder = self._run_folder(run_id)
        log = supervisor.read_tail(folder / "log.txt", supervisor.LOG_SCAN_BYTES)
        outputs = self.outputs(run_id)["outputs"]
        meshes = [output for output in outputs if output["kind"] == "exodus"]
        # The last ones are the final iteration, which is what matters most.
        summary = {
            **status,
            "error": _error_lines(log),
            "criteria": supervisor.last_criteria(log),
            "output_count": len(outputs),
            "exodus": [
                {"path": output["path"], **exodus.describe(self.workspace.resolve(output["path"]))}
                for output in meshes[-exodus.MAX_FILES :]
            ],
            "notes": [],
        }
        if status["state"] not in FINAL_STATES:
            summary["notes"].append("the run has not finished, so these results are partial")
        if status["state"] == "succeeded" and not meshes:
            summary["notes"].append("Moris reported success but wrote no Exodus file")
        if len(meshes) > exodus.MAX_FILES:
            summary["notes"].append(f"only the last {exodus.MAX_FILES} of {len(meshes)} Exodus files are described")
        return summary
