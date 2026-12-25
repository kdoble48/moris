"""Server settings: a JSON file, overridden by command-line flags."""

import json
import os
import shutil
from dataclasses import dataclass, field, fields
from pathlib import Path

BACKENDS = ("local", "docker")


class ConfigError(ValueError):
    """The settings cannot be used."""


@dataclass(frozen=True)
class Config:
    workspace: Path
    backend: str = "local"

    # Local backend: a name on PATH or an absolute path.
    moris_binary: str = "moris"
    # Docker backend: the image, and the Moris executable inside it.
    docker_image: str = ""
    docker_binary: str = "moris"
    docker_memory: str = "8g"
    docker_cpus: float = 2.0

    # Prefix for runs with more than one process; "{n}" becomes the count.
    mpi_launcher: list[str] = field(default_factory=lambda: ["mpirun", "-np", "{n}"])
    max_processes: int = 1

    max_concurrent_runs: int = 1
    default_time_limit_s: int = 600
    max_time_limit_s: int = 3600
    max_run_bytes: int = 5 * 1024**3
    max_log_reply_bytes: int = 32 * 1024

    # A .so input is native code that runs with the server user's rights.
    allow_shared_objects: bool = False

    def __post_init__(self):
        if self.backend not in BACKENDS:
            raise ConfigError(f"backend must be one of {', '.join(BACKENDS)}, not {self.backend!r}")
        if self.backend == "docker" and not self.docker_image:
            raise ConfigError("the docker backend needs docker_image")
        if self.docker_image.startswith("-"):
            raise ConfigError("docker_image must not start with '-'")
        if not self.workspace.is_dir():
            raise ConfigError(f"the workspace folder does not exist: {self.workspace}")
        for item in fields(self):
            if item.type is int or item.type is float:
                value = getattr(self, item.name)
                if isinstance(value, bool) or not isinstance(value, (int, float)) or value <= 0:
                    raise ConfigError(f"{item.name} must be a positive number")

    def executable(self) -> str | None:
        """Absolute path of the program to start, or None if it is not installed."""
        found = shutil.which("docker" if self.backend == "docker" else self.moris_binary)
        return os.path.abspath(found) if found else None


def load_config(path: str | None = None, **overrides) -> Config:
    """Read settings from `path`; any override that is not None wins."""
    values = {}
    if path:
        try:
            values = json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, ValueError) as error:
            raise ConfigError(f"cannot read the settings file {path}: {error}") from error
        if not isinstance(values, dict):
            raise ConfigError("the settings file must hold a JSON object")

    values.update({key: value for key, value in overrides.items() if value is not None})

    unknown = sorted(set(values) - {item.name for item in fields(Config)})
    if unknown:
        raise ConfigError(f"unknown settings: {', '.join(unknown)}")
    if not values.get("workspace"):
        raise ConfigError("a workspace folder is required (--workspace or the settings file)")

    values["workspace"] = Path(values["workspace"]).expanduser().resolve()
    binary = values.get("moris_binary", "moris")
    if os.path.dirname(binary):
        # The server changes folder, so a relative path would change meaning.
        values["moris_binary"] = os.path.abspath(os.path.expanduser(binary))
    return Config(**values)
