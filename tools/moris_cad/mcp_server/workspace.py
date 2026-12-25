"""Keeps file access inside one folder."""

import os
from pathlib import Path


class WorkspaceError(ValueError):
    """A path is missing, of the wrong type, or outside the workspace."""


class Workspace:
    def __init__(self, root: Path):
        self.root = Path(root).resolve()

    def resolve(self, path: str) -> Path:
        """Absolute path for `path`, with symbolic links followed, inside the workspace."""
        if not path or "\0" in path:
            raise WorkspaceError("a path is empty or contains a null character")
        try:
            resolved = (self.root / path).resolve()
        except (OSError, RuntimeError) as error:
            raise WorkspaceError(f"cannot use the path {path!r}: {error}") from error
        if not resolved.is_relative_to(self.root):
            raise WorkspaceError(f"the path is outside the workspace: {path!r}")
        return resolved

    def file(self, path: str) -> Path:
        """Like `resolve`, and the file must exist."""
        resolved = self.resolve(path)
        if not resolved.is_file():
            raise WorkspaceError(f"no such file in the workspace: {path!r}")
        return resolved

    def relative(self, path: Path) -> str:
        return path.relative_to(self.root).as_posix()

    def check_arguments(self, value) -> None:
        """Reject strings anywhere in `value` that would lead out of the workspace.

        Tools from other areas take plain strings, so there is no way to know
        which ones are paths. Every single-line string is therefore tested as if
        it were one. This guards against mistakes. It is not a sandbox: a tool
        that runs code it is given can still reach other files.
        """
        if isinstance(value, dict):
            for key, item in value.items():
                self.check_arguments(key)
                self.check_arguments(item)
        elif isinstance(value, (list, tuple)):
            for item in value:
                self.check_arguments(item)
        elif isinstance(value, str) and value and "\n" not in value and len(value) < 4096:
            if value.startswith("~"):
                value = os.path.expanduser(value)
            self.resolve(value)
