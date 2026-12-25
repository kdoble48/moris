import json
import shutil
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
TOOLS = HERE.parents[2]
sys.path.insert(0, str(TOOLS))

from moris_cad.mcp_server.config import Config  # noqa: E402
from moris_cad.mcp_server.runs import RunManager  # noqa: E402
from moris_cad.mcp_server.workspace import Workspace  # noqa: E402

FAKE_MORIS = HERE / "fake_moris.py"
BRACKET = HERE.parent / "examples" / "bracket"


@pytest.fixture
def workspace(tmp_path):
    """A workspace that holds the example design, with a file next to it that is out of reach."""
    (tmp_path / "secret.txt").write_text("secret")
    folder = tmp_path / "workspace"
    shutil.copytree(BRACKET, folder / "bracket")
    return Workspace(folder)


@pytest.fixture
def write_input(workspace):
    def write(name: str, behavior: str = "mesh", extra: str = "") -> str:
        (workspace.root / name).write_text(f"<P><Fake>{behavior}</Fake>{extra}</P>")
        return name

    return write


@pytest.fixture
def make_manager(workspace):
    managers = []

    def make(**settings) -> RunManager:
        settings = {"moris_binary": str(FAKE_MORIS), **settings}
        manager = RunManager(Config(workspace=workspace.root, **settings), workspace)
        managers.append(manager)
        return manager

    yield make
    for manager in managers:
        for run in manager.all():
            manager.cancel(run["run_id"])


@pytest.fixture
def design(workspace):
    """The example design as a dict, and a function that saves it."""
    path = workspace.root / "bracket" / "design.json"
    return json.loads(path.read_text()), lambda value: path.write_text(json.dumps(value))
