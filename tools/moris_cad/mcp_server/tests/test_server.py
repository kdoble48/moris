"""Drives the real server process with a real MCP client over stdin and stdout."""

import json
import os
import sys
from pathlib import Path

import anyio
import pytest
from mcp import ClientSession, StdioServerParameters, stdio_client

FAKE_MORIS = Path(__file__).parent / "fake_moris.py"
TOOLS = Path(__file__).parents[3]

CORE = {
    "server_info", "validate_design", "start_run", "list_runs", "run_status",
    "tail_log", "cancel_run", "list_outputs", "summarize_results",
}  # fmt: skip

AREA = '''
import asyncio, os
print("printed while loading")

def shout(text: str, times: int = 1) -> dict:
    """Repeat text loudly."""
    print("this must not reach the protocol")
    os.system("echo nor this")
    return {"text": text.upper() * times}

def where(path: str) -> str:
    """Show the absolute form of a path."""
    return os.path.abspath(path)

async def later(value: int) -> int:
    await asyncio.sleep(0)
    return value + 1

TOOLS = {"shout": shout, "where": where, "later": later, "start_run": shout}
'''


@pytest.fixture
def extra_areas(tmp_path):
    """A second part of the moris_cad namespace package, as a parallel branch would add."""
    folder = tmp_path / "extra"
    for area, code in {"good": AREA, "broken": "import no_such_module\n", "empty": None}.items():
        package = folder / "moris_cad" / area
        package.mkdir(parents=True)
        (package / "__init__.py").touch()
        if code is not None:
            (package / "tools.py").write_text(code)
    return folder


def converse(workspace: Path, script, *paths: Path):
    async def main():
        server = StdioServerParameters(
            command=sys.executable,
            args=["-m", "moris_cad.mcp_server", "--workspace", str(workspace), "--moris-binary", str(FAKE_MORIS)],
            env={**os.environ, "PYTHONPATH": os.pathsep.join(map(str, (TOOLS, *paths)))},
        )
        with anyio.fail_after(60):
            async with stdio_client(server) as streams, ClientSession(*streams) as session:
                await session.initialize()

                async def call(name, **arguments):
                    result = await session.call_tool(name, arguments)
                    text = result.content[0].text if result.content else ""
                    return text if result.isError else json.loads(text)

                await script(session, call)

    anyio.run(main)


def test_validate_start_watch_and_cancel(workspace, write_input):
    write_input("slow.xml", "sleep")

    async def script(session, call):
        names = {tool.name for tool in (await session.list_tools()).tools}
        assert names >= CORE

        info = await call("server_info")
        assert info["workspace"] == str(workspace.root)
        assert info["can_run"]

        design = await call("validate_design", design_file="bracket/design.json")
        assert design["valid"], design
        assert "outside the workspace" in await call("validate_design", design_file="../secret.txt")

        run = (await call("start_run", input_file="slow.xml"))["run_id"]
        while not (await call("run_status", run_id=run))["iteration"]:
            await anyio.sleep(0.1)
        assert "Iteration: 1" in (await call("tail_log", run_id=run, lines=1000))["text"]

        # A waiting call must not block the others.
        async with anyio.create_task_group() as group:
            group.start_soon(lambda: call("run_status", run_id=run, wait_s=30))
            await anyio.sleep(0.2)
            with anyio.fail_after(10):
                assert (await call("cancel_run", run_id=run))["state"] == "cancelled"

        run = (await call("start_run", input_file="bracket/body.xml"))["run_id"]
        assert (await call("run_status", run_id=run, wait_s=20))["state"] == "succeeded"
        outputs = (await call("list_outputs", run_id=run))["outputs"]
        assert outputs[0]["path"] == f"runs/{run}/work/foreground_mesh.exo"
        assert (await call("summarize_results", run_id=run))["criteria"] == [1.5, -0.002]
        assert (await call("list_runs"))["total"] == 2

    converse(workspace.root, script)


def test_tools_from_other_areas(workspace, extra_areas):
    async def script(session, call):
        tools = {tool.name: tool for tool in (await session.list_tools()).tools}
        assert tools["shout"].description == "Repeat text loudly."
        assert tools["shout"].inputSchema["required"] == ["text"]
        assert await call("shout", text="a", times=2) == {"text": "AA"}
        assert await call("later", value=1) == 2

        result = await session.call_tool("where", {"path": "bracket"})
        assert result.content[0].text == str(workspace.root / "bracket")
        assert "outside the workspace" in await call("where", path="../secret.txt")

        info = await call("server_info")
        assert info["optional_tools"]["shout"] == "good"
        assert "no_such_module" in info["skipped_tools"]["broken"]
        assert "already used" in info["skipped_tools"]["good.start_run"]
        assert "empty" not in info["skipped_tools"]

    converse(workspace.root, script, extra_areas)
