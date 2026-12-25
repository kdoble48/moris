"""The MCP server: core tools, plus the tools that other areas provide."""

import functools
import inspect
import os
import sys
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from io import TextIOWrapper

import anyio
import anyio.to_thread
from mcp.server.fastmcp import FastMCP
from mcp.server.stdio import stdio_server
from mcp.types import ToolAnnotations

from .config import Config
from .design import validate_design as check_design
from .discovery import Discovered, discover
from .runs import RunManager
from .workspace import Workspace

INSTRUCTIONS = """\
Moris generates meshes from geometry and runs finite element analysis and shape
optimization. Use it together with a Blender MCP server: model in Blender, save
the design into the workspace folder, then check and run it here.

Call server_info first. It gives the workspace folder, says whether Moris can be
started, and lists tools from other areas that could not be loaded. All paths
are inside the workspace.

A run works in the background. Start it with start_run, follow it with
run_status (wait_s avoids rapid polling) and tail_log, then call
summarize_results. Moris input is XML, not design.json.
"""


def core_tools(config: Config, workspace: Workspace, manager: RunManager, found: Discovered) -> dict[str, Callable]:
    def server_info() -> dict:
        """Show the workspace folder, whether Moris can be started, the limits, and which optional tools loaded."""
        program = config.executable()
        return {
            "workspace": str(workspace.root),
            "backend": config.backend,
            "moris": config.docker_image if config.backend == "docker" else config.moris_binary,
            "can_run": program is not None,
            "program": program,
            "limits": {
                "processes": config.max_processes,
                "concurrent_runs": config.max_concurrent_runs,
                "time_limit_s": config.max_time_limit_s,
                "run_bytes": config.max_run_bytes,
                "shared_object_inputs": config.allow_shared_objects,
            },
            "optional_tools": found.areas,
            "skipped_tools": found.skipped,
        }

    def validate_design(design_file: str) -> dict:
        """Check a design.json file and the mesh files it names. Lists errors, warnings, and a short summary."""
        return check_design(workspace.file(design_file), workspace)

    def start_run(
        input_file: str,
        extra_files: list[str] | None = None,
        processes: int = 1,
        time_limit_s: int | None = None,
    ) -> dict:
        """Start Moris in the background and return a run_id at once.

        input_file: the Moris .xml input. It is copied to a new run folder with every file it names.
        An input with the root <MeshGenerationParameterList> generates a mesh; any other runs the full workflow.
        extra_files: other files the run needs, in the folder of input_file or below it.
        """
        return manager.start(input_file, extra_files, processes, time_limit_s)

    def list_runs(limit: int = 20) -> dict:
        """List runs in the workspace, newest first."""
        runs = manager.all()
        return {"total": len(runs), "runs": runs[: max(limit, 1)]}

    def run_status(run_id: str, wait_s: float = 0) -> dict:
        """Get a run's state, elapsed time, iteration, and last log line. wait_s (up to 30) waits for it to finish."""
        return manager.status(run_id, wait_s)

    def tail_log(run_id: str, lines: int = 50, from_byte: int | None = None) -> dict:
        """Read the end of a run's log. To follow it, pass the last reply's next_byte as from_byte."""
        return manager.tail(run_id, lines, from_byte)

    def cancel_run(run_id: str) -> dict:
        """Stop a run that this server started. Files it already wrote are kept."""
        return manager.cancel(run_id)

    def list_outputs(run_id: str) -> dict:
        """List the files a run wrote, with kind, size, and iteration."""
        return manager.outputs(run_id)

    def summarize_results(run_id: str) -> dict:
        """Summarize a run: outcome, Moris error message, criteria, and mesh sizes and field ranges."""
        return manager.summarize(run_id)

    functions = (
        server_info, validate_design, start_run, list_runs, run_status,
        tail_log, cancel_run, list_outputs, summarize_results,
    )  # fmt: skip
    return {function.__name__: function for function in functions}


CHANGES_STATE = {"start_run", "cancel_run"}


def _in_thread(function: Callable) -> Callable:
    """FastMCP runs plain functions on the event loop, where a slow one would block every other call."""

    @functools.wraps(function)
    async def call(**arguments):
        return await anyio.to_thread.run_sync(functools.partial(function, **arguments))

    return call


def _guarded(function: Callable, workspace: Workspace, executor: ThreadPoolExecutor) -> Callable:
    """Run another area's tool on one dedicated thread, because bpy is not thread-safe."""

    @functools.wraps(function)
    async def call(**arguments):
        workspace.check_arguments(arguments)

        def run():
            if inspect.iscoroutinefunction(function):
                return anyio.run(functools.partial(function, **arguments))
            return function(**arguments)

        return await anyio.to_thread.run_sync(lambda: executor.submit(run).result())

    return call


def build_server(config: Config) -> FastMCP:
    workspace = Workspace(config.workspace)
    server = FastMCP("moris", instructions=INSTRUCTIONS)
    found = Discovered()
    core = core_tools(config, workspace, RunManager(config, workspace), found)
    discover(found, reserved=set(core))

    executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="area-tools")
    for name, function in list(found.tools.items()):
        try:
            server.add_tool(_guarded(function, workspace, executor), name=name)
        except Exception as error:  # e.g. a type hint that has no JSON form
            area = found.areas.pop(name)
            del found.tools[name]
            found.skipped[f"{area}.{name}"] = f"{type(error).__name__}: {error}"

    for name, function in core.items():
        hints = ToolAnnotations(readOnlyHint=name not in CHANGES_STATE, openWorldHint=False)
        server.add_tool(_in_thread(function), name=name, annotations=hints)
    return server


def serve(config: Config) -> None:
    """Serve over stdin and stdout until the client disconnects."""
    # Protocol messages use stdout, but Blender and other libraries print to it.
    # Keep a private copy for the protocol and send everything else to stderr.
    protocol = os.fdopen(os.dup(1), "wb")
    os.dup2(2, 1)

    # Relative paths given to tools from other areas mean "in the workspace".
    os.chdir(config.workspace)
    server = build_server(config)

    async def run():
        output = anyio.wrap_file(TextIOWrapper(protocol, encoding="utf-8"))
        async with stdio_server(stdout=output) as (incoming, outgoing):
            low_level = server._mcp_server  # FastMCP cannot be given a stream
            await low_level.run(incoming, outgoing, low_level.create_initialization_options())

    print(f"moris MCP server: workspace {config.workspace}, backend {config.backend}", file=sys.stderr)
    anyio.run(run)
