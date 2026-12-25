# Moris MCP server

Lets an agent check a design and run Moris, next to a Blender MCP server that does the modeling.

```
pip install -r tools/moris_cad/mcp_server/requirements.txt
PYTHONPATH=tools python -m moris_cad.mcp_server --workspace ~/moris-workspace --moris-binary /path/to/moris
```

`examples/mcp.json` is a client configuration with both servers. `examples/settings.json` holds the settings
for the Docker backend; `config.py` lists the others. The workspace folder must exist. `examples/bracket` is the
example design from the project contract, with a small input that meshes its body.

## Tools

| Tool | What it does |
|---|---|
| `server_info` | Workspace, whether Moris can be started, limits, optional tools that did not load and why |
| `validate_design` | Checks `design.json` and the meshes it names |
| `start_run`, `list_runs`, `run_status`, `tail_log`, `cancel_run` | Background runs |
| `list_outputs`, `summarize_results` | Files, error message, criteria, mesh sizes, field ranges |

Every `moris_cad.<area>.tools` module with a `TOOLS` dict is added at start-up. An area that fails to import, or
reuses a name, is skipped and listed in `server_info`.

## How runs work

Each run gets `runs/<id>/` in the workspace. The input and the files it names are copied to `work/`, where Moris
runs, so later edits in Blender do not affect it. A small separate process (`supervisor.py`) enforces the time and
size limits and writes `run.json`. A run therefore continues if the MCP client closes, and can be watched or
cancelled after a restart. `run.json` follows the contract and adds a `reason`, because a cancelled run is `failed`.

## Safety

- Paths outside the workspace are refused, including through symbolic links and inside the XML.
- Commands are argument lists. No shell is used.
- `.so` inputs are native code, so they are refused unless `allow_shared_objects` is set.
- Docker runs have no network and no extra privileges, and see only their own `work/` folder.
- The path check on other areas' tools prevents mistakes. It is not a sandbox: a tool that runs code can do
  anything the user can. The Blender server's `execute_blender_code` has the same reach.
- With the local backend, Moris runs with the user's rights and without a memory limit. Use Docker for a limit.

## Checked

- 70 tests, including a real MCP client that lists the tools, validates the example, and starts, watches and
  cancels a fake `moris`. Cancelling also stops child processes. One test needs a real Moris: set `MORIS_BIN`.
- **Real Moris** (`main`, 1cc76be, a scratch build without STK, PETSc and GCMMA, asserts off), local backend:
  - `examples/bracket/body.xml` meshes in about a second. Status, log, outputs and summary are correct.
  - An input with an error reports Moris's own message. Moris aborts today, and exits with code 3 after pull request 114.
    The tests pass with Moris built from `main`, `develop` (2564292) and pull request 114.
  - A 90 x 90 x 90 grid was watched for a few seconds and cancelled.
  - A compiled optimization example (`Shape_Sensitivity_Circle_Sweep_Thermoelastic`, solver changed to KLU) runs and
    its criteria are read.
- With the open branches of the other features in one scratch copy, all of their tools loaded. An MCP client then
  went from `design.json` through `write_meshgen_xml` (feature 10) and `start_run` to `results_summary` (feature 3):
  the body and the hole gave a mesh of 160,896 elements in 7 seconds.
- One client connected to this server and to `mcp-for-blender` 2.7.0 at the same time.
- An optional tool that uses `bpy` 5.3.1 worked. Blender prints to standard output, which would corrupt the MCP
  stream, so the server sends that text to standard error.

## Not checked

- **No real container.** Tests cover the `docker` command line and a fake client. The names in
  `examples/settings.json` match the Docker thread's `compose.yaml` and Dockerfile, but nothing was started.
- `iteration` is read only for the optimizers named in `projects/OPT/src`. A real `Sweep` run printed it once; GCMMA,
  SQP and LBFGS logs were not seen. It is empty for a run that does not optimize.
- MPI runs with more than one process, Windows, and Blender Lab's own MCP server.

## Findings

- `mcp-for-blender` 2.7.0 needs `mcp<2`, while the current SDK is 2.4.1. This server stays on 1.x so that both can
  share an environment. Version 2 renames `FastMCP` to `MCPServer`, so moving is a small change in `server.py`.
- Moris uses the `PWD` variable, not the real working folder, to complete relative paths
  (`cl_Library_IO.cpp`), and reads `USER` and `HOSTNAME` without checking that they are set (`cl_Logger.cpp`).
  The server sets all three.

- Newton and time solvers log iterations in the same form as the optimizer, so a simple search reports the wrong one.
- A mesh-only run prints `IQI values: (nan)`. JSON has no NaN, so it becomes `null` in `run.json` and in replies.

## Next

Continue. In order of value:

1. Run it with the Docker image once that is published.
2. Replace the contract checks in `design.py` with `moris_cad.core.find_problems` from pull request 96, and keep only
   the mesh checks. Both accept the example today, but two validators will drift apart.
3. Use `--status` and `--check` from feature 20 instead of reading the log.
4. Allow slashes in OBJ faces and `.stl` files once feature 14 is merged. They are errors now because the current
   loader misreads or rejects them.
