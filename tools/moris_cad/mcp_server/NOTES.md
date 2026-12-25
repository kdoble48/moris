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

- 65 tests, including a real MCP client that lists the tools, validates the example, and starts, watches and
  cancels a fake `moris`. Cancelling also stops child processes.
- One client connected to this server and to `mcp-for-blender` 2.7.0 at the same time.
- An optional tool that uses `bpy` 5.3.1 worked. Blender prints to standard output, which would corrupt the MCP
  stream, so the server sends that text to standard error.

## Not checked

- **No real Moris run.** No binary was available. `fake_moris.py` copies log wording from `cl_Logger.cpp` and
  `fn_log_assert.hpp`, but progress, criteria and error parsing need confirming on a real log.
- **No real container.** Tests cover the `docker` command line and a fake client. The image name in
  `examples/settings.json` is a placeholder until the Docker thread publishes one.
- `examples/bracket/body.xml` has not been meshed. MPI runs, Windows and Blender Lab's own MCP server are untested.

## Findings

- `mcp-for-blender` 2.7.0 needs `mcp<2`, while the current SDK is 2.4.1. This server stays on 1.x so that both can
  share an environment. Version 2 renames `FastMCP` to `MCPServer`, so moving is a small change in `server.py`.
- Moris uses the `PWD` variable, not the real working folder, to complete relative paths
  (`cl_Library_IO.cpp`), and reads `USER` and `HOSTNAME` without checking that they are set (`cl_Logger.cpp`).
  The server sets all three.

## Next

Continue. In order of value:

1. Run it against a real binary or image and correct the log parsing.
2. Replace the contract checks in `design.py` with `moris_cad.core.find_problems` from pull request 96, and keep only
   the mesh checks. Both accept the example today, but two validators will drift apart.
3. Use `--status` and `--check` from feature 20 instead of reading the log.
4. Allow slashes in OBJ faces and `.stl` files once feature 14 is merged. They are errors now because the current
   loader misreads or rejects them.
