# Core: notes

**Works.** Loading, checking, editing and saving design files; both Blender backends; running a
Moris command, locally or through Docker, with `run.json`.

**Checked by hand.** The socket backend against the real `mcp-for-blender` 2.7.0 add-on, with its check for a
window bypassed. The automated tests use a stand-in that speaks the same protocol.

**Checked with Moris.** `run_moris` has meshed the demo bracket with a local Moris build. The automated
tests use stand-in executables, and the Docker command line is checked there as text only.

**Limits.**

- `run.json` lists `criteria` as empty. Moris does not report them in a readable form yet.
- With the `bpy` backend, code runs in the calling process. A crash in Blender ends that
  process, and there is no time limit.
- `$param` replaces a whole value. Expressions between parameters are not evaluated.
- Region kinds are not restricted, so a misspelled `kind` is accepted.
