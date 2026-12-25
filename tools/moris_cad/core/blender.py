"""Run Python inside Blender and get JSON back.

Two backends behave the same way:

``bpy``
    Blender as a Python module, or the Blender this code is already running in.
``socket``
    A Blender window with the ``mcp-for-blender`` add-on listening on localhost.

The code finds its inputs in ``args`` and stores its answer in ``result``::

    run_in_blender("import bpy; result = {'objects': len(bpy.data.objects)}")
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import logging
import os
import secrets
import socket
import sys
import time
from typing import Any

DEFAULT_PORT = 9876
LOCAL_HOSTS = ("localhost", "127.0.0.1", "::1")

log = logging.getLogger(__name__)

# Runs in Blender. Errors are reported the same way as results, so that both backends give
# the same message and traceback. The marker tells the answer apart from other printed text.
_WRAPPER = """\
import json, traceback
def _run():
    scope = {{"__name__": "__run_in_blender__", "args": json.loads({args!r})}}
    try:
        exec(compile({code!r}, "<run_in_blender>", "exec"), scope)
        result = scope.get("result", {{}})
        if not isinstance(result, dict):
            raise TypeError("result must be a dict, not " + type(result).__name__)
        return json.dumps({{"result": result}}, allow_nan=False)
    except (Exception, SystemExit) as error:
        return json.dumps({{"error": type(error).__name__ + ": " + str(error),
                           "traceback": traceback.format_exc()}})
print("\\n" + {marker!r} + _run())
"""


class BlenderError(RuntimeError):
    """Blender could not be reached, or the code failed. ``traceback`` is Blender's own."""

    def __init__(self, message: str, traceback: str = ""):
        self.traceback = traceback
        super().__init__(f"{message}\n{traceback}" if traceback else message)


def run_in_blender(
    code: str,
    args: dict[str, Any] | None = None,
    *,
    backend: str = "auto",
    reset: bool = False,
    host: str | None = None,
    port: int | None = None,
    timeout: float = 120.0,
) -> dict[str, Any]:
    """Run ``code`` in Blender and return the dict it stored in ``result``.

    ``backend`` is ``bpy``, ``socket`` or ``auto``. ``auto`` follows ``MORIS_CAD_BLENDER`` if
    set, then uses ``bpy`` if it is available and the socket otherwise. ``reset`` starts from
    an empty scene; it is refused on the socket, where it would discard the user's work.
    ``host``, ``port`` (default ``BLENDER_HOST``, ``BLENDER_PORT``) and ``timeout`` in seconds
    apply to the socket only.
    """
    if backend == "auto":
        backend = os.environ.get("MORIS_CAD_BLENDER", "auto")
    if backend == "auto":
        backend = "bpy" if _bpy_available() else "socket"
    if backend not in ("bpy", "socket"):
        raise ValueError(f"unknown Blender backend '{backend}': use 'bpy', 'socket' or 'auto'")
    if reset and backend == "socket":
        raise ValueError("reset would discard the scene open in Blender, so it needs backend='bpy'")

    marker = f"moris-cad-{secrets.token_hex(8)}:"
    wrapped = _WRAPPER.format(code=code, args=json.dumps(args or {}, allow_nan=False), marker=marker)
    if backend == "bpy":
        printed = _run_bpy(wrapped, reset)
    else:
        host = host or os.environ.get("BLENDER_HOST", "localhost")
        port = port or int(os.environ.get("BLENDER_PORT", DEFAULT_PORT))
        printed = _run_socket(wrapped, host, port, timeout)
    return _read_answer(printed, marker)


def _bpy_available() -> bool:
    return "bpy" in sys.modules or importlib.util.find_spec("bpy") is not None


def _read_answer(printed: str, marker: str) -> dict[str, Any]:
    before, found, answer = printed.rpartition(marker)
    if not found:
        raise BlenderError(f"Blender returned no answer. It printed: {printed[-2000:]!r}")
    if before.strip():
        log.info("printed in Blender: %s", before.strip())
    # Nothing but the end of the line follows the answer.
    reply = json.loads(answer)
    if "error" in reply:
        raise BlenderError(reply["error"], reply["traceback"])
    return reply["result"]


def _run_bpy(code: str, reset: bool) -> str:
    try:
        from . import blender_bpy
    except ImportError as error:
        raise BlenderError(f"the bpy backend needs `pip install bpy==5.3.1` ({error})") from error
    if reset:
        blender_bpy.reset_scene()
    printed = io.StringIO()
    with contextlib.redirect_stdout(printed):
        blender_bpy.execute(code)
    return printed.getvalue()


def _run_socket(code: str, host: str, port: int, timeout: float) -> str:
    if host not in LOCAL_HOSTS:
        # The add-on runs any code it is sent, without a password.
        raise ValueError(f"refusing to use Blender on '{host}': only localhost is allowed")
    request = json.dumps({"type": "execute_code", "params": {"code": code}}).encode()
    deadline = time.monotonic() + timeout
    try:
        with socket.create_connection((host, port), timeout=timeout) as connection:
            connection.sendall(request)
            reply = _receive_json(connection, deadline)
    except TimeoutError as error:
        raise BlenderError(f"Blender on {host}:{port} did not answer within {timeout:g} s") from error
    except OSError as error:
        raise BlenderError(
            f"cannot reach Blender on {host}:{port} ({error}). "
            "Start the mcp-for-blender add-on in Blender, or install bpy."
        ) from error
    if reply.get("status") != "success":
        raise BlenderError(f"the Blender add-on refused the code: {reply.get('message', reply)}")
    return reply["result"]["result"]


def _receive_json(connection: socket.socket, deadline: float) -> dict[str, Any]:
    """Read one JSON object. The add-on sends no length and keeps the connection open."""
    received = bytearray()
    while True:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise TimeoutError
        connection.settimeout(remaining)
        chunk = connection.recv(65536)
        if not chunk:
            raise ConnectionError("the connection closed before the answer was complete")
        received += chunk
        if received.rstrip().endswith(b"}"):  # avoids parsing a large answer at every chunk
            with contextlib.suppress(json.JSONDecodeError, UnicodeDecodeError):
                return json.loads(received)
