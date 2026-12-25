import contextlib
import importlib.util
import io
import json
import socket
import threading

import pytest

from moris_cad.core import BlenderError, run_in_blender

needs_bpy = pytest.mark.skipif(importlib.util.find_spec("bpy") is None, reason="bpy is not installed")


@pytest.fixture
def addon():
    """Speaks the add-on's protocol: one JSON command in, one JSON reply out, connection kept open."""
    listener = socket.create_server(("127.0.0.1", 0))
    state = {"port": listener.getsockname()[1], "reply": None, "stop": threading.Event()}

    def serve():
        with contextlib.suppress(OSError):
            while True:
                client, _ = listener.accept()
                with client:
                    received = b""
                    while True:
                        received += client.recv(8192)
                        with contextlib.suppress(json.JSONDecodeError):
                            command = json.loads(received)
                            break
                    reply = state["reply"]
                    if reply is None:
                        assert command["type"] == "execute_code"
                        printed = io.StringIO()
                        with contextlib.redirect_stdout(printed):
                            exec(command["params"]["code"], {})
                        reply = {"status": "success", "result": {"executed": True, "result": printed.getvalue()}}
                    if reply != "silence":
                        message = json.dumps(reply).encode()
                        client.sendall(message[:7])
                        client.sendall(message[7:])
                    state["stop"].wait()

    thread = threading.Thread(target=serve, daemon=True)
    thread.start()
    yield state
    state["stop"].set()
    listener.close()


@pytest.fixture(params=[pytest.param("bpy", marks=needs_bpy), "socket"])
def run(request, addon):
    def call(code, args=None):
        return run_in_blender(code, args, backend=request.param, port=addon["port"], timeout=20)

    return call


def test_arguments_and_result(run):
    text = "quotes ' \" \\ {braces} \n é"
    assert run("result = {'text': args['text'], 'ok': True}", {"text": text}) == {"text": text, "ok": True}


def test_no_result_is_empty(run):
    assert run("x = 1") == {}


def test_printed_text_does_not_disturb_the_result(run):
    assert run("print('{\"a\": 1}', end=''); result = {'n': 2}") == {"n": 2}


def test_functions_can_call_each_other(run):
    code = "def a(): return 1\ndef b(): return a() + 1\nresult = {'n': b()}"
    assert run(code) == {"n": 2}


@pytest.mark.parametrize(
    ("code", "message"),
    [
        ("x = 1\nraise RuntimeError('boom')", "RuntimeError: boom"),
        ("def f(:", "SyntaxError"),
        ("import sys; sys.exit(3)", "SystemExit: 3"),
        ("result = [1]", "result must be a dict, not list"),
        ("result = {'s': {1}}", "not JSON serializable"),
        ("result = {'n': float('nan')}", "Out of range float"),
    ],
)
def test_failures_carry_the_reason(run, code, message):
    with pytest.raises(BlenderError, match=message) as caught:
        run(code)
    assert "Traceback" in caught.value.traceback


def test_large_answer(run):
    assert len(run("result = {'v': list(range(200000))}")["v"]) == 200000


@needs_bpy
def test_bpy_scene():
    code = "import bpy\nbpy.ops.mesh.primitive_cube_add()\nresult = {'names': [o.name for o in bpy.data.objects]}"
    assert run_in_blender(code, backend="bpy", reset=True) == {"names": ["Cube"]}
    assert run_in_blender(code, backend="bpy", reset=True) == {"names": ["Cube"]}


def test_addon_error(addon):
    addon["reply"] = {"status": "error", "message": "no thanks"}
    with pytest.raises(BlenderError, match="no thanks"):
        run_in_blender("", backend="socket", port=addon["port"])


def test_timeout(addon):
    addon["reply"] = "silence"
    with pytest.raises(BlenderError, match="did not answer within 0.2 s"):
        run_in_blender("", backend="socket", port=addon["port"], timeout=0.2)


def test_nothing_listening():
    with socket.create_server(("127.0.0.1", 0)) as unused:
        port = unused.getsockname()[1]
    with pytest.raises(BlenderError, match="cannot reach Blender"):
        run_in_blender("", backend="socket", port=port)


def test_unsafe_or_unknown_choices_are_refused(monkeypatch):
    with pytest.raises(ValueError, match="only localhost"):
        run_in_blender("", backend="socket", host="example.com")
    with pytest.raises(ValueError, match="discard the scene"):
        run_in_blender("", backend="socket", reset=True)
    monkeypatch.setenv("MORIS_CAD_BLENDER", "maya")
    with pytest.raises(ValueError, match="unknown Blender backend 'maya'"):
        run_in_blender("")
