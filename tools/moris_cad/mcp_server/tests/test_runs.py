import json
import os
import time

import pytest

from moris_cad.mcp_server import runs, supervisor
from moris_cad.mcp_server.config import ConfigError, load_config
from moris_cad.mcp_server.runs import RunError
from moris_cad.mcp_server.workspace import WorkspaceError


def wait_until(condition, seconds=10):
    deadline = time.monotonic() + seconds
    while not condition():
        assert time.monotonic() < deadline, "timed out"
        time.sleep(0.05)


def alive(pid: int) -> bool:
    try:
        with open(f"/proc/{pid}/stat") as file:
            return file.read().rpartition(")")[2].split()[0] != "Z"
    except FileNotFoundError:
        return False


def test_successful_run(workspace, make_manager):
    manager = make_manager()
    started = manager.start("bracket/body.xml")
    status = manager.status(started["run_id"], wait_s=10)
    assert (status["state"], status["exit_code"]) == ("succeeded", 0)

    folder = workspace.root / status["folder"]
    result = json.loads((folder / "run.json").read_text())
    assert result["status"] == "ok"
    assert result["criteria"] == [1.5, -0.002]
    # The staged inputs are not outputs.
    assert [(o["kind"], o["path"]) for o in result["outputs"]] == [("exodus", "work/foreground_mesh.exo")]
    assert (folder / "work" / "body.obj").is_file()

    log = manager.tail(started["run_id"])["text"]
    assert "arguments: ['--meshgen', './body.xml']" in log
    assert "PWD matches: True" in log


def test_moris_error_is_reported(make_manager, write_input):
    manager = make_manager()
    run = manager.start(write_input("bad.xml", "error"))["run_id"]
    assert manager.status(run, wait_s=10)["state"] == "failed"
    summary = manager.summarize(run)
    assert summary["exit_code"] == 134
    assert "No object file name provided" in summary["error"]


def test_cancel_stops_child_processes(workspace, make_manager, write_input):
    manager = make_manager()
    status = manager.start(write_input("slow.xml", "sleep"))
    run, folder = status["run_id"], workspace.root / status["folder"]
    wait_until(lambda: (manager.status(run)["iteration"] or 0) >= 2)
    child = int((folder / "work" / "child.pid").read_text())
    assert alive(child)

    with pytest.raises(RunError, match="already running"):
        manager.start("slow.xml")

    assert manager.status(run)["iteration"] < 99  # that one is Newton's

    status = manager.cancel(run)
    assert status["state"] == "cancelled"
    assert json.loads((folder / "run.json").read_text())["status"] == "failed"
    wait_until(lambda: not alive(child))


def test_run_outlives_the_server_that_started_it(make_manager, write_input):
    run = make_manager().start(write_input("slow.xml", "sleep"))["run_id"]
    later = make_manager()
    wait_until(lambda: later.status(run)["state"] == "running")
    assert later.cancel(run)["state"] == "cancelled"


def test_time_limit(make_manager, write_input):
    manager = make_manager()
    run = manager.start(write_input("slow.xml", "sleep"), time_limit_s=1)["run_id"]
    status = manager.status(run, wait_s=10)
    assert status["state"] == "failed"
    assert "time limit" in status["reason"]


def test_output_limit(make_manager, write_input):
    manager = make_manager(max_run_bytes=5_000_000)
    run = manager.start(write_input("flood.xml", "flood"))["run_id"]
    status = manager.status(run, wait_s=15)
    assert status["state"] == "failed"
    assert "wrote more than" in status["reason"]


def test_lost_run_is_reported(workspace, make_manager):
    manager = make_manager()
    run = manager.start("bracket/body.xml")["run_id"]
    manager.status(run, wait_s=10)
    folder = workspace.root / "runs" / run
    supervisor.write_json(folder / "state.json", {"state": "running", "started_at": time.time()})
    old = time.time() - runs.LOST_AFTER_S - 1
    os.utime(folder / "heartbeat", (old, old))
    assert manager.status(run)["state"] == "lost"


@pytest.mark.parametrize(
    "extra",
    [
        "<FileName>/etc/passwd</FileName>",
        "<FileName>../secret.txt</FileName>",
        "<FileName>sub\\..\\..\\secret.txt</FileName>",
        "<A path='/etc/passwd'/>",
        "<FileName>missing.obj</FileName>",
        "<FileName>link.obj</FileName>",
    ],
)
def test_input_cannot_name_files_elsewhere(workspace, make_manager, write_input, extra):
    (workspace.root / "link.obj").symlink_to(workspace.root.parent / "secret.txt")
    manager = make_manager()
    with pytest.raises(RunError):
        manager.start(write_input("input.xml", extra=extra))
    assert manager.all() == []


def test_entities_are_rejected(workspace, make_manager):
    (workspace.root / "x.xml").write_text('<!DOCTYPE a [<!ENTITY b SYSTEM "/etc/passwd">]><a>&b;</a>')
    with pytest.raises(RunError, match="DOCTYPE"):
        make_manager().start("x.xml")


def test_shared_objects_need_permission(workspace, make_manager):
    (workspace.root / "input.so").write_text("")
    with pytest.raises(RunError, match="native code"):
        make_manager().start("input.so")
    manager = make_manager(allow_shared_objects=True)
    run = manager.start("input.so")["run_id"]
    assert manager.status(run, wait_s=10)["state"] == "succeeded"


@pytest.mark.parametrize("path", ["../secret.txt", "/etc/passwd", "", "a\0b"])
def test_workspace_confines_paths(workspace, path):
    with pytest.raises(WorkspaceError):
        workspace.file(path)


@pytest.mark.parametrize("run_id", ["../..", "nope", "20250101-000000-abcdef"])
def test_unknown_run(make_manager, run_id):
    with pytest.raises(RunError, match="unknown run"):
        make_manager().cancel(run_id)


def test_limits_on_the_request(make_manager):
    manager = make_manager()
    with pytest.raises(RunError, match="processes"):
        manager.start("bracket/body.xml", processes=2)
    with pytest.raises(RunError, match="time_limit_s"):
        manager.start("bracket/body.xml", time_limit_s=10**9)


def test_tail_can_follow_the_log(make_manager):
    manager = make_manager(max_log_reply_bytes=16)
    run = manager.start("bracket/body.xml")["run_id"]
    manager.status(run, wait_s=10)
    text, position = "", 0
    while True:
        part = manager.tail(run, from_byte=position)
        if part["next_byte"] == position:
            break
        text, position = text + part["text"], part["next_byte"]
    assert text.startswith("arguments:") and "IQI values" in text


def test_docker_command(workspace, make_manager):
    manager = make_manager(backend="docker", docker_image="moris:test", max_processes=4)
    command, environment, stop = manager._command("/usr/bin/docker", "ID", workspace.root / "runs/ID/work", "a.xml", "meshgen", 2)
    image = command.index("moris:test")
    assert command[image - 1] == "mpirun"
    assert command[image + 1 :] == ["-np", "2", "moris", "--meshgen", "./a.xml"]
    assert command[command.index("--network") + 1] == "none"
    assert stop == ["/usr/bin/docker", "rm", "--force", "moris-cad-ID"]


def test_docker_client_is_run_and_container_removed(tmp_path, workspace, make_manager, write_input, monkeypatch):
    """A fake docker client, so this checks our side only."""
    calls = tmp_path / "calls.txt"
    client = tmp_path / "bin" / "docker"
    client.parent.mkdir()
    client.write_text(f'#!/bin/sh\necho "$1" >> {calls}\n[ "$1" = run ] && exec sleep 300\nexit 0\n')
    client.chmod(0o755)
    monkeypatch.setenv("PATH", f"{client.parent}:{os.environ['PATH']}")
    manager = make_manager(backend="docker", docker_image="moris:test")
    run = manager.start(write_input("a.xml"))["run_id"]
    wait_until(calls.exists)
    assert manager.cancel(run)["state"] == "cancelled"
    assert calls.read_text().split() == ["run", "rm", "rm"]


@pytest.mark.parametrize(
    ("log", "criteria"),
    [
        ("|_GlobalClock - IQI values: (nan) \n", [None]),
        ("|_Sweep - Criteria: (1, 2) \n|_Sweep - Criteria: (16189.9, 17.9055) \n|_Sweep - Criteria(0): norm = 1 \n", [16189.9, 17.9055]),
        ("|_GlobalClock - IQI values: [Vector has too many elements to print.] \n", []),
        ("", []),
    ],
)
def test_criteria(log, criteria):
    """The first two logs were printed by a real Moris run."""
    assert supervisor.last_criteria(log) == criteria


@pytest.mark.skipif("MORIS_BIN" not in os.environ, reason="set MORIS_BIN to a real Moris executable")
def test_real_moris(workspace, make_manager):
    manager = make_manager(moris_binary=os.environ["MORIS_BIN"])
    text = (workspace.root / "bracket" / "body.xml").read_text()
    (workspace.root / "bracket" / "big.xml").write_text(text.replace("8,8,8", "90,90,90"))
    (workspace.root / "bracket" / "bad.xml").write_text(text.replace("8,8,8", "8,8"))

    run = manager.start("bracket/body.xml")["run_id"]
    assert manager.status(run, wait_s=30)["state"] == "succeeded", manager.tail(run)["text"]
    summary = manager.summarize(run)
    json.dumps(summary, allow_nan=False)
    assert summary["exodus"][0]["path"].endswith("foreground_mesh.exo")

    run = manager.start("bracket/bad.xml")["run_id"]
    # Moris used to abort on an error. Since pull request 114 it exits with code 3.
    status = manager.status(run, wait_s=30)
    assert (status["state"], status["reason"]) in (("failed", "ended by SIGABRT"), ("failed", "exit code 3"))
    assert "inconsistent with 'Size'" in " ".join(manager.summarize(run)["error"])

    run = manager.start("bracket/big.xml")["run_id"]
    wait_until(lambda: "HMR" in manager.tail(run)["text"], seconds=30)
    assert manager.cancel(run)["state"] == "cancelled"


def test_settings(tmp_path):
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps({"workspace": str(tmp_path), "max_processes": 3}))
    assert load_config(str(settings), backend=None).max_processes == 3
    for bad in ({"workspace": str(tmp_path), "typo": 1}, {}, {"workspace": str(tmp_path), "backend": "docker"},
                {"workspace": str(tmp_path), "max_processes": 0}):  # fmt: skip
        settings.write_text(json.dumps(bad))
        with pytest.raises(ConfigError):
            load_config(str(settings))


@pytest.mark.parametrize(
    ("name", "kind"),
    [("foreground_mesh.exo", "exodus"), ("a.exo.4.0", "exodus"), ("a.e-s.0003", "exodus"), ("a.hdf5", "hdf5"), ("notes.expo", "other")],
)
def test_output_kinds(name, kind):
    assert supervisor.output_kind(name) == kind
