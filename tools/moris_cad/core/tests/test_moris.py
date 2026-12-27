import json
import os
import stat
import sys
import time

import pytest

from moris_cad.core import collect_outputs, run_moris

MESHGEN = """<MeshGenerationParameterList><Geometries>
<Geometry field_type="object_file"><FileName>parts/body.obj</FileName></Geometry>
</Geometries></MeshGenerationParameterList>"""


@pytest.fixture
def case(tmp_path):
    """An input folder, an empty work folder and a function that makes a fake Moris."""
    source = tmp_path / "input"
    (source / "parts").mkdir(parents=True)
    (source / "parts" / "body.obj").write_text("v 0 0 0\n")
    xml = source / "mesh.xml"
    xml.write_text(MESHGEN)

    def fake(script, name="moris"):
        path = tmp_path / name
        path.write_text(f"#!/bin/sh\n{script}\n")
        path.chmod(path.stat().st_mode | stat.S_IXUSR)
        return [str(path)]

    return xml, tmp_path / "work", fake


def test_a_compiled_input(case, tmp_path):
    _, work, fake = case
    with pytest.raises(FileNotFoundError, match="case.so is not in"):
        run_moris(tmp_path / "case.so", work, command=fake("true"))
    work.mkdir(exist_ok=True)
    (work / "case.so").touch()
    run = run_moris(work / "case.so", work, command=fake('echo "args: $*"'), options=["--status", "status.jsonl"])
    assert run["status"] == "ok" and (work / "moris.log").read_text() == "args: --status status.jsonl ./case.so\n"


def test_success(case):
    xml, work, fake = case
    script = 'echo "args: $*"; test -f parts/body.obj && touch foreground_mesh.exo ops.hdf5 notes.txt'
    run = run_moris(xml, work, command=fake(script))
    assert run["status"] == "ok"
    assert run["exit_code"] == 0
    assert run["outputs"] == [
        {"kind": "exodus", "path": "foreground_mesh.exo", "iteration": 0},
        {"kind": "hdf5", "path": "ops.hdf5", "iteration": 0},
    ]
    assert json.loads((work / "run.json").read_text()) == run
    assert (work / "moris.log").read_text() == "args: --meshgen mesh.xml\n"


def test_failure_replaces_earlier_result(case):
    xml, work, fake = case
    run_moris(xml, work, command=fake("touch a.exo"))
    run = run_moris(xml, work, command=fake("exit 3"))
    assert (run["status"], run["exit_code"], run["outputs"]) == ("failed", 3, [])


def test_success_without_a_mesh_is_a_failure(case):
    xml, work, fake = case
    run = run_moris(xml, work, command=fake("exit 0"))
    assert (run["status"], run["exit_code"]) == ("failed", 0)
    assert "no Exodus" in run["message"]


def test_other_inputs_run_without_the_meshgen_flag(case):
    xml, work, fake = case
    xml.write_text("<ParameterLists/>")
    assert run_moris(xml, work, command=fake('echo "$*"'))["status"] == "ok"
    assert (work / "moris.log").read_text() == "mesh.xml\n"


def test_moris_is_told_the_work_folder(case):
    xml, work, fake = case
    script = "import os; print(os.environ['PWD'])"  # a shell would correct a wrong PWD itself
    run_moris(xml, work, command=[sys.executable, "-c", script])
    assert (work / "moris.log").read_text().strip() == str(work)


def test_what_moris_reports_is_kept(case):
    xml, work, fake = case
    xml.write_text("<ParameterLists/>")
    report = '{"status": "ok", "exit_code": 0, "outputs": [], "criteria": [0.25], "criteria_names": ["IQIVolume"]}'
    run = run_moris(xml, work, command=fake(f"echo '{report}' > run.json; touch a.exo"))
    assert (run["criteria"], run["criteria_names"]) == ([0.25], ["IQIVolume"])
    assert [output["path"] for output in run["outputs"]] == ["a.exo"] and run["seconds"] >= 0
    # A run that writes no report must not show the numbers of the one before it.
    assert run_moris(xml, work, command=fake("exit 0"))["criteria"] == []


def test_the_error_of_moris_is_in_the_message(case):
    xml, work, fake = case
    xml.write_text("<ParameterLists/>")
    run = run_moris(xml, work, command=fake("""echo '{"status": "failed", "error": "no IWG"}' > run.json; exit 3"""))
    assert run["status"] == "failed" and run["message"].endswith("see moris.log: no IWG")


def test_options_go_before_the_input(case):
    xml, work, fake = case
    xml.write_text("<ParameterLists/>")
    run_moris(xml, work, command=fake('echo "$*"'), options=["--check-geometry"])
    assert (work / "moris.log").read_text() == "--check-geometry mesh.xml\n"


def test_missing_executable(case):
    xml, work, _ = case
    run = run_moris(xml, work, command=["/nonexistent/moris"])
    assert (run["status"], run["exit_code"]) == ("failed", 127)


def test_crash_is_named(case):
    xml, work, fake = case
    assert "SIGSEGV" in run_moris(xml, work, command=fake("kill -SEGV $$"))["message"]


def test_timeout_stops_child_processes(case):
    xml, work, fake = case
    run = run_moris(xml, work, command=fake("sleep 60 & echo $!; wait"), timeout=0.5)
    assert (run["status"], run["exit_code"]) == ("failed", 124)
    child = int((work / "moris.log").read_text())
    for _ in range(50):
        try:
            with open(f"/proc/{child}/stat") as status:
                if status.read().split()[2] == "Z":
                    return
        except FileNotFoundError:
            return
        time.sleep(0.05)
    pytest.fail("the child process is still running")


def test_missing_geometry_file(case):
    xml, work, _ = case
    (xml.parent / "parts" / "body.obj").unlink()
    with pytest.raises(FileNotFoundError, match="parts/body.obj"):
        run_moris(xml, work)


def test_geometry_outside_the_input_folder_is_refused(case):
    xml, work, _ = case
    (xml.parent.parent / "x.obj").touch()
    xml.write_text(MESHGEN.replace("parts/body.obj", "../x.obj"))
    with pytest.raises(ValueError, match="outside its own folder"):
        run_moris(xml, work)


def test_run_in_the_input_folder(case):
    xml, _, fake = case
    assert run_moris(xml, xml.parent, command=fake("touch a.exo"))["status"] == "ok"


def test_docker_command(case, monkeypatch):
    xml, work, fake = case
    docker = fake('echo "$@"; touch a.exo', name="docker")
    monkeypatch.setenv("PATH", os.path.dirname(docker[0]), prepend=os.pathsep)
    run = run_moris(xml, work, docker_image="moris:test")
    assert run["status"] == "ok"
    log = (work / "moris.log").read_text()
    assert f"source={work},target=/work" in log
    assert "--env PWD=/work" in log
    assert log.endswith("moris:test moris --meshgen mesh.xml\n")


def test_output_names(tmp_path):
    names = ["m.exo", "m.exo.4.0", "opt.exo.e-s.0012", "old.e", "a.obj", "run.json", "x.exec"]
    for name in names:
        (tmp_path / name).touch()
    found = [(o["path"], o["iteration"]) for o in collect_outputs(tmp_path)]
    assert found == [("m.exo", 0), ("m.exo.4.0", 0), ("old.e", 0), ("opt.exo.e-s.0012", 12)]
