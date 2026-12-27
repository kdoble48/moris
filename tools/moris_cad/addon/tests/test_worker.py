"""The worker without Moris: how it is started, what it checks, and the surface it hands to Blender."""

import json
import os
import subprocess
import sys
import time
from pathlib import Path, PurePosixPath, PureWindowsPath

import numpy as np
import pytest

from moris_cad.addon import worker
from moris_cad.addon.moris_blender.run import Run, tools_folder
from moris_cad.addon.surface import _without_slivers, mirrored, part_surface
from moris_cad.addon.tests.test_setup import block
from moris_cad.results.tests.exodus_files import hex_grid, write


def test_moris_on_this_computer():
    assert worker.Place(program="/opt/moris --quiet").moris(Path("/runs")) == ["/opt/moris", "--quiet"]
    assert worker.Place(processes=4).moris(Path("/runs")) == ["mpirun", "-np", "4", "moris"]


def test_moris_in_a_container():
    command = worker.Place("docker", image="moris:hot", processes=2).moris(PurePosixPath("/runs"))
    assert command[:2] == ["docker", "run"] and "type=bind,source=/runs,target=/work" in command
    assert command[-5:] == ["moris:hot", "mpirun", "-np", "2", "moris"]


def test_moris_in_wsl():
    command = worker.Place("wsl", image="moris:hot", distribution="Ubuntu").moris(PureWindowsPath(r"C:\My runs\part"))
    assert command[:5] == ["wsl", "-d", "Ubuntu", "-e", "docker"]
    assert "type=bind,source=/mnt/c/My runs/part,target=/work" in command
    with pytest.raises(worker.WorkerError, match="drive"):
        worker.wsl_path(PureWindowsPath(r"\\server\share\part"))


def test_the_mesh_is_compared_with_the_part():
    case = {"phases": {"0": "part", "1": "void"}, "regions": [{"id": "load_1", "mesh_set_names": ["a", "b"], "expected_area": 100.0}]}

    def measured(volume, *areas):
        return {"phases": [{"phase": 0, "measure": volume}], "sets": [{"name": n, "measure": a} for n, a in zip("ab", areas)]}

    assert worker._compare(measured(1000.0, 60.0, 40.0), 1000.0, case) == []
    assert "-10.0% volume" in worker._compare(measured(900.0, 60.0, 40.0), 1000.0, case)[0]
    assert "-20.0% area" in worker._compare(measured(1000.0, 80.0), 1000.0, case)[0]
    with pytest.raises(worker.WorkerError, match="load_1 is not in the mesh"):
        worker._compare(measured(1000.0), 1000.0, case)


def test_faces_between_whole_and_cut_cells_are_left_out(tmp_path):
    """Moris writes whole and cut cells as separate blocks, so each has faces where the two meet."""
    coords, cells = hex_grid(2, 1, 1, size=(2.0, 1.0, 1.0))
    stress = {"VON_MISES": [np.array([[1.0]]), np.array([[3.0]])]}
    movement = {"UX": coords[None, :, 0], "UY": 0 * coords[None, :, 0], "UZ": 0 * coords[None, :, 0]}
    write(tmp_path / "out.exo", coords, [("whole", "HEX8", cells[:1]), ("cut", "HEX8", cells[1:])], times=[0.0],
          nodal=movement, elemental=stress)
    surface = part_surface(tmp_path / "out.exo", {"origin": [0, 0, 0], "size": [2.0, 1.0, 1.0], "elements": [2, 1, 1]})
    assert len(surface.arrays["sizes"]) == 10  # 12 faces of two cubes, less the two that touch
    assert len(surface.arrays["points"]) == 12  # and the four nodes between them only once
    assert surface.largest_stress == 3.0 and surface.largest_displacement == 2.0
    assert sorted(surface.arrays["stress"]) == [1.0] * 5 + [3.0] * 5


def test_faces_without_an_area_are_left_out():
    loops, sizes, stress = _without_slivers(np.array([0, 1, 2, 3, 3, 4, 5, 6, 6, 7]), np.array([3, 3, 4]), np.array([1.0, 2.0, 3.0]))
    assert loops.tolist() == [0, 1, 2, 5, 6, 7] and sizes.tolist() == [3, 3] and stress.tolist() == [1.0, 3.0]


def volume(arrays) -> float:
    """The volume inside a closed surface of quadrilaterals."""
    a, b, c, d = np.moveaxis(arrays["points"][arrays["loops"].reshape(-1, 4)].astype(float), 1, 0)
    return float(sum(np.einsum("ij,ij->i", a, np.cross(p, q)).sum() for p, q in ((b, c), (c, d))) / 6)


def test_half_a_design_is_mirrored(tmp_path):
    coords, cells = hex_grid(2, 1, 1, size=(2.0, 1.0, 1.0))
    movement = {name: coords[None, :, 0] for name in ("UX", "UY", "UZ")}
    write(tmp_path / "out.exo", coords, [("part", "HEX8", cells)], times=[0.0], nodal=movement)
    half = part_surface(tmp_path / "out.exo", {"origin": [0, 0, 0], "size": [2.0, 1.0, 1.0], "elements": [2, 1, 1]}).arrays
    assert volume(half) == pytest.approx(2.0)
    whole = mirrored(half, 0, 2.0)
    assert len(whole["sizes"]) == 2 * (10 - 1) and len(whole["points"]) == 5 * 4  # no faces on the plane, and its points once
    assert volume(whole) == pytest.approx(4.0)
    end = whole["points"][:, 0] == 4.0
    assert end.sum() == 4 and not whole["displacement"][end].any()


def test_the_compiler_of_moris():
    pytest.importorskip("manifold3d")
    pytest.importorskip("OCP")
    from moris_cad.addon.shape import ShapeError, compile_command

    entries = [{"file": "/m/projects/GEN/a.cpp", "command": "c++ -c a.cpp"}, {"file": "/m/projects/mains/main.cpp", "command": "c++ -c main.cpp"},
               {"file": "/m/projects/mains/input_file.cpp", "command": "ccache /usr/bin/mpic++ -DA=\"1\" -I/m/x -O3 -MD -MT o.o -MF o.d "
                                                                       "-o o.o -c /m/projects/mains/input_file.cpp"}]
    assert compile_command(json.dumps(entries)) == ["/usr/bin/mpic++", "-DA=1", "-I/m/x", "-O3"]
    with pytest.raises(ShapeError):
        compile_command(json.dumps(entries[:1]))


def follow(run: Run, seconds: float = 60.0) -> Run:
    end = time.monotonic() + seconds
    while run.busy and time.monotonic() < end:
        run.update()
        time.sleep(0.05)
    assert not run.busy
    return run


def test_blender_hears_from_the_worker(tmp_path):
    block().write(tmp_path)
    run = Run(tmp_path)
    run.start(sys.executable, tools_folder(), ["--program", "false"])
    follow(run)
    assert run.done is None and "The log is" in run.error and run.stage == "Checking the mesh"
    assert (tmp_path / "case").is_dir()


def test_a_failure_with_several_processes_is_tried_with_one(tmp_path, capsys, monkeypatch):
    tried = []

    def fail(source, place, options=()):
        tried.append(place.processes)
        raise worker.MorisError("Moris exited with code 4")

    monkeypatch.setattr(worker, "_moris", fail)
    block().write(tmp_path)
    assert worker.main([str(tmp_path), "--processes", "3"]) == 1
    lines = [json.loads(line) for line in capsys.readouterr().out.splitlines()]
    assert tried == [3, 1]
    assert [line["warning"] for line in lines if "warning" in line][-1].startswith("Moris failed with 3 processes, so it runs with one")


def test_walls_too_thin_to_optimize_are_refused_before_moris_runs(tmp_path, capsys, monkeypatch):
    monkeypatch.setattr("moris_cad.addon.shape.compiler", lambda place, folder: ["c++"])
    monkeypatch.setattr(worker, "_moris", lambda *_: pytest.fail("Moris ran"))
    block(share=np.full(12, 0.6), cell_size=np.full(12, 5.0)).write(tmp_path)
    assert worker.main([str(tmp_path), "--optimize"]) == 1
    assert "too thin to optimize" in json.loads(capsys.readouterr().out.splitlines()[-1])["error"]


def test_an_open_part_is_refused(tmp_path, capsys):
    part = block()
    part.write(tmp_path)
    faces = (tmp_path / "part.obj").read_text().splitlines()
    (tmp_path / "part.obj").write_text("\n".join(faces[:-1]) + "\n")
    assert worker.main([str(tmp_path), "--program", "false"]) == 1
    assert "closed surface" in json.loads(capsys.readouterr().out.splitlines()[-1])["error"]


def test_a_missing_python(tmp_path):
    run = Run(tmp_path)
    run.start(str(tmp_path / "nothing"), tools_folder(), [])
    assert "Cannot start" in run.error


def slow_moris(folder: Path) -> Path:
    """Something in place of Moris that writes down its number and does not end by itself."""
    program = folder / "slow"
    program.write_text(f"#!/bin/sh\necho $$ > {folder}/number\nsleep 60\n")
    program.chmod(0o755)
    block().write(folder)
    return program


def wait_for(condition) -> bool:
    end = time.monotonic() + 20
    while not condition() and time.monotonic() < end:
        time.sleep(0.05)
    return condition()


def is_running(number: Path) -> bool:
    try:
        os.kill(int(number.read_text()), 0)
    except ProcessLookupError:
        return False
    return True


@pytest.mark.skipif(os.name == "nt", reason="needs a shell script")
def test_stop_ends_moris(tmp_path):
    run, number = Run(tmp_path), tmp_path / "number"
    run.start(sys.executable, tools_folder(), ["--program", str(slow_moris(tmp_path))])
    assert wait_for(lambda: number.is_file() and number.read_text().strip())
    run.stop()
    assert run.stage == "Stopping"
    follow(run)
    assert run.error == "Stopped." and not is_running(number)


@pytest.mark.skipif(os.name == "nt", reason="needs a shell script")
def test_moris_ends_when_blender_is_gone(tmp_path):
    number = tmp_path / "number"
    blender = subprocess.Popen([sys.executable, "-c", f"""
import sys, time
from pathlib import Path
from moris_cad.addon.moris_blender.run import Run, tools_folder
Run(Path({str(tmp_path)!r})).start(sys.executable, tools_folder(), ["--program", {str(slow_moris(tmp_path))!r}])
time.sleep(60)
"""], env=os.environ | {"PYTHONPATH": str(tools_folder())})
    assert wait_for(lambda: number.is_file() and number.read_text().strip()) and is_running(number)
    blender.kill()
    blender.wait()
    assert wait_for(lambda: not is_running(number))
