"""Writes a case to disk and compiles it."""

from __future__ import annotations

import json
import shutil
import subprocess
from collections.abc import Mapping, Sequence
from pathlib import Path

from .cpp_writer import write_cpp
from .errors import CaseError
from .model import Case, check_references
from .schema import check_names, find_moris_root, load_schema
from .templates import create_case
from .xml_writer import write_xml


def build_case(template: str, design: str | Path | Mapping, out: str | Path, options: Mapping[str, object] | None = None,
               material: str | None = None, moris_root: str | Path | None = None, xml: bool = False) -> dict:
    """Write ``<name>.cpp``, the meshes it reads and ``case.json`` to ``out``. Returns the content of ``case.json``.

    With ``xml``, the input is ``<name>.xml`` instead, which Moris runs without a compiler. That works for every case that
    needs no functions of its own; for the others, the error names the functions.

    Every parameter name and enum value is checked against the Moris source before anything is written.
    """
    root = find_moris_root(moris_root)
    schema = load_schema(root) if root else None
    case = create_case(template, design, options, material, schema)
    problems = check_references(case) + (check_names(case, schema) if schema else [])
    if problems:
        raise CaseError("this Moris version does not accept the case:\n  " + "\n  ".join(problems))
    if schema is None:
        case.warnings.append("no Moris checkout was found, so parameter names were not checked; set MORISROOT")
    if xml and schema and "objective" not in schema.names("create_opt_problem_parameter_list"):
        raise CaseError("this checkout cannot run an XML file alone. The develop branch can.")
    return _write(case, Path(out), root, xml)


def _write(case: Case, out: Path, root: Path | None, xml: bool) -> dict:
    source = f"{case.name}.xml" if xml else f"{case.name}.cpp"
    text = write_xml(case) if xml else write_cpp(case)
    meshes = {Path(path).resolve() for path in case.sources}
    copied = {name for name, path in case.files.items() if Path(path).resolve() != (out / name).resolve()}
    for name in sorted({source, "case.json", *copied, *case.contents}):
        if (out / name).resolve() in meshes:
            raise CaseError(f"writing the case to {out} would overwrite the mesh file {name} of the design; "
                            "choose another folder")
    out.mkdir(parents=True, exist_ok=True)
    (out / source).write_text(text, encoding="utf-8")
    for name in copied:
        shutil.copyfile(case.files[name], out / name)
    for name, content in case.contents.items():
        (out / name).write_text(content, encoding="utf-8")
    manifest = {
        "schema": "moris-cad-case/1",
        "name": case.name,
        "template": case.template,
        "source": source,
        **({} if xml else {"library": f"{case.name}.so"}),
        "run": ["moris", source if xml else f"./{case.name}.so"],
        "files": sorted([*case.files, *case.contents]),
        "outputs": case.outputs,
        "criteria": case.criteria,
        **({"design_variables": case.design_variables} if case.design_variables else {}),
        "phases": {str(phase): name for phase, name in case.phases.items()},
        "regions": case.regions,
        "names_checked_against": str(root) if root else None,
        "warnings": case.warnings,
    }
    (out / "case.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def compile_case(out: str | Path, compiler: Sequence[str]) -> Path:
    """Compile the case in ``out`` to a shared object.

    ``compiler`` is the compiler with every flag and include path that Moris itself was built with, such as the
    ``command`` that CMake writes to ``compile_commands.json`` without its source and output.
    """
    folder = Path(out).resolve()
    manifest = json.loads((folder / "case.json").read_text(encoding="utf-8"))
    if "library" not in manifest:
        raise CaseError(f"{manifest['source']} runs as it is and needs no compiler")
    library = folder / manifest["library"]
    command = [*compiler, "-fPIC", "-shared", manifest["source"], "-o", library.name]
    result = subprocess.run(command, cwd=folder, capture_output=True, text=True)
    if result.returncode:
        raise CaseError(f"the case does not compile:\n{result.stderr[-4000:]}")
    return library
