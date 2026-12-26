"""The numbers on an example page are in the example's own files: the deck, its test and its build file.

Checked are the numbers with a decimal point or a power of ten. A page that does not pass yet is listed in NOT_YET.
"""
import math
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PAGES = {page.stem: page for page in sorted((ROOT / "doc/examples/exa").glob("*/*.md")) if page.stem != "index"}
SOURCES = {".cpp", ".hpp", ".py", ".txt", ".xml", ".m"}

NOT_YET = set("""
Bedding_Sensitivity_Test CAD_Cylinder_Hole_Radius Channel_2D_Compressible
Channel_with_Four_Cylinders_Static_Temp_Only Channel_with_Four_Cylinders_Transient Column_Buckling
Contact_Sensitivity_Test Couette_Flow_Static Embedded_Plate_Bracket Heated_Bubble_2D
Heated_Channel_2D Laplace_2D_Cell_Agglomeration LevelSet_ADV_Filter LevelSet_Boxbeam
LevelSet_Boxbeam_Adaptive_Refinement LevelSet_Boxbeam_Adaptive_Refinement_Restart LevelSet_CAD_Design
Level_Set_Beam_SIMP_Hole_Seeding Mach_Leading_Edge Named_CAD_Faces Parabolic_Indenter SA_Cut_Bar_Static
SA_Cut_PCBar_Transient STK_XTK_HeatConduction Shape_Sensitivity_Bspline Shape_Sensitivity_Sweep
Shape_Sensitivity_Sweep_NewIO Single_Phase_Hollow_Cylinder_Static Stefans_Problem_conform Stefans_Problem_cut
Struc_Contact_Patch_Test Struc_Hertz_Contact Thermal_Flow_About_Sphere_2D Thermal_Flow_About_Sphere_3D
Thermal_Turbulent_Flow_About_Sphere_2D Two_Channels_with_Separation_Wall_Transient Two_Material_Bar
UBend_Pseudo_Time_Continuation_Sensitivity_Test Voxel_Grain_Structure image_bear obj_sphere
pre_defined_diamond
""".split())    # pages with numbers that are calculated from the deck or measured in its results

SUPERSCRIPT = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")
POWER = re.compile(r"(?:(\d+(?:\.\d+)?) ?[×·] ?)?10([⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+)")
DECIMAL = re.compile(r"(?<![\w.])\d[\d,]*\.\d+(?:e[-+]?\d+)?(?!\w)|(?<![\w.])\d+e[-+]?\d+(?!\w)")
CODE_BLOCK = re.compile(r"^(`{3,})(?!\{|`)[^\n]*\n.*?^\1[ \t]*$|^(`{3,}\{.*?^`{3,}[ \t]*)$", re.DOTALL | re.MULTILINE)


def page_numbers(text):
    """(text, value, half of the last digit shown) of each checked number. Code blocks and link targets are left out."""
    text = CODE_BLOCK.sub(lambda block: block[2] or "", text)
    text = re.sub(r"\]\([^)\s]*\)|https?://\S+", "", text)
    numbers = []
    for shown in POWER.finditer(text):
        digits, scale = shown[1] or "1", 10.0**int(shown[2].translate(SUPERSCRIPT))
        numbers.append((shown[0], float(digits) * scale, 0.5 * scale * 10**-len(digits.partition(".")[2])))
    for shown in DECIMAL.finditer(POWER.sub(" ", text)):
        digits, _, exponent = shown[0].replace(",", "").partition("e")
        scale = 10.0**int(exponent or 0)
        numbers.append((shown[0], float(digits) * scale, 0.5 * scale * 10**-len(digits.partition(".")[2])))
    return numbers


def source_numbers(directory):
    text = "\n".join(path.read_text(errors="ignore") for path in directory.rglob("*") if path.suffix in SOURCES)
    return {float(number) for number in re.findall(r"(?<![\w.])(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", text)}


def missing_numbers(page):
    """The numbers of the page that its example's files do not contain, rounded as shown and within 0.5 %."""
    text = page.read_text(encoding="utf-8")
    known = {0.0}.union(*(source_numbers(ROOT / directory) for directory in re.findall(r"\{exa-summary\} (\S+)", text)))
    return [shown for shown, value, half in page_numbers(text)
            if not any(math.isclose(value, number, rel_tol=5e-3) and abs(value - number) <= half + 1e-9 * value for number in known)]


def test_page_numbers():
    text = "E = 2.1e5 and 1.5 × 10⁻³, not `2.70`\n```bash\nrun 9.9\n```\n```{figure} a_1.5.png\nat 0.25\n```\n[x](y-3.5.md) 10⁻⁸ Mesh 4.1b\n"
    assert [(shown, value) for shown, value, _ in page_numbers(text)] == [
        ("1.5 × 10⁻³", pytest.approx(1.5e-3)), ("10⁻⁸", pytest.approx(1e-8)), ("2.1e5", 2.1e5), ("2.70", 2.7), ("0.25", 0.25)]


@pytest.mark.parametrize("name", sorted(PAGES))
def test_numbers_are_in_the_example(name):
    missing = missing_numbers(PAGES[name])
    if name in NOT_YET:
        assert missing, f"every number of {name} is in the example now: take it out of NOT_YET"
    else:
        assert not missing, f"{PAGES[name].relative_to(ROOT)}: not in the example's files: {', '.join(missing)}"
