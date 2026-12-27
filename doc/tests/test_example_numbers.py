"""The numbers on an example page are in the example's own files (the deck, its test and its build file) or follow from them.

doc/examples/exa/numbers.yml has the formula of each calculated number, and doc/examples/exa/results/ the values that
doc/examples/exa/measure.py read from the output of the runs. Checked are the numbers with a decimal
point or a power of ten. A page that does not pass yet is listed in NOT_YET.
"""
import math
import re
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
PAGES = {page.stem: page for page in sorted((ROOT / "doc/examples/exa").glob("*/*.md")) if page.stem != "index"}
CALCULATED = yaml.load((ROOT / "doc/examples/exa/numbers.yml").read_text(encoding="utf-8"), yaml.BaseLoader)    # all as text
FUNCTIONS = {name: getattr(math, name) for name in ("pi", "sqrt", "log", "exp", "tan")}
SOURCES = {".cpp", ".hpp", ".py", ".txt", ".xml", ".m"}

NOT_YET = {"Embedded_Plate_Bracket", "LevelSet_ADV_Filter", "LevelSet_CAD_Design", "Struc_Hertz_Contact"}    # pages with measured numbers that are not in results/ yet

SUPERSCRIPT = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")
POWER = re.compile(r"(?:(?<![\w.])(\d+(?:\.\d+)?) ?[×·] ?)?(?<![\d.])10([⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+)")
DECIMAL = re.compile(r"(?<![\w.])\d[\d,]*\.\d+(?:e[-+]?\d+)?(?!\w)|(?<![\w.])\d+e[-+]?\d+(?!\w)")
CODE_BLOCK = re.compile(r"^(`{3,})(?!\{|`)[^\n]*\n.*?^\1[ \t]*$|^(`{3,}\{.*?^`{3,}[ \t]*)$", re.DOTALL | re.MULTILINE)


def page_numbers(text):
    """(text, value, half of the last digit shown) of each checked number. Code blocks and link targets are left out."""
    text = CODE_BLOCK.sub(lambda block: block[2] or "", text)
    text = re.sub(r"\]\([^)\s]*\)|https?://\S+|doi:[^]\s]+|§\d+\.\d+", "", text)
    numbers = []
    for shown in POWER.finditer(text):
        digits, scale = shown[1] or "1", 10.0**int(shown[2].translate(SUPERSCRIPT))
        numbers.append((shown[0], float(digits) * scale, 0.5 * scale * 10**-len(digits.partition(".")[2])))
    for shown in DECIMAL.finditer(POWER.sub(" ", text)):
        digits, _, exponent = shown[0].replace(",", "").partition("e")
        scale = 10.0**int(exponent or 0)
        numbers.append((shown[0], float(digits) * scale, 0.5 * scale * 10**-len(digits.partition(".")[2])))
    return numbers


def source_numbers(source):
    files = [source] if source.is_file() else [path for path in source.rglob("*") if path.suffix in SOURCES]
    text = "\n".join(path.read_text(errors="ignore") for path in files)
    return {float(number) for number in re.findall(r"(?<![\w.])(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", text)}


def missing_numbers(page):
    """The numbers of the page that its example's files do not contain (within 0.5 %) and no formula gives, rounded as shown."""
    text = page.read_text(encoding="utf-8")
    shown_numbers = page_numbers(text)
    formulas = dict(CALCULATED.get(page.stem, {}))
    sources = re.findall(r"\{exa-summary\} (\S+)", text) + formulas.pop("files", [])
    results = ROOT / f"doc/examples/exa/results/{page.stem}.json"
    measured = source_numbers(results) if results.is_file() else set()
    known = {0.0}.union(*(source_numbers(ROOT / source) for source in sources))
    missing = [f"{number} in the formula of {shown}" for shown, formula in formulas.items()
               for number in re.findall(r"\d+\.\d*(?:e[-+]?\d+)?|\d+e[-+]?\d+", formula) if float(number) not in known]
    missing += [f"{unused} of numbers.yml, which the page does not show" for unused in formulas.keys() - {number[0] for number in shown_numbers}]
    for shown, value, half in shown_numbers:
        if shown in formulas:
            found = abs(value - eval(formulas[shown], {"__builtins__": {}}, FUNCTIONS)) <= half
        else:
            found = any(abs(value - number) <= half + 1e-9 * value for number in measured) or any(
                math.isclose(value, number, rel_tol=5e-3) and abs(value - number) <= half + 1e-9 * value for number in known)
        if not found:
            missing.append(shown)
    return missing


def test_page_numbers():
    text = "E = 2.1e5 and 1.5 × 10⁻³, not `2.70`\n```bash\nrun 9.9\n```\n```{figure} a_1.5.png\nat 0.25\n```\n[x](y-3.5.md) 10⁻⁸ Mesh 4.1b, 7.5e5 × 10⁻⁶\n"
    assert [(shown, value) for shown, value, _ in page_numbers(text)] == [
        ("1.5 × 10⁻³", pytest.approx(1.5e-3)), ("10⁻⁸", pytest.approx(1e-8)), ("10⁻⁶", pytest.approx(1e-6)), ("2.1e5", 2.1e5), ("2.70", 2.7), ("0.25", 0.25), ("7.5e5", 7.5e5)]


def test_formulas_belong_to_pages():
    assert CALCULATED.keys() <= PAGES.keys()


@pytest.mark.parametrize("name", sorted(PAGES))
def test_numbers_are_in_the_example(name):
    missing = missing_numbers(PAGES[name])
    if name in NOT_YET:
        assert missing, f"every number of {name} is in the example or calculated now: take it out of NOT_YET"
    else:
        assert not missing, f"{PAGES[name].relative_to(ROOT)}: not in the example's files, without a formula in numbers.yml, and not in results/: {', '.join(missing)}"
