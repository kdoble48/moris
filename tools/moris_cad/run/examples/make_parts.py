"""Draws the reference parts of this folder. ``python make_parts.py`` writes the STEP files. Lengths in mm."""

from __future__ import annotations

from pathlib import Path

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
from OCP.IFSelect import IFSelect_RetDone
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.STEPControl import STEPControl_StepModelType, STEPControl_Writer


def cylinder(x, y, z, radius, height):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x, y, z), gp_Dir(0, 0, 1)), radius, height).Shape()


def cut(shape, *tools):
    for tool in tools:
        shape = BRepAlgoAPI_Cut(shape, tool).Shape()
    return shape


def tapered_bar(start, end):
    """A bar along x between two rectangles, each given as (x, half width, bottom, top)."""
    loft = BRepOffsetAPI_ThruSections(True, True)
    for x, half, bottom, top in (start, end):
        corners = [(-half, bottom), (half, bottom), (half, top), (-half, top)]
        outline = BRepBuilderAPI_MakePolygon(*(gp_Pnt(x, y, z) for y, z in corners), True)
        loft.AddWire(outline.Wire())
    loft.Build()
    return loft.Shape()


def bracket():
    """An L of two plates of 10 mm, 80 mm long, 40 mm wide and 40 mm high, with two holes for M5 bolts (5.5 mm)."""
    foot = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(80, 40, 10)).Shape()
    wall = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(10, 40, 40)).Shape()
    merged = ShapeUpgrade_UnifySameDomain(BRepAlgoAPI_Fuse(foot, wall).Shape())
    merged.Build()
    return cut(merged.Shape(), cylinder(40, 20, -1, 2.75, 12), cylinder(65, 20, -1, 2.75, 12))


def plate():
    """A 180 x 60 x 10 plate with two bolt holes of 10 mm and one hole of 20 mm."""
    blank = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(180, 60, 10)).Shape()
    return cut(blank, cylinder(18, 15, -1, 5, 12), cylinder(18, 45, -1, 5, 12), cylinder(100, 30, -1, 10, 12))


def crank():
    """A hollow bicycle crank arm, 170 mm between the axles, with a 24 mm bore and a stub for the pedal."""
    shape = tapered_bar((0, 18, 0, 18), (170, 15, 0, 16))
    for part in (cylinder(0, 0, 0, 18.25, 20), cylinder(170, 0, 0, 15, 16), cylinder(170, 0, 15, 9, 2)):
        shape = BRepAlgoAPI_Fuse(shape, part).Shape()
    shape = cut(shape, tapered_bar((24, 14, 3, 15), (150, 12, 3, 13)), cylinder(0, 0, -1, 12, 22))
    merged = ShapeUpgrade_UnifySameDomain(shape)
    merged.Build()
    return merged.Shape()


def write(path, shape):
    writer = STEPControl_Writer()
    writer.Transfer(shape, STEPControl_StepModelType.STEPControl_AsIs)
    if writer.Write(str(path)) != IFSelect_RetDone:
        raise RuntimeError(f"cannot write {path}")


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent
    write(folder / "bracket.step", bracket())
    write(folder / "plate.step", plate())
    write(folder / "crank.step", crank())
