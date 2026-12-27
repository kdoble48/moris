# Cantilever from an XML file

A cantilever plate with one round hole. The optimizer moves the hole and changes its radius to make the plate as stiff as
possible with a limited area. The whole input is one XML file: there is nothing to compile, and the objective and the
constraint are formulas.

```{exa-summary} projects/EXA/optimization/Cantilever_From_XML
```

## Problem

| | |
|---|---|
| Domain | 3 × 1 plate of unit thickness in plane stress, 60 × 20 elements |
| Hole | `CIRCLE` with center (`hole_x`, `hole_y`) and radius `hole_radius` |
| Material | linear elastic, E = 2.1 × 10¹¹, ν = 0.3, phase 1 |
| Support | zero displacement on side set 4 (x = 0), unsymmetric Nitsche |
| Load | total force (0, −1000) on side set 2 (x = 3) |
| Objective | strain energy, divided by its first value |
| Constraint | area ≤ 2.8, so the hole has an area of at least 0.2 |

| Dimension | Lower bound | Initial value | Upper bound |
|---|---|---|---|
| `hole_x` | 0.5 | 1.03 | 2.5 |
| `hole_y` | 0.3 | 0.52 | 0.7 |
| `hole_radius` | 0.1 | 0.2 | 0.28 |

Bending is largest at the support and zero at the loaded end, and in each section it is smallest on the neutral axis. The hole
should therefore move toward the loaded end and to mid-height, where the material carries the least.

## Result

```{figure} img/Cantilever_From_XML_result.png
:name: cantilever-from-xml-result
:width: 100%
:alt: Von Mises stress in the plate before and after the optimization, and the strain energy at each optimizer step

The hole moves to (2.34, 0.50) with a radius of 0.253, and the strain energy falls from 0.300 mJ to 0.293 mJ. The plate without a hole
stores 0.277 mJ. The optimizer starts at the design of the gradient check, with the hole at (0.93, 0.57).
```

The strain energy rises in the first steps because the hole first has to grow to meet the area constraint.

## The input

A dimension has a lower bound, an initial value, an upper bound and a name:

```xml
<Geometry>
  <field_type>CIRCLE</field_type>
  <center_x>0.5, 1.03, 2.5, hole_x</center_x>
  <center_y>0.3, 0.52, 0.7, hole_y</center_y>
  <radius>0.1, 0.2, 0.28, hole_radius</radius>
</Geometry>
```

The objective and constraint use the names of IQIs. MORIS derives their gradients from the formulas:

```xml
<OptimizationProblem>
  <is_optimization_problem>true</is_optimization_problem>
  <objective>IQIStrainEnergy / initial( IQIStrainEnergy )</objective>
  <constraints>IQIVolume &lt;= 2.8</constraints>
</OptimizationProblem>
```

All parameters that are not in the file have their default values. {doc}`Input as an XML file <../../../user-guide/xml-input>`
describes the format.

## What the test checks

- At `hole_x` = 0.93, `hole_y` = 0.57 and `hole_radius` = 0.23, the analytic gradients of the objective and the constraint equal
  the central finite differences to a relative tolerance of 10⁻⁵.
- The last design file has the names of the three dimensions.
- The hole ends at x = 2.34, to 3%, and at mid-height, to 1%, with a radius of 0.253 and a strain energy of 0.293 mJ, both to 0.5%.

## Run it

Check the input and the geometry of the first design before the run. This takes about 2 s and lists the area of the hole and of the plate:

```bash
moris --check-geometry Cantilever_From_XML.xml
```

Then run the optimization, which takes about 13 s on one process:

```bash
moris Cantilever_From_XML.xml
```

or as a test, in a build with `MORIS_USE_EXAMPLES=ON`:

```bash
ctest -R Cantilever_From_XML --output-on-failure
```
