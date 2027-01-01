# Input as an XML file

An analysis or an optimization can be a single XML file, with no input deck to compile:

```bash
moris Cantilever.xml
mpirun -n 4 moris Cantilever.xml
```

The file has the same modules, parameter lists and parameters as a C++ deck (see {doc}`deck-anatomy`).
{doc}`Cantilever from an XML file <../examples/exa/optimization/Cantilever_From_XML>` is a complete example.

## Structure

```xml
<ParameterLists>
  <GEN>                                 <!-- module -->
    <GEOMETRIES>                        <!-- submodule -->
      <Geometry>                        <!-- one parameter list -->
        <field_type>CIRCLE</field_type>
        <center_x>0.5</center_x>
        <radius>0.1, 0.2, 0.4, hole_radius</radius>
      </Geometry>
    </GEOMETRIES>
  </GEN>
</ParameterLists>
```

| Module | Submodules, with the element for one parameter list |
|---|---|
| `OPT` | `OPTIMIZATION_PROBLEMS` (`OptimizationProblem`), `INTERFACE` (`Interface`), `ALGORITHMS` (`Algorithms`) |
| `HMR` | `GENERAL` (`General`), `LAGRANGE_MESHES` (`LagrangeMeshes`), `BSPLINE_MESHES` (`BSplineMeshes`) |
| `GEN` | `GENERAL` (`General`), `GEOMETRIES` (`Geometry`), `PROPERTIES` (`Field`) |
| `FEM` | `PROPERTIES` (`Property`), `CONSTITUTIVE_MODELS` (`CM`), `STABILIZATION` (`SP`), `IWG` (`IWG`), `IQI` (`IQI`), `COMPUTATION` (no element), `FIELDS` (`Field`), `PHASES` (`MaterialPhase`), `MATERIAL_MODELS` (`MM`) |
| `SOL` | `LINEAR_ALGORITHMS` (`LinearAlgorithm`), `LINEAR_SOLVERS` (`LinearSolver`), `NONLINEAR_ALGORITHMS` (`NonLinearAlgorithm`), `NONLINEAR_SOLVERS` (`NonLinearSolver`), `TIME_SOLVER_ALGORITHMS` (`TimeSolverAlgorithm`), `TIME_SOLVERS` (`TimeSolver`), `SOLVER_WAREHOUSE` (`SolverWarehouse`), `PRECONDITIONERS` (`Preconditioner`) |
| `VIS` | `General` (`OutputMesh`) |
| `STK`, `XTK`, `MSI`, `MIG`, `WRK` | `General` (no element) |
| `MORISGENERAL` | `Remeshing`, `Refinement`, `Mapping` (no element) |

Where there is no element for one list, the parameters are directly in the submodule. `moris --schema parameters.json`
writes every module, list and parameter with its type, default and valid values.

- A parameter that is not in the file has its default value.
- A module that is not in the file is disabled, except `OPT`, which has its default values.
- A misspelled module, list or parameter is an error, and so is a value that cannot be read. `moris --check Cantilever.xml`
  only checks the input. `moris --check-geometry Cantilever.xml` also builds the mesh of the first design and lists the volume of
  each phase, the area of each surface, and loads that act on nothing.
- A name that cannot be an XML element, for example because it has spaces, goes in an attribute:
  `<Parameter name="fact: level-of-fill">2</Parameter>`.

## Values

| Type | Example |
|---|---|
| Number, text | `0.25`, `PropYoungs,Material` |
| Yes or no | `true` or `1`, `false` or `0` |
| List | `60, 20` or `{60, 20}` |
| Enum | its name, such as `STRUC_LINEAR_BULK`, or its number |
| Pair of texts | `UX,UY \| Displacement`, with a vertical bar between the two |
| Dimension that stays the same | `0.25` |
| Dimension that the optimizer changes | `0.1, 0.25, 0.4` for the lower bound, initial value and upper bound, with a name as an optional fourth entry |

The initial value has to be within the bounds. Dimensions with the same name are one design variable.

Some submodules hold different kinds of lists. One parameter selects the kind, and it must be in the file: `field_type` for
geometries, properties and fields, `algorithm` for optimization algorithms, `Solver_Implementation` for linear algorithms and
`Preconditioner_Implementation` for preconditioners. An imported surface is a geometry with the `geometry_type` `surface_mesh`. An entry in the `PROPERTIES` of `GEN` is a field
that geometries are made from, or, if it has a `pdv_type`, a design-dependent property.

## Objective and constraints

The objective and the constraints are formulas of IQI names in the optimization problem:

```xml
<OptimizationProblem>
  <is_optimization_problem>true</is_optimization_problem>
  <objective>IQIStrainEnergy / initial( IQIStrainEnergy ) + 0.1 * IQIPerimeter</objective>
  <constraints>IQIVolume &lt;= 2.8; IQIMass >= 1</constraints>
</OptimizationProblem>
```

- A formula has names, numbers, `+ - * /`, powers such as `IQIMaxStress ^ 0.125`, and parentheses. An exponent has to be a number.
  MORIS derives the gradients from the formula.
- `initial( … )` is the value in the first design of the run. It does not change afterwards.
- Constraints are separated by semicolons and compare with `<=`, `>=` or `==`. XML needs `&lt;` for the character `<`.
- MORIS fills in `IQI_types` with the names from the formulas. If the file has `IQI_types`, it must include all of them.
  A name that is not an IQI of `FEM` is an error.
- A C++ deck can use the same two parameters instead of the functions for the objective and constraints.

## Functions

These functions are built in, so a file can use their names:

| Name | Use |
|---|---|
| `Func_Const` | property with a constant value |
| `Func_Diagonal` | property with a diagonal matrix, which selects the directions of a support: `1.0; 0.0` holds x only |
| `Output_Criterion` | writes every result |

A deck that needs its own functions, such as a load that varies in space, is compiled as usual. Its parameters can still come
from an XML file, when both are given:

```bash
moris Deck.so Changes.xml
```

A module in the XML file then changes the module from the deck. Where a submodule has one general list, only the parameters in
the file change. Other lists in a submodule are replaced by those in the file. Modules that are not in the file stay as they are
in the deck.

## From a deck to an XML file

Every run writes `Parameter_Receipt.xml` with all parameters it was given, including the default values. It is a valid input file:
a run with it gives the same results, if the deck has no functions of its own. If it has some, give the deck beside the receipt.

There is one exception. A geometry with the `field_type` `USER_DEFINED` passes its variables to the function of the deck in the
order they are listed. An XML file can only name them `variable_1`, `variable_2` and so on, so that a misspelled parameter is not
taken for a variable. Rename them in the receipt if the deck has other names, such as `radius`.
