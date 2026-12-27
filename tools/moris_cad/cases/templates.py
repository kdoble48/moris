"""The analysis templates. Each one turns a design into a :class:`Case`."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, fields
from pathlib import Path

from .design import Design, load_design
from .errors import CaseError
from .geometry import (REMOVED, SOLID, VOID, LevelSet, add_geometries, build_geometry, identifier, name_faces,
                       phase_table, read_mesh, used_variables)
from .geometry import plane as plane_level_set
from .materials import Material, get_material, require
from .model import Case, Enum, Pair, Vec
from .regions import LOAD_TYPES, TRIANGLE_CODE, Region, build_regions
from .schema import SURFACE_MESH_FACTORY, Schema


@dataclass(frozen=True)
class Options:
    """Choices that are not part of the design. Every one has a default that works for a first run."""

    # Polynomial order of the displacements or temperatures. None picks 2 for elasticity and heat, 1 for optimization.
    order: int | None = None
    # 2D elasticity only: plane_stress or plane_strain, both per unit thickness.
    plane: str = "plane_stress"
    # Amesos solver. Automatic lets Moris take the fastest one of its build: MUMPS, Pardiso, UMFPACK or KLU.
    linear_solver: str = "Automatic"
    # Keep the sharp edges of mesh solids, so that a load on a flat face acts on the whole face. False cuts the signed
    # distance between grid nodes instead, which rounds the edges off.
    crisp_edges: bool = True
    # Compliance minimization
    volume_fraction: float = 0.5
    # Weight of the interface length or area. None picks 0 in 2D, where it brings nothing, 0.05 in 3D, and 0.5 with the start
    # "shape".
    perimeter_penalty: float | None = None
    # None picks 60 in 2D and 50 in 3D, or 200 with the start "shape", which stops by itself when the design has settled.
    max_iterations: int | None = None
    # The first design. "shape" is the part itself, a little smaller all around, so that its boundary can move inward from
    # every face. "holes" is the part with a grid of holes. None picks "shape" for parts made of meshes.
    start: str | None = None
    # The largest share of the material that one iteration may take away. If the limit falls faster than the boundary can
    # follow, thin places have no way to grow back and break. 0 asks for all of it at once. None picks 0.01 with the start
    # "shape", else 0.
    volume_step: float | None = None
    # How much smaller all around, in cells, the solved design is than the part to be made. The volume counts the part to be made.
    # Walls of that part are thicker than two skins, also where the solved design gets very thin.
    skin: float = 0.0
    # Weight of the stress in the objective, next to the strain energy. The strain energy hardly feels a short thin neck, so without
    # this weight the design can pinch off. None picks 1 with the start "shape", else 0.
    stress_weight: float | None = None
    # Smooths the optimized boundary: every design variable is averaged with its neighbours within this many cells.
    # 0 switches it off, None picks 1.5 to 4 cells by the grid in 2D, 2 cells in 3D. Members must be wider than this.
    # The faces and edges of the CAD solids are other level sets, which the filter never touches.
    filter_radius: float | None = None
    # Polynomial order of the optimized boundary: 1 straight pieces, 2 curved. None picks 2 in 2D and 1 in 3D, where a
    # curved boundary takes several times longer.
    design_order: int | None = None
    # How far MMA may move the design in one iteration. None picks 0.05 in 2D and 0.03 in 3D.
    step_size: float | None = None
    # Starting holes per axis. In 2D every second column along the longest axis is shifted.
    holes: tuple[int, ...] | None = None
    # Material kept around supports and loads. None picks two cells.
    keep_thickness: float | None = None
    # Dimension optimization: the largest volume of the part, in the units of the design. None keeps the volume of the
    # first design, so the part gets stiffer without getting heavier.
    volume_limit: float | None = None
    # auto: mma where this checkout has it, else gcmma. sweep checks the gradients once and changes nothing.
    algorithm: str = "auto"


def make_options(values: Mapping[str, object] | None) -> Options:
    """Options from plain values, with a clear error for an unknown or impossible one."""
    known = {field.name for field in fields(Options)}
    unknown = set(values or {}) - known
    if unknown:
        raise CaseError(f"unknown options {', '.join(sorted(unknown))}; known: {', '.join(sorted(known))}")
    options = Options(**(values or {}))
    if options.order not in (None, 1, 2, 3):
        raise CaseError("order must be 1, 2 or 3")
    if options.plane not in ("plane_stress", "plane_strain"):
        raise CaseError("plane must be plane_stress or plane_strain")
    if not 0 < options.volume_fraction < 1:
        raise CaseError("volume_fraction must be between 0 and 1")
    if (options.perimeter_penalty or 0) < 0 or (options.max_iterations is not None and options.max_iterations < 1):
        raise CaseError("perimeter_penalty must not be negative and max_iterations must be at least 1")
    if (options.filter_radius or 0) < 0 or options.design_order not in (None, 1, 2):
        raise CaseError("filter_radius must not be negative and design_order must be 1 or 2")
    if options.step_size is not None and not 0 < options.step_size <= 1:
        raise CaseError("step_size must be above 0 and at most 1")
    if options.start not in (None, "shape", "holes"):
        raise CaseError("start must be shape or holes")
    if options.volume_step is not None and not 0 <= options.volume_step < 1:
        raise CaseError("volume_step must be at least 0 and below 1")
    if options.volume_limit is not None and options.volume_limit <= 0:
        raise CaseError("volume_limit must be positive")
    if options.algorithm not in ("auto", "mma", "gcmma", "sweep"):
        raise CaseError("algorithm must be auto, mma, gcmma or sweep")
    return options


def _has_parameter(schema: Schema | None, factory: str, name: str) -> bool:
    """Whether the checkout has a parameter. Without a checkout to look at, assume that it does."""
    try:
        return schema is None or name in schema.names(factory)
    except CaseError:
        return False


def create_case(template: str, design: str | Path | Mapping | Design, options: Mapping[str, object] | None = None,
                material: str | None = None, schema: Schema | None = None) -> Case:
    """Build a case. ``material`` overrides the one named by the solids, ``schema`` picks the optimizer."""
    if template not in TEMPLATES:
        raise CaseError(f"unknown template {template!r}; known: {', '.join(TEMPLATES)}")
    if not isinstance(design, Design):
        design = load_design(design, variables=template == DIMENSIONS)
    return TEMPLATES[template](_Builder(template, design, make_options(options), material, schema))


class _Builder:
    """Shared steps of all templates."""

    def __init__(self, template: str, design: Design, options: Options, material: str | None,
                 schema: Schema | None):
        self.design = design
        self.options = options
        self.schema = schema
        self.dimension = design.dimension
        self.case = Case(identifier(design.name), template, design.dimension)
        crisp = options.crisp_edges and (_has_parameter(schema, SURFACE_MESH_FACTORY, "crisp_edges"))
        self.geometry = build_geometry(design, crisp, _has_parameter(schema, SURFACE_MESH_FACTORY, "named_faces"))
        self.case.warnings += self.geometry.warnings
        if options.crisp_edges and not crisp and any(solid["kind"] == "mesh" for solid in design.solids.values()):
            self.case.warnings.append("this checkout has no crisp_edges, so the sharp edges of meshes are rounded off. The "
                                      "develop branch has it.")
        self.regions = build_regions(design, self.geometry)
        name_faces(self.geometry)
        self.table = phase_table(self.geometry, design.csg)
        if SOLID not in self.table:
            raise CaseError("the csg tree leaves no material")
        self.material_name, self.material = self._material(material)
        self.case.phases = {VOID: "void", SOLID: self.material_name}
        self.used: set[str] = set()
        self.criteria: list[str] = []
        self.bulk = _bulk_sets(SOLID)

    def _material(self, override: str | None) -> tuple[str, Material]:
        names = {override} if override else {
            solid["material"] for key, solid in self.design.solids.items()
            if key in self.geometry.halves and solid.get("material")}
        if len(names) != 1:
            raise CaseError("the solids name no material" if not names else
                            f"one material per case is supported, not {', '.join(sorted(names))}")
        name = names.pop()
        return name, get_material(name, self.design.units, self.design.data.get("materials"))

    # Everything around the physics

    def take(self, *kinds: str) -> list[Region]:
        """Regions of the given kinds. Regions no template step takes are reported by :meth:`finish`."""
        found = [region for region in self.regions if region.kind in kinds]
        self.used |= {region.id for region in found}
        return found

    def finish(self) -> Case:
        for region in self.regions:
            if region.id not in self.used:
                self.case.warnings.append(f"region {region.id!r}: kind {region.kind!r} has no effect in "
                                          f"{self.case.template}")
                continue
            if region.kind == "keep":
                continue
            entry = {"id": region.id, "kind": region.kind, "mesh_set_names": list(region.sets),
                     "position_mask": region.mask is not None}
            if region.kind in LOAD_TYPES:
                entry["load_type"] = LOAD_TYPES[region.kind]
            if f"IQIArea_{region.key}" in self.criteria:
                entry["area_criterion"] = f"IQIArea_{region.key}"
            if region.area is not None:
                entry["expected_area"] = region.area
                # Another solid may cut into the face, so only a single one is sure to keep all of it.
                if not region.exact or not isinstance(self.design.csg, str):
                    effect = ("The total force stays the same." if region.kind == "force" else
                              "Compare its area_criterion in the log with expected_area.")
                    self.case.warnings.append(f"region {region.id!r} selects mesh faces, which the cut only approximates. "
                                              + effect)
            self.case.regions.append(entry)
        codes = [region.code for region in self.regions if region.id in self.used and region.code]
        if any("Distance_To_Triangle" in code for code in codes) or any(_DEPTH_CODE in code for code in self.case.functions):
            codes.insert(0, TRIANGLE_CODE)
        self.case.functions = [NONZERO, *codes, *self.case.functions]
        self.case.find("GEN")[0].parameters["IQI_types"] = Vec("std::string", tuple(self.criteria))
        self.case.criteria = self.criteria
        return self.case

    def grid(self, *orders: int) -> None:
        """The background grid with one B-spline mesh per order."""
        domain, order = self.design.domain, max(orders)
        self.case.add("HMR", number_of_elements_per_dimension=Vec("uint", domain.elements),
                      domain_dimensions=Vec("real", domain.size), domain_offset=Vec("real", domain.origin),
                      refinement_buffer=order, staircase_buffer=order,
                      pattern_initial_refinement=Vec("uint", (domain.initial_refinement,)))
        self.case.add("HMR", "LAGRANGE_MESHES", order=order)
        for spline_order in orders:
            self.case.add("HMR", "BSPLINE_MESHES", orders=Vec("uint", (spline_order,)))

    def cut(self, spline_meshes: int = 1) -> bool:
        """Write XTK and GEN. Returns whether anything is cut, so whether ghost stabilization is needed."""
        ghost = bool(self.geometry.level_sets)
        self.case.add("XTK", decompose=True, decomposition_type="conformal", ghost_stab=ghost,
                      enrich_mesh_indices=",".join(map(str, range(spline_meshes))), high_to_low_dbl_side_sets=True)
        if not ghost:
            # XTK needs at least one geometry. This plane is far outside, so it cuts nothing.
            domain = self.design.domain
            far = tuple(high + 100.0 * max(domain.size) if axis == 0 else high for axis, high in enumerate(domain.upper))
            normal = tuple(1.0 if axis == 0 else 0.0 for axis in range(self.dimension))
            self.geometry.level_sets.append(plane_level_set("far_away", far, normal))
            self.table = [SOLID, VOID]
        self.case.add("GEN", phase_table=";".join(map(str, self.table)))
        add_geometries(self.case, self.geometry, self.design.domain.interface_refinement)
        return ghost

    def constant(self, name: str, *values: float) -> str:
        """A constant property, which needs no function. Moris reads rows separated by semicolons."""
        self.case.add("FEM", "PROPERTIES", property_name=name, function_parameters=";".join(map(repr, map(float, values))))
        return name

    def boundary_property(self, region: Region, suffix: str, *values: float) -> str:
        """A property that holds ``values`` inside the region and zero elsewhere on its side sets."""
        name = f"Prop{suffix}_{region.key}"
        if region.mask is None:
            return self.constant(name, *values)
        function = f"Func_{suffix}_{region.key}"
        self.case.functions.append(_property_function(function, f"""
    aPropMatrix = ( {region.mask}( aFIManager ) ? 1.0 : 0.0 ) * aParameters( 0 );"""))
        self.case.add("FEM", "PROPERTIES", property_name=name, value_function=function,
                      function_parameters=";".join(map(repr, map(float, values))))
        return name

    def select_property(self, region: Region, components: tuple[bool, ...]) -> str | None:
        """The matrix that switches a Nitsche condition on, or None when it always applies to every component."""
        if region.mask is None and all(components):
            return None
        name, size = f"PropSelect_{region.key}", len(components)
        inside = f"{region.mask}( aFIManager )" if region.mask else "true"
        lines = "\n".join(f"        aPropMatrix( {i}, {i} ) = 1.0;" for i, on in enumerate(components) if on)
        self.case.functions.append(_property_function(f"Func_Select_{region.key}", f"""
    aPropMatrix.set_size( {size}, {size}, 0.0 );

    if ( {inside} )
    {{
{lines}
    }}"""))
        if region.mask is None:
            self.case.built_in[f"Func_Select_{region.key}"] = ("Func_Diagonal", ";".join("1.0" if on else "0.0" for on in components))
        self.case.add("FEM", "PROPERTIES", property_name=name, value_function=f"Func_Select_{region.key}")
        return name

    def iwg(self, name: str, kind: str, dofs: str, sets: str, **parameters: object) -> None:
        self.case.add("FEM", "IWG", IWG_name=name, IWG_type=Enum("fem::IWG_Type", kind), dof_residual=dofs,
                      leader_dof_dependencies=dofs, **parameters, mesh_set_names=sets)

    def iqi(self, name: str, kind: str, sets: str, **parameters: object) -> str:
        self.case.add("FEM", "IQI", IQI_name=name, IQI_type=Enum("fem::IQI_Type", kind), **parameters,
                      mesh_set_names=sets)
        return name

    def areas(self, dofs: str, all_masked: bool = True) -> None:
        """Measure the surface under every total force, which Moris needs to spread it. ``all_masked`` adds the surface that
        each masked region really covers, so a load that misses its face shows up."""
        for region in self.regions:
            if region.id in self.used and (region.kind == "force" or (all_masked and region.mask is not None)):
                one = self.boundary_property(region, "Area", 1.0)
                self.criteria.append(self.iqi(f"IQIArea_{region.key}", "VOLUME", ",".join(region.sets),
                                              leader_dof_dependencies=dofs, leader_properties=f"{one},Density"))

    def ghost(self, dofs: str, stiffness: str) -> None:
        self.case.add("FEM", "STABILIZATION", stabilization_name="SPGhost", function_parameters="0.01",
                      stabilization_type=Enum("fem::Stabilization_Type", "GHOST_DISPL"),
                      leader_properties=f"{stiffness},Material")
        self.iwg("IWGGhost", "GHOST_NORMAL_FIELD", dofs, f"ghost_p{SOLID}", follower_dof_dependencies=dofs,
                 stabilization_parameters="SPGhost,GhostSP")

    def nitsche(self, stiffness: str) -> None:
        self.case.add("FEM", "STABILIZATION", stabilization_name="SPNitsche", function_parameters="100.0",
                      stabilization_type=Enum("fem::Stabilization_Type", "DIRICHLET_NITSCHE"),
                      leader_properties=f"{stiffness},Material")

    def solve(self, dofs: str, gradients: bool = False) -> None:
        """One linear solve: a direct solver inside a single Newton step. The solve for the gradients of a linear problem can use
        the same factorized matrix."""
        reuse = "NLA_reuse_jacobian_for_adjoint"
        gradients = gradients and _has_parameter(self.schema, "create_nonlinear_algorithm_parameter_list", reuse)
        self.case.functions.append(OUTPUT_CRITERION)
        add = self.case.add
        add("SOL", "LINEAR_ALGORITHMS", type=Enum("sol::SolverType", "AMESOS_IMPL"),
            Solver_Type=self.options.linear_solver)
        add("SOL", "LINEAR_SOLVERS")
        add("SOL", "NONLINEAR_ALGORITHMS", NLA_combined_res_jac_assembly=True, NLA_rel_res_norm_drop=1.0, NLA_max_iter=1,
            **({reuse: True} if gradients else {}))
        add("SOL", "NONLINEAR_SOLVERS", NLA_DofTypes=dofs)
        add("SOL", "TIME_SOLVER_ALGORITHMS")
        add("SOL", "TIME_SOLVERS", TSA_DofTypes=dofs, TSA_Output_Indices="0", TSA_Output_Criteria="Output_Criterion")
        add("SOL", "PRECONDITIONERS", type=Enum("sol::PreconditionerType", "NONE"))

    def output(self, sets: str, output_fields: list[tuple[str, str, str]], **parameters: object) -> None:
        """Write the result file. ``output_fields`` holds (name in the file, field type, IQI name)."""
        file = f"{self.case.name}.exo"
        self.case.add("VIS", File_Name=Pair("./", file), Mesh_Type=Enum("vis::VIS_Mesh_Type", "STANDARD"),
                      Set_Names=sets, Field_Names=",".join(f[0] for f in output_fields),
                      Field_Type=",".join(f[1] for f in output_fields),
                      IQI_Names=",".join(f[2] for f in output_fields), Save_Frequency=1, **parameters)
        entry = {"kind": "exodus", "path": file, "fields": [f[0] for f in output_fields]}
        if self.case.template in ("compliance_minimization", DIMENSIONS):
            # An optimization writes one file per design, numbered from 1.
            entry.update(path=f"{file}.e-s.0001", pattern=f"{file}.e-s.*")
        self.case.outputs.append(entry)


# ----------------------------------------------------------------------------------------------------------------
# Elasticity, shared by the analysis and the optimization


def _displacements(dimension: int) -> str:
    return ",".join(("UX", "UY", "UZ")[:dimension])


def _bulk_sets(phase: int) -> str:
    return f"HMR_dummy_n_p{phase},HMR_dummy_c_p{phase}"


def _numbers(region: Region, size: int) -> tuple[float, ...]:
    """The region's value as ``size`` numbers. A longer value is cut, so a 3D load fits a 2D design."""
    value = region.value if isinstance(region.value, (list, tuple)) else [region.value]
    if len(value) < size or any(isinstance(v, bool) or not isinstance(v, (int, float)) for v in value[:size]):
        raise CaseError(f"region {region.id!r}: a {region.kind} needs a value of {size} number{'s' if size > 1 else ''}")
    return tuple(float(v) for v in value[:size])


def _elastic_model(build: _Builder, bedding: float | None) -> str:
    """Properties, material law, supports and loads. Returns the dofs."""
    require(build.material, build.material_name, "youngs_modulus", "poisson_ratio")
    dofs, dimension = _displacements(build.dimension), build.dimension
    supports, loads = build.take("fixed"), build.take("force", "traction", "pressure")
    if not supports:
        raise CaseError("elasticity needs at least one region of kind fixed")

    build.constant("PropYoungs", build.material.youngs_modulus)
    build.constant("PropPoisson", build.material.poisson_ratio)
    law = {} if dimension == 3 else {"model_type": Enum("fem::Model_Type", build.options.plane.upper())}
    build.case.add("FEM", "CONSTITUTIVE_MODELS", constitutive_name="CMElastic", dof_dependencies=Pair(dofs, "Displacement"),
                   constitutive_type=Enum("fem::Constitutive_Type", "STRUC_LIN_ISO"),
                   properties="PropYoungs,YoungsModulus;PropPoisson,PoissonRatio", **law)
    extra = {}
    if bedding is not None:
        extra["leader_properties"] = f"{build.constant('PropBedding', bedding)},Bedding"
    build.iwg("IWGBulk", "STRUC_LINEAR_BULK", dofs, build.bulk, leader_constitutive_models="CMElastic,ElastLinIso", **extra)

    build.nitsche("PropYoungs")
    for region in supports:
        values, components = _prescribed(region, dimension)
        used = f"{build.constant(f'PropFixed_{region.key}', *values)},Dirichlet"
        select = build.select_property(region, components)
        if select:
            used += f";{select},Select"
        build.iwg(f"IWGFixed_{region.key}", "STRUC_LINEAR_DIRICHLET_UNSYMMETRIC_NITSCHE", dofs, ",".join(region.sets),
                  leader_properties=used, leader_constitutive_models="CMElastic,ElastLinIso",
                  stabilization_parameters="SPNitsche,DirichletNitsche")
    if any(region.kind == "force" for region in loads) \
            and not _has_parameter(build.schema, "create_IWG_parameter_list", "load_area_IQI"):
        raise CaseError("this checkout cannot hold a total force. Use a region of kind traction, a force per area.")
    for region in loads:
        total = {"load_area_IQI": f"IQIArea_{region.key}"} if region.kind == "force" else {}
        if region.kind == "pressure":
            # Moris adds N * normal * p to the load, so a positive value pulls. A pressure pushes.
            used = f"{build.boundary_property(region, 'Pressure', -_numbers(region, 1)[0])},Pressure"
        else:
            used = f"{build.boundary_property(region, 'Traction', *_numbers(region, dimension))},Traction"
        build.iwg(f"IWGLoad_{region.key}", "STRUC_LINEAR_NEUMANN", dofs, ",".join(region.sets), leader_properties=used,
                  **total)
    if not loads and not any(any(_prescribed(region, dimension)[0]) for region in supports):
        build.case.warnings.append("there is no load and no prescribed movement, so the result is zero")
    return dofs


def _prescribed(region: Region, dimension: int) -> tuple[tuple[float, ...], tuple[bool, ...]]:
    """Prescribed displacement and which components it holds. A null component is free."""
    if region.value is None:
        return (0.0,) * dimension, (True,) * dimension
    value = region.value if isinstance(region.value, (list, tuple)) else [region.value] * dimension
    if len(value) < dimension or all(v is None for v in value[:dimension]):
        raise CaseError(f"region {region.id!r}: a fixed value needs {dimension} entries, with null for a free direction")
    return tuple(float(v or 0.0) for v in value[:dimension]), tuple(v is not None for v in value[:dimension])


def _displacement_fields(build: _Builder, dofs: str, sets: str) -> list[tuple[str, str, str]]:
    found = []
    for index, dof in enumerate(dofs.split(",")):
        name = build.iqi(f"IQI{dof}", "DOF", sets, dof_quantity=dofs, leader_dof_dependencies=dofs,
                         vectorial_field_index=index)
        found.append((dof, "NODAL", name))
    return found


def _strain_energy(build: _Builder, dofs: str, **extra: object) -> str:
    return build.iqi("IQIStrainEnergy", "STRAIN_ENERGY", build.bulk, leader_dof_dependencies=dofs,
                     leader_constitutive_models="CMElastic,Elast", **extra)


def _volume(build: _Builder, name: str, sets: str, dofs: str) -> str:
    """The measure of the sets: volume for cells, area for sides."""
    return build.iqi(name, "VOLUME", sets, leader_dof_dependencies=dofs, leader_properties="PropUnit,Density")


def _linear_elasticity(build: _Builder) -> Case:
    build.grid(build.options.order or 2)
    ghost = build.cut()
    dofs = _elastic_model(build, None)
    if ghost:
        build.ghost(dofs, "PropYoungs")
    build.constant("PropUnit", 1.0)
    output = _displacement_fields(build, dofs, build.bulk)
    stress = build.iqi("IQIVonMises", "VON_MISES_STRESS", build.bulk, leader_dof_dependencies=dofs,
                       leader_constitutive_models="CMElastic,ElastLinIso")
    output += [("VON_MISES", "ELEMENTAL_AVG", stress), ("STRAIN_ENERGY", "GLOBAL", _strain_energy(build, dofs)),
               ("VOLUME", "GLOBAL", _volume(build, "IQIVolume", build.bulk, dofs))]
    build.criteria += ["IQIStrainEnergy", "IQIVolume"]
    build.areas(dofs)
    build.case.add("FEM", "COMPUTATION")
    build.solve(dofs)
    build.case.add("MSI")
    build.output(build.bulk, output)
    return build.finish()


# ----------------------------------------------------------------------------------------------------------------
# Heat conduction


def _heat_conduction(build: _Builder) -> Case:
    require(build.material, build.material_name, "conductivity")
    build.grid(build.options.order or 2)
    ghost = build.cut()
    temperatures, fluxes, convections = build.take("temperature"), build.take("heat_flux"), build.take("convection")
    if not temperatures and not convections:
        raise CaseError("steady heat conduction needs a region of kind temperature or convection to fix the level")

    build.constant("PropConductivity", build.material.conductivity)
    build.case.add("FEM", "CONSTITUTIVE_MODELS", constitutive_name="CMDiffusion",
                   constitutive_type=Enum("fem::Constitutive_Type", "DIFF_LIN_ISO"),
                   dof_dependencies=Pair("TEMP", "Temperature"), properties="PropConductivity,Conductivity")
    build.iwg("IWGBulk", "SPATIALDIFF_BULK", "TEMP", build.bulk, leader_constitutive_models="CMDiffusion,Diffusion")
    if temperatures:
        build.nitsche("PropConductivity")
    for region in temperatures:
        used = f"{build.constant(f'PropTemperature_{region.key}', *_numbers(region, 1))},Dirichlet"
        select = build.select_property(region, (True,))
        if select:
            used += f";{select},Select"
        build.iwg(f"IWGTemperature_{region.key}", "SPATIALDIFF_DIRICHLET_UNSYMMETRIC_NITSCHE", "TEMP", ",".join(region.sets),
                  leader_properties=used, leader_constitutive_models="CMDiffusion,Diffusion",
                  stabilization_parameters="SPNitsche,DirichletNitsche")
    for region in fluxes:
        used = f"{build.boundary_property(region, 'Flux', *_numbers(region, 1))},Neumann"
        build.iwg(f"IWGFlux_{region.key}", "SPATIALDIFF_NEUMANN", "TEMP", ",".join(region.sets), leader_properties=used)
    for region in convections:
        coefficient, ambient = _convection(region)
        used = (f"{build.boundary_property(region, 'Convection', coefficient)},HeatTransferCoefficient;"
                f"{build.constant(f'PropAmbient_{region.key}', ambient)},AmbientTemperature")
        build.iwg(f"IWGConvection_{region.key}", "SPATIALDIFF_CONVECTION", "TEMP", ",".join(region.sets), leader_properties=used)
    if ghost:
        build.ghost("TEMP", "PropConductivity")
    build.constant("PropUnit", 1.0)
    temperature = build.iqi("IQITemperature", "DOF", build.bulk, dof_quantity="TEMP", leader_dof_dependencies="TEMP",
                            vectorial_field_index=0)
    volume = _volume(build, "IQIVolume", build.bulk, "TEMP")
    build.criteria.append("IQIVolume")
    build.areas("TEMP")
    build.case.add("FEM", "COMPUTATION")
    build.solve("TEMP")
    build.case.add("MSI")
    build.output(build.bulk, [("TEMP", "NODAL", temperature), ("VOLUME", "GLOBAL", volume)])
    return build.finish()


def _convection(region: Region) -> tuple[float, float]:
    value = region.value
    if not isinstance(value, Mapping) or not {"coefficient", "ambient"} <= set(value):
        raise CaseError(f"region {region.id!r}: convection needs a value {{\"coefficient\": h, \"ambient\": T}}")
    if value["coefficient"] <= 0:
        raise CaseError(f"region {region.id!r}: the convection coefficient must be positive")
    return float(value["coefficient"]), float(value["ambient"])


# ----------------------------------------------------------------------------------------------------------------
# Compliance minimization


def _compliance_minimization(build: _Builder) -> Case:
    """Level-set topology optimization inside the design's own shape.

    The last geometry is a B-spline level set that starts as the shape itself or as a grid of holes; its coefficients are the
    design variables. Where it is negative the material is removed. Pads of material around every support and load
    are never removed, so the load cannot lose its path, except where a region says ``"keep": false``, such as a mirror plane.
    A region of kind ``keep`` carries no load. The material within its ``value``, a length, stays, for example around a bolt hole.
    """
    # Mesh 0 carries the design, mesh 1 the displacements.
    build.grid(_design_order(build), build.options.order or 1)
    protected = [region for region in build.regions if region.kind in ("fixed", "force", "traction", "pressure")
                 and region.data.get("keep", True)] + build.take("keep")
    _add_design_level_sets(build, protected)
    build.cut(spline_meshes=2)
    build.case.phases[REMOVED] = "removed material"

    dofs = _elastic_model(build, 1e-8 * build.material.youngs_modulus / max(build.design.domain.size) ** 2)
    build.ghost(dofs, "PropYoungs")
    build.constant("PropUnit", 1.0)
    output = _displacement_fields(build, dofs, build.bulk)
    # With the energy of the springs, a load that has lost its supports has a very large energy. Without, it has almost none, and
    # the optimizer takes a broken part for the stiffest one.
    output += [("STRAIN_ENERGY", "GLOBAL", _strain_energy(build, dofs, leader_properties="PropBedding,Bedding")),
               ("VOLUME", "GLOBAL", _volume(build, "IQIVolume", build.bulk, dofs))]
    # No dofs here: they would join the system without any stiffness and make it singular.
    build.iqi("IQIVolumeRemoved", "VOLUME", _bulk_sets(REMOVED), leader_properties="PropUnit,Density")
    # The order that the objective and constraint functions below read them in.
    build.criteria += ["IQIStrainEnergy", "IQIVolume", "IQIVolumeRemoved", "IQIPerimeter"]
    _volume(build, "IQIPerimeter", f"iside_b0_{SOLID}_b1_{REMOVED}", dofs)
    if _stress_weight(build):
        # The size of the reference does not matter, because the stress is scaled by its value in the first design.
        build.constant("PropStressReference", 1e-3 * build.material.youngs_modulus)
        build.constant("PropStressExponent", _STRESS_EXPONENT)
        build.criteria.append(build.iqi("IQIStress", "MAX_VON_MISES_STRESS", build.bulk, leader_dof_dependencies=dofs,
                                        leader_constitutive_models="CMElastic,ElastLinIso",
                                        leader_properties="PropStressReference,ReferenceValue;PropStressExponent,Exponent"))
    # The gradients of a total force need the loaded areas. They come after the criteria of the objective.
    build.areas(dofs, all_masked=False)
    build.case.add("FEM", "COMPUTATION", is_analytical_sensitivity=True)
    build.solve(dofs, gradients=True)
    build.case.add("MSI", **{dof: 1 for dof in dofs.split(",")})
    build.output(build.bulk, output, Time_Offset=10.0)
    _optimizer(build)
    return build.finish()


def _design_order(build: _Builder) -> int:
    return build.options.design_order or (2 if build.dimension == 2 else 1)


def _filter_radius(build: _Builder) -> float:
    """The smoothing radius in cells. A radius close to the width of a member dissolves it, so coarse grids get less."""
    if build.options.filter_radius is not None:
        return build.options.filter_radius
    if build.dimension == 2:
        return min(max(min(build.design.domain.elements) / 10.0, 1.5), 4.0)
    return 5.0 if _starts_as_shape(build) else 2.0


def _add_design_level_sets(build: _Builder, protected: list[Region]) -> None:
    """Add the pads and the hole pattern as the last two geometries, and extend the phase table."""
    design, geometry = build.design, build.geometry
    domain, cell = design.domain, design.domain.cell
    thickness = build.options.keep_thickness
    thickness = 2.0 * max(cell) if thickness is None else float(thickness)
    if thickness <= 0:
        raise CaseError("keep_thickness must be positive")
    distances = [region for region in protected if region.distance]
    if len(distances) < len(protected):
        raise CaseError("compliance minimization needs a selector on every load and support, not only mesh_set_names")
    if not distances:
        raise CaseError("compliance minimization needs a support and a load")
    # A region of kind "keep" has a thickness of its own.
    thick = {region.id: _numbers(region, 1)[0] if region.kind == "keep" else thickness for region in distances}
    terms = ", ".join(f"Distance_{region.key}( aCoordinates ) - {thick[region.id]!r}" for region in distances)
    pads = LevelSet("pads", "USER_DEFINED", {"field_function_name": "Field_Pads"},
                    lambda x: min(region.distance(x) - thick[region.id] for region in distances), f"""real
Field_Pads(
        const Matrix< DDRMat >& aCoordinates,
        const Vector< real >&   aGeometryParameters )
{{
    return Nonzero( std::min( {{ {terms} }} ) );
}}""")
    # Bits in order: shape, pads, holes. A hole removes material only outside the pads.
    build.table = [REMOVED if phase == SOLID and beyond_pad and not kept else phase
                   for phase in build.table for beyond_pad in (0, 1) for kept in (0, 1)]
    geometry.level_sets.append(pads)

    limit = _field_limit(build)
    parameters = {"field_function_name": "Field_Material", "discretization_mesh_index": 0,
                  "discretization_lower_bound": -limit,
                  "discretization_upper_bound": _HELD * limit if _starts_as_shape(build) else limit}
    smoothing = {}
    if max(_design_order(build), build.options.order or 1) > 1:
        # Cut along the curved boundary itself instead of a straight line between the corners of a cell.
        smoothing["use_cell_order_intersection"] = True
    if radius := _filter_radius(build):
        smoothing["adv_filter_radius"] = radius * max(cell)
    if build.schema:
        known = build.schema.names("create_level_set_geometry_parameter_list", "USER_DEFINED")
        missing = [name for name in smoothing if name not in known]
        if missing:
            build.case.warnings.append(f"this checkout has no {' and no '.join(missing)}, so the optimized boundary will "
                                       "look jagged. The develop branch has them.")
            smoothing = {name: value for name, value in smoothing.items() if name in known}
    parameters.update(smoothing)
    geometry.level_sets.append(LevelSet("material", "USER_DEFINED", parameters, None,
                                        (_shape_start if _starts_as_shape(build) else _hole_pattern)(build, limit)))


def _field_limit(build: _Builder) -> float:
    """How far below zero the design variables may go."""
    return (3.0 if build.dimension == 2 else 1.5) * min(build.design.domain.cell)


def _stress_weight(build: _Builder) -> float:
    if build.options.stress_weight is not None:
        return build.options.stress_weight
    return 1.0 if _starts_as_shape(build) else 0.0


def _starts_as_shape(build: _Builder) -> bool:
    """Whether the first design is the shape of the part. That needs the surface as triangles."""
    possible = build.dimension == 3 and all(build.design.solids[solid]["kind"] == "mesh" for solid in build.geometry.halves)
    if build.options.start == "shape" and not possible:
        raise CaseError("start \"shape\" needs a 3D part made of meshes")
    return possible and build.options.start != "holes"


# The upper bound of the design variables as a share of the lower one, with the start "shape". The variables in the pads have this
# value. It is small enough for the smoothed boundary to stay inside the pads where there is no material beside them.
_HELD = 0.5


def _shape_start(build: _Builder, limit: float) -> str:
    """The first design: the signed distance to the surface of the part, less the skin or a fifth of a cell.

    The boundary of the design starts just inside every face, so it can move from there. Where material is worth more, it moves
    back out to the CAD face, which then is the boundary again.
    """
    tables, terms = [], {}
    for solid in build.geometry.halves:
        mesh = build.geometry.crisp_meshes.get(solid) or read_mesh(build.design.folder / build.design.solids[solid]["file"])
        name = f"Surface_{identifier(solid)}"
        rows = ",\n".join("    { " + ", ".join(repr(float(v)) for corner in mesh.corners(i) for v in corner) + " }"
                          for i in range(len(mesh.triangles)))
        tables.append(f"const real {name}[][ 9 ] = {{\n{rows}\n}};")
        terms[solid] = f"Depth_In_Surface( aCoordinates, {name}, {len(mesh.triangles)} )"

    def depth(node: str | dict) -> str:
        if isinstance(node, str):
            return terms[node]
        first, *others = map(depth, node["args"])
        if node["op"] == "difference":
            others = [f"-{other}" for other in others]
        return f"std::{'max' if node['op'] == 'union' else 'min'}( {{ {', '.join([first, *others])} }} )"

    return "\n\n".join([_DEPTH_CODE, *tables, f"""real
Field_Material(
        const Matrix< DDRMat >& aCoordinates,
        const Vector< real >&   aGeometryParameters )
{{
    const real tDepth = {depth(build.design.csg)} - {max(0.2, build.options.skin) * min(build.design.domain.cell)!r};

    // In the pads, the design variables start at their upper bound. The objective holds them there, see tHeldValue. The others start
    // a little below it, and as far from zero outside the part as inside, so the smoothing leaves flat faces where they are.
    if ( Field_Pads( aCoordinates, aGeometryParameters ) < 0.0 )
    {{
        return {_HELD * limit!r};
    }}
    return Nonzero( std::min( std::max( tDepth, {-0.999 * _HELD * limit!r} ), {0.999 * _HELD * limit!r} ) );
}}"""])


def _hole_pattern(build: _Builder, limit: float) -> str:
    """The first design: columns of round holes along the longest axis.

    In 2D every second column is shifted by half a hole, which joins the ribs between the holes into diagonals. In 3D
    the holes are balls on a plain grid that almost touch; shifted ones left the surface rough.
    """
    domain, plane = build.design.domain, build.dimension == 2
    along = max(range(build.dimension), key=lambda axis: domain.size[axis])
    # Cells per column and per row. Holes must be wider than the filter, and the filter is smaller in 3D.
    column, row = (16, 20) if plane else (4, 4)
    counts = build.options.holes or tuple(max(2, round(n / column)) if axis == along else max(1, round(n / row))
                                          for axis, n in enumerate(domain.elements))
    if len(counts) != build.dimension or min(counts) < 1:
        raise CaseError(f"holes needs {build.dimension} positive counts")
    pitch = [size / count for size, count in zip(domain.size, counts)]
    if plane:
        radius = 0.3 * min(2.0 * step if axis == along else step for axis, step in enumerate(pitch))
    else:
        radius = 0.48 * min(pitch)
    rows = "\n".join(f"""        {{
            // Distance to the nearest of {count} rows. A shifted column has one more, centered on the edges.
            const real tStart = tShifted ? {low!r} : {low + step / 2!r};
            const real tLast  = tShifted ? {count}.0 : {count - 1}.0;
            const real tRow   = std::round( ( aCoordinates( {axis} ) - tStart ) / {step!r} );
            const real tGap   = aCoordinates( {axis} ) - tStart - {step!r} * std::min( std::max( tRow, 0.0 ), tLast );
            tSum += tGap * tGap;
        }}""" for axis, (count, step, low) in enumerate(zip(counts, pitch, domain.origin)) if axis != along)
    # The field stays within the bounds of the design variables, so the first design is a valid one.
    return f"""real
Field_Material(
        const Matrix< DDRMat >& aCoordinates,
        const Vector< real >&   aGeometryParameters )
{{
    real tNearest = 1.0e300;
    for ( uint iColumn = 0; iColumn < {counts[along]}; iColumn++ )
    {{
        const bool tShifted = {'iColumn % 2 == 1' if plane else 'false'};
        const real tCenter  = {domain.origin[along] + pitch[along] / 2!r} + {pitch[along]!r} * iColumn;
        const real tAlong   = aCoordinates( {along} ) - tCenter;
        real       tSum     = tAlong * tAlong;
{rows}
        tNearest = std::min( tNearest, tSum );
    }}

    return Nonzero( std::min( std::max( std::sqrt( tNearest ) - {radius!r}, {-limit!r} ), {limit!r} ) );
}}"""


def _optimizer(build: _Builder) -> None:
    options, shape = build.options, _starts_as_shape(build)
    mma: dict[str, object] = {}
    if shape:
        # Step limits of their own for the design variables damp the oscillation, and the run ends when the design has settled.
        # The energy is counted against that of the first design, which is soft, so the objective hides part of its change.
        mma = {"move_adapt": True, "move_adapt_gate": False, "settled_window": 10, "settled_objective_change": 1.0e-3}
        if build.schema and not all(_has_parameter(build.schema, "create_mma_parameter_list", name) for name in mma):
            mma = {}
    _algorithm(build, options.step_size or (0.05 if build.dimension == 2 else 0.03),
               options.max_iterations or (60 if build.dimension == 2 else 200 if shape else 50), **mma)
    penalty, cut = options.perimeter_penalty, options.volume_step
    if penalty is None:
        penalty = 0.0 if build.dimension == 2 else 0.5 if shape else 0.05
    if cut is None:
        cut = 0.01 if shape else 0.0
    build.case.functions.append(_OBJECTIVE.replace("@PENALTY@", repr(penalty)).replace("@KEPT@", repr(1.0 - cut if cut else 0.0))
                                .replace("@FRACTION@", repr(options.volume_fraction))
                                .replace("@HELD@", repr(_HELD * _field_limit(build) if shape else 0.0))
                                .replace("@SKIN@", repr(options.skin * min(build.design.domain.cell)))
                                .replace("@STRESS@", repr(_stress_weight(build))).replace("@EXPONENT@", repr(_STRESS_EXPONENT)))


def _algorithm(build: _Builder, step_size: float, max_iterations: int, epsilon: float = 1e-6, **mma: object) -> None:
    """The optimizer. ``mma`` holds more parameters of the built-in MMA, ``epsilon`` is the step of a gradient check."""
    options, case = build.options, build.case
    case.add("OPT", is_optimization_problem=True, problem="user_defined", library=f"./{case.name}.so")
    algorithm = options.algorithm
    if algorithm == "auto":
        has_mma = build.schema is not None and "MMA" in build.schema.enum_values("Optimization_Algorithm_Type")
        algorithm = "mma" if has_mma else "gcmma"
    if algorithm == "gcmma":
        case.warnings.append("this checkout has no built-in MMA, so the case uses GCMMA, a private library that public "
                             "builds lack. The develop branch has MMA.")
    if algorithm != "sweep":
        case.add("OPT", "ALGORITHMS", type=Enum("opt::Optimization_Algorithm_Type", algorithm.upper()),
                 max_its=max_iterations, step_size=step_size, penalty=100.0, **(mma if algorithm == "mma" else {}))
    else:
        case.add("OPT", "ALGORITHMS", type=Enum("opt::Optimization_Algorithm_Type", "SWEEP"),
                 num_evaluations_per_adv="1", include_bounds=False, finite_difference_type="all",
                 finite_difference_epsilons=repr(epsilon), hdf5_path=f"{case.name}_sweep.hdf5")
        case.outputs.append({"kind": "hdf5", "path": f"{case.name}_sweep.hdf5"})


# ----------------------------------------------------------------------------------------------------------------
# Dimension optimization


def _dimension_optimization(build: _Builder) -> Case:
    """The stiffest part for a given volume, by changing the dimensions that the design marks as design variables.

    Every solid with such a dimension becomes one Moris shape. The dimensions stay numbers of the CAD model, so the
    result is the same model with other values.
    """
    variables, used = build.design.variables, used_variables(build.geometry)
    if not variables:
        raise CaseError("mark at least one parameter with \"design_variable\": true, a min and a max")
    unused = sorted(set(variables) - {variable.name for variable in used})
    if unused:
        raise CaseError(f"design variable {unused[0]!r} does not change any solid of the csg tree. Only dimensions of solids "
                        "can be design variables.")
    fixed = [variable.name for variable in used if variable.low == variable.high]
    if fixed:
        raise CaseError(f"design variable {fixed[0]!r}: min and max are equal")
    build.case.design_variables = [{"name": variable.name, "value": float(variable), "min": variable.low,
                                    "max": variable.high} for variable in used]

    build.grid(build.options.order or 1)
    build.cut()
    dofs = _elastic_model(build, None)
    for region in build.regions:
        if region.mask is not None and region.id in build.used:
            build.case.warnings.append(f"region {region.id!r} keeps its place while the dimensions change, so check that its "
                                       "surface stays there")
    build.ghost(dofs, "PropYoungs")
    build.constant("PropUnit", 1.0)
    output = _displacement_fields(build, dofs, build.bulk)
    output += [("STRAIN_ENERGY", "GLOBAL", _strain_energy(build, dofs)),
               ("VOLUME", "GLOBAL", _volume(build, "IQIVolume", build.bulk, dofs))]
    # The order that the objective and constraint functions below read them in.
    build.criteria += ["IQIStrainEnergy", "IQIVolume"]
    build.areas(dofs, all_masked=False)
    build.case.add("FEM", "COMPUTATION", is_analytical_sensitivity=True)
    build.solve(dofs)
    build.case.add("MSI")
    build.output(build.bulk, output, Time_Offset=10.0)
    adapt = {"move_adapt": True, "move_adapt_gate": False}
    if build.schema and not all(_has_parameter(build.schema, "create_mma_parameter_list", name) for name in adapt):
        adapt = {}
    _algorithm(build, build.options.step_size or 0.08, build.options.max_iterations or 40,
               1e-5 * min(variable.high - variable.low for variable in used), **adapt)
    limit = repr(float(build.options.volume_limit)) if build.options.volume_limit else "initial( IQIVolume )"
    build.case.formulas = {"objective": "IQIStrainEnergy / initial( IQIStrainEnergy )",
                           "constraints": f"IQIVolume / {limit} <= 1.0"}
    build.case.functions.append(_STIFFNESS_FOR_VOLUME.replace("@LIMIT@", repr(float(build.options.volume_limit or 0.0))))
    return build.finish()


DIMENSIONS = "dimension_optimization"

TEMPLATES: dict[str, Callable[[_Builder], Case]] = {
    "linear_elasticity": _linear_elasticity,
    "heat_conduction": _heat_conduction,
    "compliance_minimization": _compliance_minimization,
    DIMENSIONS: _dimension_optimization,
}

DESCRIPTIONS = {
    "linear_elasticity": "Static stress analysis. Regions: fixed, force, traction, pressure.",
    "heat_conduction": "Steady temperature. Regions: temperature, heat_flux, convection.",
    "compliance_minimization": "Stiffest shape for a given volume, inside the design. Regions: fixed, force, traction, pressure.",
    DIMENSIONS: "Stiffest values of the dimensions marked as design variables, for a given volume. Regions: fixed, force, "
                "traction, pressure.",
}

# ----------------------------------------------------------------------------------------------------------------
# C++ functions

NONZERO = """// Moris cannot place an interface exactly on a node, so a field value is never zero.
real
Nonzero( real aValue )
{
    return std::abs( aValue ) < 1.0e-8 ? 1.0e-8 : aValue;
}"""

OUTPUT_CRITERION = """bool
Output_Criterion( tsa::Time_Solver* aTimeSolver )
{
    return true;
}"""


def _property_function(name: str, body: str) -> str:
    return f"""void
{name}(
        Matrix< DDRMat >&                  aPropMatrix,
        Vector< Matrix< DDRMat > >&        aParameters,
        fem::Field_Interpolator_Manager*   aFIManager )
{{{body}
}}"""


_DEPTH_CODE = """// How deep a point is inside a closed surface, negative outside. The sum of the solid angles that the triangles take up is
// 4 pi for a point inside and 0 for one outside.
real
Depth_In_Surface( const Matrix< DDRMat >& x, const real ( *aSurface )[ 9 ], uint aNumTriangles )
{
    real tDistance = MORIS_REAL_MAX;
    real tAngle    = 0.0;
    for ( uint iTriangle = 0; iTriangle < aNumTriangles; ++iTriangle )
    {
        const real( &tTriangle )[ 9 ] = aSurface[ iTriangle ];
        tDistance                     = std::min( tDistance, Distance_To_Triangle( x, tTriangle ) );

        real r[ 3 ][ 3 ];
        real l[ 3 ];
        for ( uint i = 0; i < 3; ++i )
        {
            for ( uint j = 0; j < 3; ++j )
            {
                r[ i ][ j ] = tTriangle[ 3 * i + j ] - x( j );
            }
            l[ i ] = std::sqrt( r[ i ][ 0 ] * r[ i ][ 0 ] + r[ i ][ 1 ] * r[ i ][ 1 ] + r[ i ][ 2 ] * r[ i ][ 2 ] );
        }
        const auto dot = [ &r ]( uint a, uint b ) { return r[ a ][ 0 ] * r[ b ][ 0 ] + r[ a ][ 1 ] * r[ b ][ 1 ] + r[ a ][ 2 ] * r[ b ][ 2 ]; };
        const real tVolume = r[ 0 ][ 0 ] * ( r[ 1 ][ 1 ] * r[ 2 ][ 2 ] - r[ 1 ][ 2 ] * r[ 2 ][ 1 ] )
                           - r[ 0 ][ 1 ] * ( r[ 1 ][ 0 ] * r[ 2 ][ 2 ] - r[ 1 ][ 2 ] * r[ 2 ][ 0 ] )
                           + r[ 0 ][ 2 ] * ( r[ 1 ][ 0 ] * r[ 2 ][ 1 ] - r[ 1 ][ 1 ] * r[ 2 ][ 0 ] );
        tAngle += 2.0 * std::atan2( tVolume, l[ 0 ] * l[ 1 ] * l[ 2 ] + dot( 0, 1 ) * l[ 2 ] + dot( 1, 2 ) * l[ 0 ] + dot( 2, 0 ) * l[ 1 ] );
    }

    return std::abs( tAngle ) > 6.283185307179586 ? tDistance : -tDistance;
}"""

# Larger values follow the peak more closely, and make the optimization harder.
_STRESS_EXPONENT = 8.0

_OBJECTIVE = """// Criteria: strain energy, material volume, removed volume, length or area of the free interface, and, if it has a weight, the
// integral of the stress to the power tStressExponent.
// All parts of the objective are scaled by their value in the first design.
real tEnergyScale    = 0.0;
real tPerimeterScale = 0.0;
real tStressScale    = 0.0;

const real tPerimeterPenalty = @PENALTY@;
const real tVolumeFraction   = @FRACTION@;
const real tVolumeKept       = @KEPT@;    // the share that has to stay in one iteration
const real tSkin             = @SKIN@;    // the part to be made is thicker than the solved design by this much, at every free face
const real tStressWeight     = @STRESS@;
const real tHeldValue        = @HELD@;    // the design variables that start at this value stay there, unless it is 0
const real tStressExponent   = @EXPONENT@;

// The slope of the objective for the design variables in the pads. The pads are material whatever these variables do, but low values
// cut a notch beside a pad, which saves a little volume and leaves a very thin joint.
Vector< real > tHeldSlope;

real
Held( const Vector< real >& aADVs )
{
    if ( tHeldSlope.size() != aADVs.size() )
    {
        tHeldSlope.resize( aADVs.size(), 0.0 );
        for ( uint i = 0; i < aADVs.size(); ++i )
        {
            tHeldSlope( i ) = tHeldValue > 0.0 && std::abs( aADVs( i ) / tHeldValue - 1.0 ) < 1e-9 ? -0.1 / tHeldValue : 0.0;
        }
    }

    real tSum = 0.0;
    for ( uint i = 0; i < aADVs.size(); ++i )
    {
        tSum += tHeldSlope( i ) * ( aADVs( i ) - tHeldValue );
    }
    return tSum;
}

// A smooth measure of the largest stress.
real
Stress( const Vector< real >& aCriteria )
{
    return std::pow( aCriteria( 4 ), 1.0 / tStressExponent );
}

void
Set_Scales( const Vector< real >& aCriteria )
{
    if ( tEnergyScale == 0.0 )
    {
        tEnergyScale    = 1.0 / aCriteria( 0 );
        tPerimeterScale = aCriteria( 3 ) > 0.0 ? tPerimeterPenalty / aCriteria( 3 ) : 0.0;
        tStressScale    = tStressWeight > 0.0 ? tStressWeight / Stress( aCriteria ) : 0.0;
    }
}

// The volume of the part to be made.
real
Volume( const Vector< real >& aCriteria )
{
    return aCriteria( 1 ) + tSkin * aCriteria( 3 );
}

// The limit on the material that applies now. It comes down slowly, so that thin places have time to grow back.
real
Volume_Limit( const Vector< real >& aCriteria )
{
    return std::max( tVolumeFraction, tVolumeKept * Volume( aCriteria ) / ( aCriteria( 1 ) + aCriteria( 2 ) ) );
}

Matrix< DDSMat >
get_constraint_types()
{
    return Matrix< DDSMat >( 1, 1, 1 );
}

Matrix< DDRMat >
compute_objectives( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    Set_Scales( aCriteria );

    const real tStress = tStressWeight > 0.0 ? tStressScale * Stress( aCriteria ) : 0.0;

    return { { tEnergyScale * aCriteria( 0 ) + tPerimeterScale * aCriteria( 3 ) + tStress + Held( aADVs ) } };
}

Matrix< DDRMat >
compute_constraints( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    return { { Volume( aCriteria ) / ( Volume_Limit( aCriteria ) * ( aCriteria( 1 ) + aCriteria( 2 ) ) ) - 1.0 } };
}

Matrix< DDRMat >
compute_dobjective_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    Held( aADVs );

    Matrix< DDRMat > tGradient( 1, aADVs.size(), 0.0 );
    for ( uint i = 0; i < aADVs.size(); ++i )
    {
        tGradient( i ) = tHeldSlope( i );
    }

    return tGradient;
}

Matrix< DDRMat >
compute_dobjective_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    Set_Scales( aCriteria );

    Matrix< DDRMat > tGradient( 1, aCriteria.size(), 0.0 );
    tGradient( 0 ) = tEnergyScale;
    tGradient( 3 ) = tPerimeterScale;
    if ( tStressWeight > 0.0 )
    {
        tGradient( 4 ) = tStressScale * Stress( aCriteria ) / ( tStressExponent * aCriteria( 4 ) );
    }

    return tGradient;
}

Matrix< DDRMat >
compute_dconstraint_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
}

Matrix< DDRMat >
compute_dconstraint_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    const real tTotal = aCriteria( 1 ) + aCriteria( 2 );
    const real tScale = 1.0 / ( Volume_Limit( aCriteria ) * tTotal * tTotal );

    Matrix< DDRMat > tGradient( 1, aCriteria.size(), 0.0 );
    tGradient( 1 ) = tScale * ( tTotal - Volume( aCriteria ) );
    tGradient( 2 ) = -tScale * Volume( aCriteria );
    tGradient( 3 ) = tScale * tTotal * tSkin;

    return tGradient;
}"""


_STIFFNESS_FOR_VOLUME = """// Criteria: strain energy and volume. The objective is scaled by the strain energy of the first design.
real tEnergyScale = 0.0;

// Largest volume, or 0 for the volume of the first design.
real tVolumeLimit = @LIMIT@;

void
Set_Scales( const Vector< real >& aCriteria )
{
    if ( tEnergyScale == 0.0 )
    {
        tEnergyScale = 1.0 / aCriteria( 0 );
        tVolumeLimit = tVolumeLimit > 0.0 ? tVolumeLimit : aCriteria( 1 );
    }
}

Matrix< DDSMat >
get_constraint_types()
{
    return Matrix< DDSMat >( 1, 1, 1 );
}

Matrix< DDRMat >
compute_objectives( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    Set_Scales( aCriteria );

    return { { tEnergyScale * aCriteria( 0 ) } };
}

Matrix< DDRMat >
compute_constraints( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    Set_Scales( aCriteria );

    return { { aCriteria( 1 ) / tVolumeLimit - 1.0 } };
}

Matrix< DDRMat >
compute_dobjective_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
}

Matrix< DDRMat >
compute_dobjective_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    Set_Scales( aCriteria );

    Matrix< DDRMat > tGradient( 1, aCriteria.size(), 0.0 );
    tGradient( 0 ) = tEnergyScale;

    return tGradient;
}

Matrix< DDRMat >
compute_dconstraint_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
}

Matrix< DDRMat >
compute_dconstraint_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
{
    Set_Scales( aCriteria );

    Matrix< DDRMat > tGradient( 1, aCriteria.size(), 0.0 );
    tGradient( 1 ) = 1.0 / tVolumeLimit;

    return tGradient;
}"""
