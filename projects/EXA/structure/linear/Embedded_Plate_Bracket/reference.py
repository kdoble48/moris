"""The same bracket with the full plate thickness, meshed with quadratic tetrahedra that follow its surface.

usage: python reference.py SIZE ...     element size at the plate in mm; 3 needs about 4 GB of memory

Needs numpy, scipy, gmsh and pypardiso. Prints the average downward movement of the plate, the value that the example's
page compares with. The dimensions are those of Embedded_Plate_Bracket.cpp.
"""

import sys

import gmsh
import numpy as np
import pypardiso
import scipy.sparse as sp

YOUNG, POISSON, FORCE = 210000.0, 0.3, 1000.0
THICKNESS, WIDTH, LENGTH, JOINT = 6.0, 80.0, 150.0, [60.7, 58.6, 63.4]
BLOCK = [0.0, 11.3, 12.1, 60.7, 100.0, 100.0]    # corner and size
YAW, PITCH, ROLL = 0.20, 0.35, 0.15


def mesh(size):
    """Nodes, 10-node tetrahedra, and whether each tetrahedron is in the plate."""
    (cy, cp, cr), (sy, sp_, sr) = np.cos([YAW, PITCH, ROLL]), np.sin([YAW, PITCH, ROLL])
    axes = [[cy * cp, sy * cp, sp_], [-cy * sp_ * sr - sy * cr, -sy * sp_ * sr + cy * cr, cp * sr],
            [-cy * sp_ * cr + sy * sr, -sy * sp_ * cr - cy * sr, cp * cr]]
    placement = np.eye(4)
    placement[:3, :3], placement[:3, 3] = np.transpose(axes), JOINT
    front = BLOCK[3]

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    shapes = gmsh.model.occ
    block = shapes.addBox(*BLOCK)
    plate = shapes.addBox(-40, -WIDTH / 2, -THICKNESS / 2, LENGTH + 40, WIDTH, THICKNESS)
    shapes.affineTransform([(3, plate)], placement.ravel().tolist())
    outside = shapes.addBox(front, -100, -100, 400, 500, 500)
    plate = shapes.intersect([(3, plate)], [(3, outside)])[0]
    shapes.fragment([(3, block)], plate)
    shapes.synchronize()
    field = gmsh.model.mesh.field
    field.add("Box", 1)
    box = {"VIn": size, "VOut": 3 * size, "XMin": front - 8, "XMax": 400, "YMin": -100, "YMax": 300, "ZMin": -100, "ZMax": 300, "Thickness": 40}
    for name, value in box.items():
        field.setNumber(1, name, value)
    field.setAsBackgroundMesh(1)
    for name in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints"):
        gmsh.option.setNumber(name, 0)
    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.setOrder(2)
    tags, nodes, _ = gmsh.model.mesh.getNodes()
    index = np.zeros(int(tags.max()) + 1, int)
    index[tags.astype(int)] = np.arange(len(tags))
    tets = index[np.concatenate(gmsh.model.mesh.getElements(3)[2]).astype(int)].reshape(-1, 10)
    gmsh.finalize()
    nodes = nodes.reshape(-1, 3)
    return nodes, tets, nodes[tets[:, :4]].mean(1)[:, 0] > front


def shape(point):
    """Values and local derivatives of the ten shape functions."""
    corner = np.array([1 - sum(point), *point])
    slope = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]])
    edges = [(0, 1), (1, 2), (2, 0), (3, 0), (2, 3), (1, 3)]
    values = np.r_[corner * (2 * corner - 1), [4 * corner[i] * corner[j] for i, j in edges]]
    return values, np.vstack([(4 * corner[:, None] - 1) * slope] + [4 * (corner[i] * slope[j] + corner[j] * slope[i]) for i, j in edges])


def mean_sag(size):
    nodes, tets, in_plate = mesh(size)
    shear = YOUNG / 2 / (1 + POISSON)
    stiffness = np.diag([2 * shear] * 3 + [shear] * 3)
    stiffness[:3, :3] += YOUNG * POISSON / (1 + POISSON) / (1 - 2 * POISSON)
    elements, weight = np.zeros((len(tets), 30, 30)), np.zeros(len(nodes))
    far, near = 0.5854101966249685, 0.1381966011250105
    for point in ([near] * 3, [far, near, near], [near, far, near], [near, near, far]):
        values, slope = shape(point)
        jacobian = np.einsum("eai,aj->eij", nodes[tets], slope)
        volume = abs(np.linalg.det(jacobian)) / 24
        gradient = np.einsum("aj,eji->eai", slope, np.linalg.inv(jacobian))
        strain = np.zeros((len(tets), 6, 30))
        for i in range(3):
            strain[:, i, i::3] = gradient[:, :, i]
        for row, (i, j) in enumerate([(1, 2), (0, 2), (0, 1)], 3):
            strain[:, row, i::3], strain[:, row, j::3] = gradient[:, :, j], gradient[:, :, i]
        elements += np.einsum("eki,kl,elj,e->eij", strain, stiffness, strain, volume, optimize=True)
        np.add.at(weight, tets, values * (volume * in_plate)[:, None])
    unknowns = (3 * tets[:, :, None] + np.arange(3)).reshape(len(tets), 30)
    rows, columns = np.repeat(unknowns, 30, 1).ravel(), np.tile(unknowns, 30).ravel()
    system = sp.csr_matrix((elements.ravel(), (rows, columns)), shape=(nodes.size, nodes.size))
    free = np.repeat(nodes[:, 0] > 1e-7, 3)
    load = np.zeros(nodes.size)
    load[2::3] = -weight * FORCE / weight.sum()
    moved = np.zeros(nodes.size)
    moved[free] = pypardiso.spsolve(system[free][:, free], load[free])
    return len(nodes), -(weight @ moved[2::3]) / weight.sum()


if __name__ == "__main__":
    for argument in sys.argv[1:]:
        count, sag = mean_sag(float(argument))
        print(f"h {argument} nodes {count} mean sag {sag:.5f}", flush=True)
