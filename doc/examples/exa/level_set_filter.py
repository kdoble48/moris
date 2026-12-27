"""What the level-set filter does to one design variable and to a straight bar, without a MORIS run.

Lengths are in cells. The design field has quadratic B-splines on a uniform grid, with one coefficient per cell center.
"""

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

GRID = 60           # cells per side
HALF_WIDTH = 4.0    # of the bar
STEPS = 20


def splines(points):
    """The matrix that takes the coefficients to the values at the points."""
    cell = np.floor(points).astype(int)
    t = points - cell
    x, y = np.moveaxis(np.stack([0.5 * (1 - t) ** 2, 0.5 + t - t * t, 0.5 * t * t], 2), 1, 0)
    column = (cell[:, 0, None, None] + np.arange(3)[:, None]) * (GRID + 2) + cell[:, 1, None, None] + np.arange(3)
    rows = np.repeat(np.arange(len(points)), 9)
    return sp.csr_array(((x[:, :, None] * y[:, None, :]).ravel(), (rows, column.ravel())), (len(points), (GRID + 2) ** 2))


def centers():
    at = np.arange(-1, GRID + 1) + 0.5
    return np.stack(np.meshgrid(at, at, indexing="ij"), -1).reshape(-1, 2)


def weights(radius):
    """The filter matrix F. Radius 0 is no filter."""
    if radius == 0:
        return sp.eye_array((GRID + 2) ** 2, format="csr")
    tree = cKDTree(centers())
    pairs = tree.query_pairs(radius, output_type="ndarray")
    share = radius - np.linalg.norm(tree.data[pairs[:, 0]] - tree.data[pairs[:, 1]], axis=1)
    matrix = sp.coo_array((share, pairs.T), (len(tree.data),) * 2)
    matrix = matrix + matrix.T + radius * sp.eye_array(len(tree.data))
    return sp.csr_array(sp.diags_array(1 / matrix.sum(axis=1)) @ matrix)


def reach(radius):
    """How far from the center a change of one variable is more than 1 % of the unfiltered peak, along the grid."""
    middle = np.array([GRID / 2 + 0.5] * 2)
    change = np.zeros((GRID + 2) ** 2)
    change[cKDTree(centers()).query(middle)[1]] = 1.0
    distance = np.arange(0, 4, 0.01)
    field = splines(middle + np.c_[distance, 0 * distance]) @ (weights(radius) @ change)
    return float(distance[field > 0.01 * 0.75**2].max())


def ripple(angle, radius):
    """The RMS waviness of the edges of a bar at this angle (degrees), after volume descent has moved them by one cell."""
    along = np.array([np.cos(np.radians(angle)), np.sin(np.radians(angle))])
    across = np.array([-along[1], along[0]])
    middle = np.array([GRID / 2 + 0.27, GRID / 2 + 0.16])    # not a special position of the grid
    s = np.arange(-22, 22, 0.1)
    filtering = weights(radius)
    variables = HALF_WIDTH - abs((centers() - middle) @ across)    # positive in the bar

    def edge_points(side, moved):
        return middle + np.outer(s, along) + np.outer(side * (HALF_WIDTH - moved), across)

    def slope(side, moved, field):
        return (splines(edge_points(side, moved + 0.01)) @ field - splines(edge_points(side, moved)) @ field) / 0.01

    def find(field, start):
        for _ in range(6):
            start = [m - np.clip(splines(edge_points(side, m)) @ field / slope(side, m, field), -0.3, 0.3) for side, m in zip((1, -1), start)]
        return start

    first = edges = find(filtering @ variables, [0 * s, 0 * s])
    inner = abs(s) < 12
    for _ in range(STEPS):
        field = filtering @ variables
        gradient = filtering.T @ sum(splines(edge_points(side, m)).T @ (0.1 / slope(side, m, field)) for side, m in zip((1, -1), edges))
        trial = find(filtering @ (variables - gradient / STEPS), edges)
        moved = np.mean([new[inner] - old[inner] for new, old in zip(trial, edges)])
        variables = variables - gradient / STEPS**2 / moved
        edges = find(filtering @ variables, edges)
    return float(np.sqrt(np.mean([np.var(last[inner] - start[inner]) for last, start in zip(edges, first)])))
