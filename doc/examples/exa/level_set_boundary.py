"""The free boundary of a 2D level-set design: how much it turns, and how far it is from a smoothed copy of itself."""

from collections import Counter, defaultdict

import netCDF4
import numpy as np
from scipy.ndimage import gaussian_filter1d

STEP = 0.5       # the turning is measured on points this far apart, in cells
SMOOTH = 1.0     # standard deviation of the Gaussian that smooths the copy, in cells
FINE = 0.1       # distance of the points for the ripple, in cells


def boundary(file, cell):
    """The boundary of the material inside the domain [0, 2] x [0, 1], as lists of points in cells."""
    data = netCDF4.Dataset(file)
    points = np.c_[data["coordx"][:], data["coordy"][:]]
    index = np.unique(np.rint(points * 1e9).astype(np.int64), axis=0, return_inverse=True)[1].ravel()
    nodes = np.zeros((index.max() + 1, 2))
    nodes[index] = points
    edges = Counter()
    for block in range(1, len(data.dimensions["num_el_blk"]) + 1):
        elements = index[np.asarray(data[f"connect{block}"][:]) - 1]
        corners = 3 if elements.shape[1] in (3, 6) else 4
        for i in range(corners):
            edges.update(map(tuple, np.sort(elements[:, [i, (i + 1) % corners]], axis=1).tolist()))
    following = defaultdict(list)
    for a, b in (edge for edge, count in edges.items() if count == 1):
        if not any(abs(nodes[a][axis] - side) + abs(nodes[b][axis] - side) < 1e-9 for axis, side in ((0, 0), (0, 2), (1, 0), (1, 1))):
            following[a].append(b)
            following[b].append(a)
    lines, visited = [], set()
    for start in sorted(following, key=lambda node: len(following[node]) == 2):    # open lines first
        for node in following[start]:
            line = [start]
            while node is not None and (line[-1], node) not in visited:
                visited |= {(line[-1], node), (node, line[-1])}
                line.append(node)
                node = next((n for n in following[node] if (node, n) not in visited), None)
            if len(line) > 1:
                lines.append(nodes[line] / cell)
    return lines


def resample(line, step):
    length = np.r_[0, np.cumsum(np.linalg.norm(np.diff(line, axis=0), axis=1))]
    at = np.linspace(0, length[-1], max(round(length[-1] / step), 8) + 1)
    return np.c_[np.interp(at, length, line[:, 0]), np.interp(at, length, line[:, 1])], length[-1]


def roughness(file, cell):
    """The turning in degrees per cell of length, and the ripple in cells. Lines shorter than 4 cells are left out."""
    turning, total, distances = 0.0, 0.0, []
    for line in boundary(file, cell):
        closed = np.allclose(line[0], line[-1])
        points, length = resample(line, STEP)
        if length < 4:
            continue
        direction = np.unwrap(np.arctan2(*np.diff(points, axis=0).T[::-1]))
        turn = np.diff(np.r_[direction, direction[0]] if closed else direction)
        turning += np.degrees(np.abs((turn + np.pi) % (2 * np.pi) - np.pi).sum())
        total += length
        points = resample(line, FINE)[0][: -1 if closed else None]
        smooth = gaussian_filter1d(points, SMOOTH / FINE, axis=0, mode="wrap" if closed else "nearest")
        end = None if closed else round(3 * SMOOTH / FINE)    # the smoothing is not valid at the ends of an open line
        distances.append(np.linalg.norm(points - smooth, axis=1)[end : -end if end else None])
    return {"turning": float(turning / total), "ripple": float(np.sqrt((np.concatenate(distances) ** 2).mean()))}


def distance_to(file, points):
    """The distance of the closest mesh node to each point, in the length unit of the mesh."""
    data = netCDF4.Dataset(file)
    nodes = np.c_[data["coordx"][:], data["coordy"][:]]
    return [float(np.linalg.norm(nodes - point, axis=1).min()) for point in points]
