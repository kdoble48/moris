"""Evaluate Boolean trees to watertight meshes with manifold3d."""

import manifold3d
import numpy as np

from . import solids as so
from .errors import ExpressionError

_OPS = {
    "union": manifold3d.OpType.Add,
    "difference": manifold3d.OpType.Subtract,
    "intersection": manifold3d.OpType.Intersect,
}


class Kernel:
    def __init__(self, segments):
        self.segments = segments
        self._cache = {}

    def body(self, tree):
        """The manifold of a solid or a Boolean tree."""
        key = id(tree)
        if key not in self._cache:
            if isinstance(tree, so.Solid):
                vertices, faces = so.triangles(tree, self.segments)
                result = manifold3d.Manifold(manifold3d.Mesh64(
                    vert_properties=np.ascontiguousarray(vertices, np.float64),
                    tri_verts=np.ascontiguousarray(faces, np.uint64)))
                if result.status() != manifold3d.Error.NoError:
                    raise ExpressionError(f"'{tree.id}' is not a closed solid")
            else:
                result = manifold3d.Manifold.batch_boolean(
                    [self.body(item) for item in tree.args], _OPS[tree.op])
            self._cache[key] = (result, tree)       # keeping the tree keeps its id unique
        return self._cache[key][0]

    def inspect(self, feature, bodies, body):
        """Volume of a new body. Rejects empty results and reports Booleans without effect."""
        result = self.body(body)
        volume = result.volume()
        report = {"volume": volume}
        if feature["type"] != "boolean":
            return report
        before = self.body(bodies[feature["target"]]).volume()
        if result.is_empty() or volume <= 1e-12 * before:
            raise ExpressionError(f"the {feature['op']} leaves nothing")
        if abs(volume - before) <= 1e-12 * before:
            report["warning"] = (f"the {feature['op']} does not change '{feature['target']}'")
        return report

    def mesh(self, tree):
        mesh = self.body(tree).to_mesh64()
        return np.array(mesh.vert_properties)[:, :3], np.array(mesh.tri_verts)
