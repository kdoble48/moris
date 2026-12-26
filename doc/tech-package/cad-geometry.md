# CAD geometry

The {doc}`CAD guide <../cad/index>` shows four parts, what was fixed, and how to mesh your own. This page adds two shapes that
real parts always have.

## Fillets

```{figure} img/boss-fillet.webp
:alt: A round boss on a plate with a sharp joint, a MORIS blend and a true fillet, cut open.

`blend_radius` makes a smooth joint, but not a true constant-radius fillet.
```

| Joint, 4 mm | Added material |
|---|---|
| True fillet, imported from CAD | 236 mm³ |
| MORIS blend | 183 mm³ |

The blend touches both faces where a 4 mm fillet does, and is tighter in the middle. For stress at a fillet, import the
fillet from CAD.

## Chamfers

```{figure} img/chamfer.webp
:alt: Chamfers of 45 and 30 degrees with crisp edges on and off. Chipped edges are red.

Crisp edges keep a chamfer if the surface turns by more than the limit angle.
```

The limit `crisp_edge_angle` is 40° by default. A 30° chamfer turns by only 30° at its upper edge, so lower the limit to 20°
for such parts. A C++ deck can set it; the XML input for meshing cannot.
