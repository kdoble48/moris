# Bolted joint

A wall bracket for four M12 bolts. A fork hangs on a 25 mm pin and pulls it down.

| | |
|---|---|
| Load | 10 kN down, on the lower half of the pin hole |
| Lever arm | 240 mm from the wall to the pin center |
| Material | Aluminum, 69 GPa, Poisson ratio 0.33 |
| Fixed | The bolt pads, rigidly, at the wall |
| Kept as CAD | Bolt sleeves and pin eye |
| Kept empty | Room for a wrench, 80 mm deep from the wall, and room for the fork |
| Grid | 8.3 mm cells, half of the part because it is symmetric |

## Seven designs

```{figure} img/joint-designs.webp
:alt: Seven optimized brackets from 0.77 kg to 3.45 kg with their compliance and the run time of each.

The same load case at seven material limits.
```

| Design | Mass | Compliance | Run time |
|---|---|---|---|
| A | 0.77 kg | 4.25 J (5.7 × solid) | 55 min |
| B | 1.15 kg | 2.56 J (3.4 ×) | 70 min |
| **C** | **1.53 kg** | **1.89 J (2.5 ×)** | **71 min** |
| D | 1.92 kg | 1.52 J (2.0 ×) | 78 min |
| E | 2.30 kg | 1.30 J (1.7 ×) | 61 min |
| F | 2.68 kg | 1.14 J (1.5 ×) | 77 min |
| G | 3.45 kg | 0.96 J (1.3 ×) | 62 min |
| Solid | 8.22 kg | 0.74 J | |

One joule means that the pin moves 0.1 mm, so the pin of design C moves 0.19 mm. Run times are for one core.

Below about 1.5 kg, every gram saved costs much more stiffness. Design C sits at that bend and was chosen for the next step.

Four designs were solved again, without further optimization, on a grid twice as fine:

| Design | 8.3 mm cells | 4.2 mm cells |
|---|---|---|
| B | 2.56 J | 2.82 J |
| C | 1.89 J | 2.06 J |
| D | 1.52 J | 1.65 J |
| F | 1.14 J | 1.23 J |

The finer grid gives 8 to 10 % more compliance, and the order stays the same. Compare designs on one grid only.

## Did the runs settle?

```{figure} img/joint-convergence.webp
:alt: Compliance against optimization step for six designs, and for design C from two starting shapes.

The curves rise while material is removed, then flatten.
```

## Design C on finer cells

```{figure} img/joint-c-finer.webp
:alt: Design C from the study above, and optimized again on cells three times smaller.

Optimizing again on 2.8 mm cells removed most of the bumps.
```

Both shapes were measured on the 2.8 mm grid: 2.13 J before and 2.02 J after, at the same 1.53 kg. The refined part is
5 to 6 % stiffer. The run needed 8.8 GB of memory. A 2.1 mm grid ran out of memory at 15 GB.

What the model leaves out is on {doc}`limits`. The smaller bracket in {doc}`../cad/optimized-part` uses the same method.
