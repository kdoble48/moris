| Run | Wall time | Unknowns | Cores |
|---|---|---|---|
| **CAD meshes** | | | |
| Spur gear, crisp edges | 82 s ¹ | mesh, 65 × 65 × 14 cells | 1 |
| Spur gear, no crisp edges | 26 s ¹ | mesh, 65 × 65 × 14 cells | 1 |
| Pump housing, crisp edges | 75 s ¹ | mesh, 66 × 44 × 44 cells | 1 |
| Pump housing, no crisp edges | 43 s ¹ | mesh, 66 × 44 × 44 cells | 1 |
| Heat sink, crisp edges | 58 s ¹ | mesh, 49 × 49 × 21 cells | 1 |
| Heat sink, no crisp edges | 18 s ¹ | mesh, 49 × 49 × 21 cells | 1 |
| Connecting rod, crisp edges | 20 s ¹ | mesh, 76 × 30 × 17 cells | 1 |
| Connecting rod, no crisp edges | 14 s ¹ | mesh, 76 × 30 × 17 cells | 1 |
| Boss, sharp joint | 16 s ¹ | mesh, 48 × 48 × 24 cells | 1 |
| Boss, 4 mm blend | 16 s ¹ | mesh, 48 × 48 × 24 cells | 1 |
| Boss, fillet from CAD | 15 s ¹ | mesh, 48 × 48 × 24 cells | 1 |
| Block, 45° chamfer, crisp edges | 15 s ¹ | mesh, 44 × 34 × 16 cells | 1 |
| Block, 45° chamfer, no crisp edges | 10 s ¹ | mesh, 44 × 34 × 16 cells | 1 |
| Block, 30° chamfer, limit 40° | 12 s ¹ | mesh, 44 × 34 × 16 cells | 1 |
| Block, 30° chamfer, limit 20° | 13 s ¹ | mesh, 44 × 34 × 16 cells | 1 |
| **Optimization** | | | |
| Joint A, 0.77 kg, 8.3 mm cells, 60 steps | 55 min | 11,457 | 1 |
| Joint B, 1.15 kg, 8.3 mm cells, 60 steps | 70 min | 11,457 | 1 |
| Joint C, 1.53 kg, 8.3 mm cells, 60 steps | 71 min | 11,457 | 1 |
| Joint D, 1.92 kg, 8.3 mm cells, 60 steps | 78 min | 11,352 | 1 |
| Joint E, 2.30 kg, 8.3 mm cells, 60 steps | 61 min | 11,457 | 1 |
| Joint F, 2.68 kg, 8.3 mm cells, 60 steps | 77 min | 11,352 | 1 |
| Joint G, 3.45 kg, 8.3 mm cells, 60 steps | 62 min | 11,457 | 1 |
| Joint C from few large holes, 60 steps | 66 min | 11,352 | 1 |
| Joint B, single solve on 4.2 mm cells | 2.5 min | 28,743 | 1 |
| Joint C, single solve on 4.2 mm cells | 2.6 min | 30,585 | 1 |
| Joint D, single solve on 4.2 mm cells | 2.7 min | 34,221 | 1 |
| Joint F, single solve on 4.2 mm cells | 2.7 min | 39,450 | 1 |
| Joint C, 2.8 mm cells, 39 steps | 76 min ² | 93,100 | 4 |
| Joint C as from the study, single solve on 2.8 mm cells | 1.7 min | 93,100 | 4 |
| Pipe bracket in the CAD guide, coarse grid, 29 designs | 15 min | 4,512 | 1 |
| Pipe bracket in the CAD guide, fine grid, 17 designs | 20 min | 19,857 | 1 |
| Short bolted bracket, 15 % material, 60 steps | 34 min | 6,807 | 1 |
| Short bolted bracket, 25 % material, 60 steps | 36 min | 6,807 | 1 |
| Short bolted bracket, 35 % material, 60 steps | 37 min | 6,807 | 1 |
| **Gears and contact** | | | |
| Static set, three planets, 1.25 mm | 5.5 min ¹ | 400,862 | 1 |
| One tooth contact, 0.016 mm | 7.6 min ¹ | 796,686 | 1 |
| Full turn, 2.5 mm, 241 positions | about 2 h 45 min ³ | 156,000 | 1 |
| One planet, 0.6 mm, 14 positions | 23 min ¹ | 274,654 | 1 |
| One planet, uniform 1.25 mm, 28 positions | 14 min ¹ | 115,888 | 1 |
| One planet, refined by hand, 28 positions | 11 min ¹ | 49,204 | 1 |
| One planet, refined from a coarse solve, 28 positions | 11 min ¹ | 50,556 | 1 |
| One planet, 0.04 mm at the contact, 8 load steps | 7.4 min ¹ | 60,442 | 1 |
| One planet, 0.08 mm at the contact, one position (mean of 8 timed) | 3.3 min ¹ | 49,362 to 54,666 | 1 |
| One planet, position 19.9° of the stress picture, 0.08 mm | 2.3 min ¹ | 49,390 | 1 |
| **Regular FEA, for comparison** | | | |
| CalculiX, whole teeth, 16 positions | 22 min | 251,000 to 278,000 | 1 |
