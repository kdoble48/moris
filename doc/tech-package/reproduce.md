# Input files

"Needs" names an open pull request that the input depends on. The others run on `develop`.

| Result | Input | Needs |
|---|---|---|
| Bolted joint, design C | {download}`bolted-joint-c.cpp <inputs/bolted-joint-c.cpp>` | – |
| Static gear set, 1.25 mm | {download}`gear-static-set.cpp <inputs/gear-static-set.cpp>` | – |
| One tooth contact, 0.016 mm | {download}`gear-tooth-contact.cpp <inputs/gear-tooth-contact.cpp>` | – |
| Full turn, 2.5 mm | {download}`gear-full-turn.cpp <inputs/gear-full-turn.cpp>` | PR 127 |
| One tooth cycle, 0.6 mm | {download}`gear-tooth-cycle.cpp <inputs/gear-tooth-cycle.cpp>` | PR 127 |
| One tooth cycle, zones from a coarse solve | {download}`gear-zones.cpp <inputs/zones/gear-zones.cpp>` and its {download}`coarse-contact.csv <inputs/zones/coarse-contact.csv>` | PR 128 |
| Contact pressure, 0.04 mm | {download}`gear-contact-0.04mm.cpp <inputs/contact-0.04mm/gear-contact-0.04mm.cpp>` and its {download}`coarse-contact.csv <inputs/contact-0.04mm/coarse-contact.csv>` | PR 128 |
| Boss and chamfer meshes | {download}`boss-chamfer-mesh.cpp <inputs/boss-chamfer-mesh.cpp>` | – |
| Gear, pump, heat sink and rod meshes | {doc}`../cad/imported-parts` | – |

## Run a deck

Compile the deck as described in {doc}`../getting-started/running`, then run it on one core:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
moris ./bolted-joint-c.so
```

- **Joints A, B, E, G:** change only `tVolumeFraction`. D and F also start from fewer, larger holes and use a filter radius of
  1.5 cells.
- **Tooth cycle with 1.25 mm cells:** set `LV` to 4.
- **Zones and 0.04 mm contact:** each deck reads its own `coarse-contact.csv` from the folder you run in. It lists where the
  coarse solve found closed contact, which is where the cells are made small. `contact_report_file` writes such a file.
- **Boss and chamfer:** the comments at the top of the file name the macros. `BLEND` is the blend radius in mm, and `OBJ` a CAD
  file to mesh instead.

## Redraw the figures

Every time in a picture, a chart or the table comes from `doc/tech-package/run_times.json`. After changing it:

```bash
pip install matplotlib pillow
python doc/tech-package/figures.py --charts     # charts and table
python doc/tech-package/figures.py SOURCES      # also the pictures, from copies without the run time
```
