# Run times

Every picture of a result in this package shows how long its run took. This page has them all together.

```{figure} img/run-times.webp
:alt: Wall clock time of each run on one axis, from a few seconds for a mesh to almost three hours for a full gear turn.

All runs, from CAD meshes to a full turn of the gears.
```

## Cores and memory

```{figure} img/scaling.webp
:alt: Time on one, two and four cores, and peak memory against the number of unknowns in 2D and 3D.

More cores help. Memory sets the limit in 3D.
```

Four cores were 3.3 to 3.6 times faster than one. Nothing was run on more than four. For a population of designs,
it is better to run four optimizations side by side on one core each, which is how the seven joints were made.

MORIS is not the fastest tool for a gear analysis. With small cells at the contact it took 2.1 to 5.5 minutes per gear position,
and CalculiX with a mesh that follows the teeth took 70 to 111 seconds. MORIS needs no such mesh.

## Every run

```{include} _generated/run_times.md
```

**Machine.** Everything ran in a cloud container with 4 cores (Intel Xeon, 2.3 GHz) and 15.6 GB of memory. The pipe bracket ran on the
same kind of machine at 2.1 GHz.

**Where the times come from.** A time without a mark is the clock in the log of the original run.

- ¹ Timed again. The original run saved no time, so the same input was run again for this page, on one core with up to four cases side by side.
- ² Sum of the logged solve times. The run was stopped by hand after it had settled, so its log has no final time.
- ³ Read from the messages at the start and end of the run. There was no timer, and other jobs shared the machine.

**Unknowns.** The largest number of displacement unknowns during the run. In an optimization it falls as material is
removed; the joints ended with 5,800 to 7,800. Runs marked "mesh" cut the part out of the grid and solve nothing.

Times include reading the input, meshing, solving and writing files, but not compiling the input deck, which takes about
half a minute.
