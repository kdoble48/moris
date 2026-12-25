Output of a real Moris run (main at 1cc76be), one processor (`serial`) and two (`parallel`), iterations 1 and 5 of 5.

The input is `projects/EXA/optimization/Shape_Sensitivity_Circle_Sweep_Thermoelastic` with these changes: an 18 x 12 grid, hole
radii 0.6, 0.9, 1.2, 1.5 and 1.75 through `custom_adv_evaluations`, no gradients, the KLU solver, output switched on with
`Time_Offset` 10, and the fields UX, UY and ENERGY and both side sets added to the output.
