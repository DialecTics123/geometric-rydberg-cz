# Vector figures

With NumPy, pycairo and DejaVu Sans installed, run from the repository root:

```sh
python3 figures/generate_figures.py --out /tmp/geometric-cz-figures
```

All paths, projections, text and markers are vector PDF objects. The Python scripts reconstruct the display geometry without external data files. The light curves and their plotting samples are independent of the interval proof in modules 03 and 04.

1. **Blockade model.** Both sketches use the same horizontal field and orthographic projection of a unit sphere. Arrow directions express the physical geometry; their displayed lengths distinguish the overlapping collinear vectors.
2. **Coalescence.** The analytic five-lobe area is `2*pi*(1+1/k)`. Bisection solves the continuous divided-difference trace equation in `d` on `[0,pi/4]`, with its derivative limit used at `k=1`. Only the rightmost endpoint admits the displayed `d=0`; the point at `k=1` in the parameter plot is the continuous limiting construction. The shaded region compares two witnesses over their shared interval. The numerical opportunity-cost label concerns the one-sided limiting optimization problem. The horizontal tick at `2*pi*sqrt(3)` identifies a strict lower threshold on the limiting area infimum; it is not a finite-coupling curve.
3. **Two geometries.** Five lobe trajectories use exact Rodrigues rotations. The parking trajectory integrates the analytic rotating-frame PMP backward with graded-mesh RK4, using the center of the certified root box and leading junction asymptotics. Analytic fixed-axis parking, reflection and repetition generate the full orbit. Both solutions are shown in a common viewing frame, with the first illuminated direction aligned to the horizontal x axis. Gold curves show the weak ray rotating about the field, through about 132 degrees. The arclength of each such small-circle segment is approximately 1.015 radians.
4. **Mechanism.** We compute the unit-field speed `|e x r|` and integrate `D_q = integral q e.r_q da` by the trapezoid rule. The physical dynamical phase in the stated sign convention is `-D_q/2`. The plotted parking coordinate uses the first-half support frame, transported antipodally on repetition. Its endpoint value is -1 and its interior maximum is approximately -0.166. Each displacement on the horizontal axis is a fraction of the full optical area.
