# Small-disk bulk-involvement test

## Outcome

The 823-particle disk completed ten field periods.  Reducing the radius from
`R*=52.5` to `R*=15` substantially increases the deformation transmitted into
the interior, demonstrating a finite-sample contribution.  It does **not**
produce a spatially uniform oscillatory mode: the fitted `2 Omega` motion is
still strongly concentrated near the free side of the fixed rim.

All comparisons use `a/d=30`, `Lambda=0.05`, `Omega=1`, `Kref=0.03`,
`Kcontact=100`, `dt*=0.002`, and a fixed annulus one lattice spacing wide.
The small disk contains 823 particles (715 mobile and 108 fixed); the matched
full disk contains 9,997 particles.

## Quantitative result

The late-time trajectory was fitted particle by particle over field periods
6--10 using a constant, a linear drift, and harmonics at `Omega` and
`2 Omega`.  The individual `2 Omega` amplitude is the norm of the sine and
cosine coefficients from both displacement components.

| Quantity | core (`r<0.5R`) | outer mobile annulus (`r>=0.9R`) | core / outer |
|---|---:|---:|---:|
| individual `2 Omega` displacement amplitude | 1.6526e-4 | 1.3290e-2 | 0.01244 |
| final-phase total displacement | 1.5979e-2 | 3.8120e-2 | 0.4192 |
| final-phase speed | 2.2272e-4 | 1.9687e-2 | 0.01131 |

The large 0.419 final-displacement ratio contains a slowly accumulated mean
deformation.  After removing the offset and drift, the genuinely oscillatory
core amplitude is only 1.24% of the outer value.  Thus the small sample has
substantial bulk *deformation* but weak bulk *oscillation*.

For context, the final snapshot of the 9,997-particle disk gave a core/outer
total-displacement ratio of 0.00327 and a speed ratio of 0.00180.  The increase
to 0.419 and 0.0113 in the small disk confirms a finite-size contribution, but
the remaining 81-fold contrast in fitted oscillation amplitude rules out a
global mode under this protocol.

## Radial and trajectory diagnostics

`bulk_shell_summary.csv` contains ten radial shells, including individual
`Omega` and `2 Omega` amplitudes, coherent radial/tangential `2 Omega`
amplitudes, phase, and final-state motion.  Phase values in the inner shells
should be treated cautiously because the coherent shell-average amplitudes are
very small and cancel azimuthally.

`tracked_particle_trajectories.csv` follows five mobile particles near
`r/R = 0.1, 0.35, 0.6, 0.8, 0.9` through the final two field periods.  The
trajectory plot uses the actual reduced displacements and does not magnify
particle motion.

## Interpretation

The finite disk boundary is the source of most of the forcing because opposite
dipolar neighbours cancel in the nearly centrosymmetric interior.  Making the
disk smaller brings every particle closer to that symmetry-breaking boundary,
so the mean deformation penetrates the core.  At `Omega=1`, however, damping
and the on-site reference tether continue to screen the periodic component.
The next discriminating study should vary radius and frequency independently,
rather than interpreting a single small disk as a new global mode.
