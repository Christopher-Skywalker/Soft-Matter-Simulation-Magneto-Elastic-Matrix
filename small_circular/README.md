# Small circular finite-size test

This directory tests whether bulk participation increases when the sample is
smaller.  It uses a triangular disk of radius `R*=15` (823 particles) with a
one-spacing fixed outer annulus.  The matched full disk has `R*=52.5` and 9,997
particles.

The reduced physics is held fixed at `a*=1`, `d*=1/30`, `Lambda=0.05`,
`Omega=1`, `Kref=0.03`, `Kcontact=100`, and `dt*=0.002`.  Bonded particles retain
both spring and dipolar/contact interactions.  `trajectory.dump` records every
20 steps for ten field periods, enabling particle-resolved late-time fits at
`Omega` and `2 Omega`.

The comparison isolates geometric finite size under this model.  It does not
by itself calibrate the Hertz contact law or establish that the reference
tether is the correct continuum representation of PDMS.
