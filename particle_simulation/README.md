# Circular magnetic spring network

Run with Python 3.10+ and NumPy, Matplotlib, Pillow:

```sh
python -m pip install numpy matplotlib pillow
python elastic_dipole.py --output elastic_dipole.mp4
python elastic_dipole.py --output elastic_dipole.html
python elastic_dipole.py --rotation-rate 0 --field 1.0 --show
python -m unittest discover -s . -p test_physics.py -v
```

On this computer, `/opt/anaconda3/bin/python` already has the dependencies.
MP4 is the default; it uses H.264 with yuv420p for broad playback compatibility.
Install ffmpeg and put it on PATH. HTML has playback controls.
The matching NPZ contains all frames, times, spring endpoints, rest lengths and
configuration JSON. PNG is the final frame. Change defaults in `Config` or use
`--help` for common command-line settings.

## Geometry and network

56 fixed particle centers lie exactly on a radius-7 circle. 120 mobile centers
are sampled using area-uniform disk proposals and minimum-distance rejection.
Particles have diameter 0.65. Each mobile particle selects up to eight nearest
neighbors within distance 2.7. The undirected union makes reciprocal springs;
a node may consequently have more than eight bonds. Bonds never change, and
initial lengths are their rest lengths. Unanchored components cause an explicit
error: increase the vicinity, neighbor count, or change the seed. Connectivity
to clamps does not guarantee absence of floppy modes in a central-force network.
The circle is a ring of fixed spheres, not an additional continuous wall.

## Equations and assumptions

Let r = x_i - x_j, n = r/|r|. All forces below are on i; the opposite is applied
to j. Clamp reaction forces are discarded when integrating.

* Spring: F = -k (|r| - l0) n, only for network bonds. The original expression
  lacked a rest length and pushed particles apart.
* Contact: F = K max(d - |r|, 0)^(3/2) n for identical spheres. The original
  overlap^1 expression was Hookean, not Hertzian. For material parameters,
  K = (4/3) E_eff sqrt(R_eff), R_eff = R_i R_j/(R_i+R_j), and
  1/E_eff = (1-nu_i²)/E_i + (1-nu_j²)/E_j. This is sphere contact with centers
  confined to a plane, not the contact law of infinitely long 2D cylinders.
* Dipole: F = (3C/|r|^4) [(m_i.n)m_j + (m_j.n)m_i +
  (m_i.m_j - 5(m_i.n)(m_j.n))n]. In SI C = mu0/(4*pi).
  All particle pairs interact magnetically, including clamps. No magnetic cutoff.
* Dynamics: zeta dx_i/dt = F_i, with drag coefficient zeta (for a sphere in
  unbounded fluid, zeta = 6*pi*eta*a). Positions update synchronously using
  explicit midpoint integration. Increasing drag slows motion. There is no
  inertial velocity integration.

The example uses dimensionless, illustrative parameters, not a calibrated
material. The applied field smoothly ramps on and rotates at 400 rad/time (63.66 cycles per time unit).
Moments respond instantaneously as m = alpha B_external, have zero remanence,
and vanish at zero applied field. This is an external-field-dominated linear
superparamagnetic approximation: no self-consistent neighbor-induced moments,
magnetic saturation, thermal noise, particle torque, or hydrodynamic coupling.
Set `--rotation-rate 0` for a static field. The initial spring network is stress
free, so zero field leaves it stationary.

Hertz contact is soft: small overlap is expected. Point-dipole forces become
singular at zero separation; this code stops on coincidence or excessive steps
instead of silently clipping the force. Very strong fields can cause unphysical
collapse of the soft-sphere/point-dipole model. Decrease dt for numerical issues;
for physical collapse, revise contact strength or the finite-size magnetic model.
Check convergence after changing parameters by halving dt and comparing paths.

## Visual display

Dark beads are clamps; teal beads are mobile. Beads are drawn at physical diameter.
White arrows show induced moments. Spring colors show signed strain, with a fixed
scale of -0.3 to +0.3 (larger values saturate). The plot reports time, moment
magnitude and RMS displacement from the initial state.

## Formula references

- Hertz/material contact: https://docs.lammps.org/pair_granular.html
- Magnetic dipole force: https://docs.lammps.org/pair_spin_dipole.html

The input script on the Desktop was preserved; this directory holds its completed
replacement, an example MP4 animation, and focused physical/numerical checks.

## High-frequency rotating field update

Default angular frequency is 400 radians per dimensionless time unit (about
3333 times the earlier value). The explicit timestep is 0.0001, giving about
157 steps per full rotation. Field rotation is integrated explicitly, not
replaced by a static direction or a time-averaged force. Optional Numba
acceleration (`python -m pip install numba`) speeds up the identical pair-force
calculation; a NumPy fallback remains available. The script rejects timesteps
with abs(omega)*dt > 0.05.

For equal, instantly field-aligned moments, averaging over a circular in-plane
rotation gives <U> = -C*m²/(2*r³), and <F> = -3*C*m²*n/(2*r⁴).
Thus rapid rotation removes the persistent directional chain-forming drive,
but it does not remove attraction: compact clusters and dimers remain possible.
See https://www.nature.com/articles/s41467-019-10255-4 . This frequency is high
relative to translational response in this example, while instantaneous magnetic
response is still assumed. Real magnetic relaxation may reduce moments at high
frequency and requires a measured relaxation time to model.

The movie samples the much slower particle dynamics. Moment arrows show the
instantaneous sampled orientation and may alias; their apparent video rotation
speed is not the applied frequency. Read the displayed numerical frequency.
The defaults write elastic_dipole.mp4, .npz and .png beside the script, replacing
previous outputs. The previous GIF is removed from the delivered folder.

## Denser, more connected configuration

The default has 120 mobile particles (previously 65) in the same circle,
an 84.6% increase in interior number density. Each mobile particle selects
8 nearby neighbors (previously 4), keeping the distance cutoff at 2.7.
With seed 7 this gives 176 particles including 56 clamps, and 561 springs
(previously 166). Mobile particles have at least 8 bonds, averaging 8.43.
Spring lines are thinner and partially transparent for readability.
The rotation rate, particle diameter, duration, and timestep retain their values
from the high-frequency simulation.

## Stiffer springs

The default spring constant is now 14.0, increased 20-fold from 0.7. Rest
lengths and the 561-bond network are unchanged, so the initial state remains
stress free. The aim is to reduce magnetic compression enough to keep particles
separated. This does not impose a hard non-contact constraint for arbitrary
fields or parameters; contact must be checked for each run.

The main program measures the minimum center separation over every integration
step and midpoint, including all particle pairs. It reports the minimum surface
gap (center separation minus diameter) and stores this, minimum separation,
and a contact flag in the NPZ `diagnostics` JSON. Positive gap means no contact
was detected at any checked state. Use `--spring-constant` to adjust stiffness.

Validation: seven physics/numerical tests passed. All 181 frames are finite
and boundary coordinates stay exactly fixed. No contact was detected in the
18-time-unit run: minimum center separation 0.784986,
minimum surface gap 0.134986, for diameter 0.65.
This minimum includes every integration step and midpoint, not only movie frames.
