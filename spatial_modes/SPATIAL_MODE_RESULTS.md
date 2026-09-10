# Spatial motion in the matched geometries

All four simulations completed 94,248 steps at dt*=0.002, Lambda=0.1, Omega=1. 
Particle-resolved fits use periods 21–30. Original runs were not overwritten.

## Stationarity and cancellation

| Geometry | Late-window velocity-field change | RMS change in final period | Local 2Ω velocity RMS amplitude | Global polar 2Ω amplitude |
|---|---:|---:|---:|---:|
| circle | 0.194% | 0.979% | 0.005434 | 2.145e-08 |
| ellipse_1.20 | 0.197% | 0.969% | 0.005531 | 0.0002564 |
| ellipse_1.60 | 0.200% | 0.917% | 0.005824 | 0.0006038 |
| rectangle | 0.203% | 0.921% | 0.006716 | 0.0002739 |

Fraction of detrended velocity variance explained by the 2Ω term: circle: 99.99%; ellipse_1.20: 99.99%; ellipse_1.60: 99.99%; rectangle: 99.99%.

The velocity-field change compares the complex fitted particle amplitudes 
in periods 21–25 and 26–30, normalized by the latter field norm. It tests 
the stability of the oscillation, not full equilibration of the mean shape.
Local RMS amplitude is sqrt(mean(|v_x,2|²+|v_y,2|²)); it is not a time RMS. 
Global polar amplitude is the norm of the two signed spatial averages.

## Spatial structure

| Geometry | Outer/core local velocity amplitude ratio | m=0-only overlap | m=2-only overlap | Combined m=0,2 explained | Affine displacement explained |
|---|---:|---:|---:|---:|---:|
| circle | 221.7 | 0.0% | 64.8% | 64.8% | 16.9% |
| ellipse_1.20 | 220.8 | 0.7% | 61.2% | 63.2% | 17.2% |
| ellipse_1.60 | 225.8 | 3.5% | 49.9% | 59.8% | 19.1% |
| rectangle | 194.6 | 0.9% | 52.5% | 54.0% | 18.3% |

## Global component phases

| Geometry | Phase(Vtheta) minus phase(Vr), radians |
|---|---:|
| circle | masked: global signal too weak |
| ellipse_1.20 | 1.4704 |
| ellipse_1.60 | 1.4484 |
| rectangle | 1.3199 |

Phases use Re[z exp(i2t)]; a positive difference means Vtheta leads Vr. 
Both global components must exceed 1% of the local velocity RMS amplitude 
for reporting. This is a stated interpretation threshold, not a statistical confidence interval.

Here m=0 is the angle-independent radial/tangential component; m=2 
has alternating quadrupolar sectors. Each radial bin has its own complex 
coefficient, allowing amplitude and phase to vary radially. Individual 
overlaps are not additive in an anisotropic domain. Twelve radial bins 
provide a descriptive projection, not an eigenmode decomposition. 
The affine displacement fit includes translations, rotation, dilation and 
two quadrupolar strains; its residual includes the effect of fixed boundaries.

## Interpretation limits and corrections to earlier summaries

- The original ten-period trajectories contained slow contraction. Calling 
  their final window fully steady was premature.
- An offset/drift fit suppresses leakage into the weak Omega signal. 
  Earlier first/second-harmonic ratios cannot establish first-harmonic mode selection.
- Compare local amplitudes as well as signed averages: cancellation alone 
  can change a global signal without substantially changing local motion.
- A stable driven spatial pattern is a collective response. These data do 
  not establish autonomous oscillation, a unique elastic eigenmode, or bistability.
- No hysteresis experiment or multi-initial-condition test has been performed.
- Original boundary selection rules were retained: the rectangle uses 
  a box-edge criterion (298 fixed particles); the circle and ellipses use 
  a radial shell (372, 366, and 354 fixed particles respectively). Thus 
  the rectangle comparison does not isolate shape from discrete boundary sampling.
- Boundary displacement was checked directly in every recorded frame; 
  its maximum is zero for all four cases.

## Artifacts

- `matched_motion.mp4`: synchronized measured trajectories, displacement ×40.
- `amplitude_phase_maps.png`: common amplitude scale; masked weak phases.
- `relaxation.png`: period-by-period detrended harmonic amplitudes and mean-shape drift.
- `spatial_comparison.png`: local radial profiles and global cancellation.
- `comparison.json`: full numerical results and projection conventions.
- Each case retains raw trajectories, final restart, harmonic arrays and protocol.
