"""Overdamped, dimensionless magnetic spring network; run --help for options.

Spherical particles move in a plane. Moments obey m=alpha*B_external
(instantaneous, linear, external-field-dominated response). Local-field
induction, saturation, Brownian motion and hydrodynamic coupling are omitted.
The spring graph and stress-free rest lengths are frozen at initialization.
"""
from dataclasses import dataclass
from pathlib import Path
import argparse
import numpy as np


@dataclass
class Config:
    radius: float = 7.0
    diameter: float = 0.64
    n_inner: int = 120
    n_boundary: int = 56
    neighbors: int = 8
    vicinity: float = 2.7
    spring_constant: float = 14.0
    drag: float = 1.0  # friction coefficient zeta; SI sphere: 6*pi*eta*a
    magnetic_coefficient: float = 0.08  # C in U=C[m_i.m_j-3(m_i.n)(m_j.n)]/r^3
    hertzian_constant: float = 1500.0  # (4/3)*E_eff*sqrt(R_eff)
    polarizability: float = 1.0
    field: float = 1.0
    rotation_rate: float = 400.0  # radians / simulation time; zero = static field
    ramp_time: float = 3.0
    dt: float = 0.00018
    duration: float = 18.0
    frames: int = 181
    seed: int = 7

    def validate(self):
        for name in ('radius', 'diameter', 'vicinity', 'drag', 'hertzian_constant', 'dt', 'duration', 'ramp_time'):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f'{name} must be finite and positive')
        for name in ('spring_constant', 'magnetic_coefficient', 'polarizability', 'field'):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) < 0:
                raise ValueError(f'{name} must be finite and nonnegative')
        if self.n_inner < 1 or self.n_boundary < 3 or self.neighbors < 1 or self.frames < 2:
            raise ValueError('Invalid particle, neighbor or frame counts')
        if abs(self.rotation_rate)*self.dt > 0.05:
            raise ValueError('Resolve field rotation: require abs(rotation_rate)*dt <= 0.05')
        if not np.isfinite(self.rotation_rate):
            raise ValueError('rotation_rate must be finite')
        if 2*self.radius*np.sin(np.pi/self.n_boundary) < self.diameter:
            raise ValueError('Boundary spheres overlap: reduce n_boundary or diameter')


def random_distribution(c):
    """Uniform disk proposals with hard-core rejection (area-uniform, seeded)."""
    rng = np.random.default_rng(c.seed)
    theta = np.arange(c.n_boundary)*2*np.pi/c.n_boundary
    points = list(c.radius*np.column_stack((np.cos(theta), np.sin(theta))))
    inner_radius = c.radius - 1.4*c.diameter
    if inner_radius <= 0:
        raise ValueError('Circle too small for interior particles')
    for _ in range(200000):
        angle = rng.uniform(0, 2*np.pi)
        p = inner_radius*np.sqrt(rng.random())*np.array([np.cos(angle), np.sin(angle)])
        if np.min(np.linalg.norm(np.asarray(points)-p, axis=1)) >= 1.25*c.diameter:
            points.append(p)
            if len(points) == c.n_boundary+c.n_inner:
                return np.asarray(points)
    raise ValueError('Cannot place particles: reduce n_inner or diameter')


def make_springs(x, c):
    """Undirected union of k-nearest neighbors within a strict radius cutoff."""
    d = np.linalg.norm(x[:, None]-x[None, :], axis=2)
    np.fill_diagonal(d, np.inf)
    edges = set()
    for i in range(c.n_boundary, len(x)):
        for j in np.argsort(d[i])[:c.neighbors]:
            if d[i, j] <= c.vicinity:
                edges.add(tuple(sorted((i, int(j)))))
    edges = np.array(sorted(edges), dtype=int).reshape(-1, 2)
    # Require every mobile particle to be connected to at least one clamp.
    reached = set(range(c.n_boundary))
    while True:
        previous = len(reached)
        for i, j in edges:
            if i in reached or j in reached:
                reached.update((i, j))
        if len(reached) == previous:
            break
    if len(reached) != len(x):
        raise ValueError('Unanchored spring component; increase vicinity/neighbors or change seed')
    return edges, np.linalg.norm(x[edges[:, 0]]-x[edges[:, 1]], axis=1)


def induced_moment(t, c):
    amplitude = c.polarizability*c.field*(1-np.exp(-t/c.ramp_time))
    angle = c.rotation_rate*t
    return amplitude*np.array([np.cos(angle), np.sin(angle)])


def magnetic_dipole_force(r, mi, mj, coefficient):
    """Force on i, r=x_i-x_j, C=mu0/(4*pi) in SI; no cutoff."""
    distance = np.linalg.norm(r, axis=-1)
    if np.any(distance < 1e-10):
        raise FloatingPointError('Coincident particles: reduce dt or magnetic strength')
    n = r/distance[..., None]
    ai, aj = np.sum(mi*n, axis=-1), np.sum(mj*n, axis=-1)
    return 3*coefficient/distance[..., None]**4*(
        ai[..., None]*mj + aj[..., None]*mi
        + (np.sum(mi*mj, axis=-1)-5*ai*aj)[..., None]*n)


def hertzian_contact_force(r, diameter, coefficient):
    distance = np.linalg.norm(r, axis=-1)
    if np.any(distance < 1e-10):
        raise FloatingPointError('Coincident particles')
    overlap = np.maximum(diameter-distance, 0)
    return coefficient*overlap[..., None]**1.5*r/distance[..., None]


# Optional acceleration preserves the same pair forces as the NumPy path.
try:
    from numba import njit
except ImportError:
    njit = None


def _force_kernel(x, mx, my, coefficient, diameter, hertz, spring_k, edges, rest):
    out = np.zeros_like(x)
    m2 = mx*mx + my*my
    for i in range(len(x)):
        for j in range(i+1, len(x)):
            dx, dy = x[i, 0]-x[j, 0], x[i, 1]-x[j, 1]
            d = np.sqrt(dx*dx+dy*dy)
            if d < 1e-10:
                raise FloatingPointError('Coincident particles')
            nx, ny = dx/d, dy/d
            a = mx*nx+my*ny
            prefactor = 3*coefficient/d**4
            contact = hertz*max(diameter-d, 0.0)**1.5
            fx = prefactor*(2*a*mx+(m2-5*a*a)*nx)+contact*nx
            fy = prefactor*(2*a*my+(m2-5*a*a)*ny)+contact*ny
            out[i, 0] += fx
            out[i, 1] += fy
            out[j, 0] -= fx
            out[j, 1] -= fy
    for k in range(len(edges)):
        i, j = edges[k, 0], edges[k, 1]
        dx, dy = x[i, 0]-x[j, 0], x[i, 1]-x[j, 1]
        d = np.sqrt(dx*dx+dy*dy)
        if d < 1e-10:
            raise FloatingPointError('Collapsed spring')
        factor = -spring_k*(d-rest[k])/d
        out[i, 0] += factor*dx
        out[i, 1] += factor*dy
        out[j, 0] -= factor*dx
        out[j, 1] -= factor*dy
    return out


_fast_force = njit(_force_kernel) if njit is not None else None


def total_force(x, t, c, edges, rest, pairs):
    if _fast_force is not None:
        m = induced_moment(t, c)
        return _fast_force(x, m[0], m[1], c.magnetic_coefficient, c.diameter,
                           c.hertzian_constant, c.spring_constant, edges, rest)
    i, j = pairs
    r = x[i]-x[j]
    m = induced_moment(t, c)
    f = magnetic_dipole_force(r, m, m, c.magnetic_coefficient)
    f += hertzian_contact_force(r, c.diameter, c.hertzian_constant)
    out = np.zeros_like(x)
    np.add.at(out, i, f)
    np.add.at(out, j, -f)
    i, j = edges.T
    r = x[i]-x[j]
    distance = np.linalg.norm(r, axis=1)
    if np.any(distance < 1e-10):
        raise FloatingPointError('Collapsed spring')
    f = -c.spring_constant*(distance-rest)[:, None]*r/distance[:, None]
    np.add.at(out, i, f)
    np.add.at(out, j, -f)
    return out


def _minimum_separation(x):
    minimum_squared = np.inf
    for i in range(len(x)):
        for j in range(i+1, len(x)):
            dx, dy = x[i, 0]-x[j, 0], x[i, 1]-x[j, 1]
            minimum_squared = min(minimum_squared, dx*dx+dy*dy)
    return np.sqrt(minimum_squared)


if njit is not None:
    _minimum_separation = njit(_minimum_separation)


def simulate(c, diagnostics=None):
    """Synchronous explicit midpoint integration of zeta*dx/dt=F."""
    c.validate()
    x = random_distribution(c)
    initial = x.copy()
    edges, rest = make_springs(x, c)
    pairs = np.triu_indices(len(x), 1)
    times = np.linspace(0, c.duration, c.frames)
    history = [x.copy()]
    t = 0.0
    minimum_distance = _minimum_separation(x) if diagnostics is not None else np.inf
    for target in times[1:]:
        while t < target-1e-12:
            h = min(c.dt, target-t)
            v = total_force(x, t, c, edges, rest, pairs)/c.drag
            v[:c.n_boundary] = 0
            mid = x + 0.5*h*v
            v = total_force(mid, t+0.5*h, c, edges, rest, pairs)/c.drag
            v[:c.n_boundary] = 0
            if not np.all(np.isfinite(v)) or np.max(np.linalg.norm(h*v, axis=1)) > 0.05*c.diameter:
                raise FloatingPointError('Step too large: reduce dt (or magnetic strength)')
            x += h*v
            x[:c.n_boundary] = initial[:c.n_boundary]
            if diagnostics is not None:
                minimum_distance = min(minimum_distance, _minimum_separation(mid),
                                       _minimum_separation(x))
            t += h
        history.append(x.copy())
    if diagnostics is not None:
        diagnostics.update(minimum_separation=minimum_distance,
                           minimum_surface_gap=minimum_distance-c.diameter,
                           contact_detected=bool(minimum_distance <= c.diameter))
    return times, np.asarray(history), edges, rest


def animate(times, history, edges, rest, c):
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation
    from matplotlib.collections import LineCollection, EllipseCollection
    from matplotlib.colors import Normalize
    fig, ax = plt.subplots(figsize=(8, 8), layout='constrained')
    ax.set(xlim=(-c.radius-1, c.radius+1), ylim=(-c.radius-1, c.radius+1),
           aspect='equal', xlabel='x / length unit', ylabel='y / length unit',
           title=f'Rapidly rotating field | spring stiffness k = {c.spring_constant:g}')
    ax.add_patch(plt.Circle((0, 0), c.radius, fill=False, ls='--', color='0.6'))
    springs = LineCollection(history[0][edges], cmap='coolwarm', norm=Normalize(-0.3, 0.3), lw=0.9, alpha=0.8)
    ax.add_collection(springs)
    fig.colorbar(springs, ax=ax, shrink=0.65, label='Spring strain (length − rest) / rest')
    colors = ['#273444']*c.n_boundary + ['#20a6a0']*c.n_inner
    beads = EllipseCollection(np.full(len(colors), c.diameter), np.full(len(colors), c.diameter),
        np.zeros(len(colors)), units='xy', offsets=history[0], transOffset=ax.transData,
        facecolors=colors, edgecolors='white', linewidths=0.6, zorder=3)
    ax.add_collection(beads)
    ax.scatter([], [], c='#273444', label='Fixed boundary')
    ax.scatter([], [], c='#20a6a0', label='Mobile particles')
    ax.legend(loc='lower left', fontsize=8)
    arrows = ax.quiver(history[0, :, 0], history[0, :, 1], np.zeros(len(colors)),
                       np.zeros(len(colors)), angles='xy', scale_units='xy', scale=1,
                       color='white', width=0.0025, zorder=4)
    label = ax.text(0.02, 1.16, '', transform=ax.transAxes, va='top', fontsize=9,
                    bbox=dict(facecolor='white', alpha=0.85, edgecolor='none'))
    def update(k):
        x = history[k]
        springs.set_segments(x[edges])
        springs.set_array(np.linalg.norm(x[edges[:, 0]]-x[edges[:, 1]], axis=1)/rest-1)
        beads.set_offsets(x)
        m = induced_moment(times[k], c)
        vectors = np.tile(m*c.diameter*0.65/max(c.polarizability*c.field, 1e-12), (len(x), 1))
        arrows.set_offsets(x-vectors/2)
        arrows.set_UVC(vectors[:, 0], vectors[:, 1])
        displacement = np.sqrt(np.mean(np.sum((x[c.n_boundary:]-history[0, c.n_boundary:])**2, axis=1)))
        label.set_text(f't = {times[k]:.2f}   |m| = {np.linalg.norm(m):.2f}\nRMS displacement = {displacement:.3f}\nomega = {c.rotation_rate:g} rad/time; f = {abs(c.rotation_rate)/(2*np.pi):.2f} cycles/time\nArrows: sampled moments (rotation faster than video)')
        return springs, beads, arrows, label
    update(0)
    return fig, FuncAnimation(fig, update, frames=len(times), interval=50, blit=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('seed', 'n_inner', 'n_boundary', 'neighbors', 'frames'):
        parser.add_argument('--'+name.replace('_', '-'), type=int, default=getattr(Config(), name))
    for name in ('dt', 'duration', 'field', 'rotation_rate', 'vicinity', 'spring_constant'):
        parser.add_argument('--'+name.replace('_', '-'), type=float, default=getattr(Config(), name))
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().with_suffix('.mp4'), help='.gif, .html or .mp4 (MP4 requires ffmpeg)')
    parser.add_argument('--show', action='store_true')
    args = parser.parse_args()
    output, show = args.output, args.show
    if output.suffix.lower() not in ('.gif', '.html', '.mp4'):
        parser.error('Output must be .gif, .html or .mp4')
    import matplotlib
    if not show:
        matplotlib.use('Agg')
    c = Config(**{k: v for k, v in vars(args).items() if k not in ('output', 'show')})
    diagnostics = {}
    times, history, edges, rest = simulate(c, diagnostics)
    print(f"Minimum surface gap (all integration steps and midpoints): {diagnostics['minimum_surface_gap']:.6f}", flush=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    import json
    from dataclasses import asdict
    np.savez_compressed(output.with_suffix('.npz'), times=times, positions=history,
                        edges=edges, rest_lengths=rest, config=json.dumps(asdict(c)),
                        diagnostics=json.dumps(diagnostics))
    fig, animation = animate(times, history, edges, rest, c)
    if output.suffix.lower() == '.html':
        output.write_text(animation.to_jshtml(fps=20), encoding='utf-8')
    else:
        if output.suffix.lower() == '.mp4':
            from matplotlib.animation import FFMpegWriter
            animation.save(str(output), writer=FFMpegWriter(fps=20, codec='libx264',
                           extra_args=['-pix_fmt', 'yuv420p', '-movflags', '+faststart']), dpi=100)
        else:
            animation.save(str(output), writer='pillow', fps=20, dpi=100)
    animation._func(len(times)-1)
    fig.savefig(output.with_suffix('.png'), dpi=150)
    print(f'Saved {output}; {len(history[0])} particles, {len(edges)} springs')
    if show:
        import matplotlib.pyplot as plt
        plt.show()


if __name__ == '__main__':
    main()
