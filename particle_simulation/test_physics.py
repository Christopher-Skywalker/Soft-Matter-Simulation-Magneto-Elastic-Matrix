import unittest
from dataclasses import replace
import numpy as np
from elastic_dipole import (Config, magnetic_dipole_force, hertzian_contact_force,
                            random_distribution, make_springs, total_force, simulate)

class PhysicsTests(unittest.TestCase):
    def test_dipole_energy_gradient(self):
        r = np.array([1.2, 0.7]); a = np.array([0.4, 0.9]); b = np.array([-0.3, 0.8])
        def energy(r):
            d = np.linalg.norm(r); n = r/d
            return 0.7*(a@b-3*(a@n)*(b@n))/d**3
        eps = 1e-6
        gradient = np.array([(energy(r+eps*e)-energy(r-eps*e))/(2*eps) for e in np.eye(2)])
        np.testing.assert_allclose(magnetic_dipole_force(r, a, b, 0.7), -gradient, rtol=1e-8)
    def test_hertz(self):
        np.testing.assert_allclose(hertzian_contact_force(np.array([0.9, 0]), 1, 2), [2*0.1**1.5, 0])
        np.testing.assert_array_equal(hertzian_contact_force(np.array([1.1, 0]), 1, 2), [0, 0])
    def test_balance_and_rest(self):
        c = Config(); x = random_distribution(c); e, rest = make_springs(x, c)
        pairs = np.triu_indices(len(x), 1)
        np.testing.assert_allclose(total_force(x, 0, c, e, rest, pairs), 0, atol=1e-12)
        np.testing.assert_allclose(total_force(x, 3, c, e, rest, pairs).sum(axis=0), 0, atol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(x[:c.n_boundary], axis=1), c.radius)
    def test_clamps_and_convergence(self):
        c = Config(duration=2, frames=3)
        _, x, _, _ = simulate(c)
        _, fine, _, _ = simulate(replace(c, dt=c.dt/2))
        np.testing.assert_array_equal(x[:, :c.n_boundary], np.broadcast_to(x[0, :c.n_boundary], x[:, :c.n_boundary].shape))
        self.assertLess(np.max(np.linalg.norm(x[-1]-fine[-1], axis=1)), 1e-4)


class RapidRotationTests(unittest.TestCase):
    def test_cycle_average_is_isotropic_attraction(self):
        angle = np.arange(2000)*2*np.pi/2000
        moments = np.column_stack((np.cos(angle), np.sin(angle)))
        r = np.tile([1.3, 0.7], (len(angle), 1))
        result = magnetic_dipole_force(r, moments, moments, 0.18).mean(axis=0)
        distance = np.linalg.norm(r[0])
        np.testing.assert_allclose(result, -1.5*0.18*r[0]/distance**5, atol=1e-12)
    def test_rotation_resolution_guard(self):
        with self.assertRaises(ValueError):
            replace(Config(), dt=0.01).validate()
    def test_accelerated_force_matches_numpy(self):
        import elastic_dipole as model
        c = Config(); x = random_distribution(c); e, rest = make_springs(x, c)
        pairs = np.triu_indices(len(x), 1)
        fast = model.total_force(x, 2.314, c, e, rest, pairs)
        kernel = model._fast_force
        try:
            model._fast_force = None
            reference = model.total_force(x, 2.314, c, e, rest, pairs)
        finally:
            model._fast_force = kernel
        np.testing.assert_allclose(fast, reference, atol=1e-12)

if __name__ == '__main__':
    unittest.main()
