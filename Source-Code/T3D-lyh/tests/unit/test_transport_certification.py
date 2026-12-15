import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from tests.unit.test_lyh_time_control import engine


class Profiles(SimpleNamespace):
    def get_profs_from_vec(self, y):
        self.y = y.copy()


class Probe:
    """Supply a controlled source to the real time integrator, without jobs."""
    label = "test"

    def __init__(self, e, rates, certify, lag):
        self.time = e.time
        self.rates = iter(rates)
        self.certify_steady = certify
        self.lag = lag
        self.modes = []
        self.accepted = []
        self.states = []

    def set_evaluation(self, mode):
        self.modes.append(mode)
        self.reused_derivatives = self.lag and mode == "normal"

    def compute_fluxes(self, species, geo, norms):
        self.states.append((self.time.step_idx, self.time.iter_idx, self.time.retry_generation, species.y[0]))
        species.rate = next(self.rates)
        if isinstance(species.rate, Exception):
            raise species.rate

    def collect_results(self, *args):
        pass

    def on_step_accepted(self):
        self.accepted.append((self.time.step_idx, self.time.evaluation_mode))

    def final_info(self):
        pass


def run_setup(rates, *, certify=True, lag=False, **options):
    base = dict(dtau=.125, dtau_max=.125, N_steps=5, newton_threshold=1., rms_converged=1.e-8)
    e = engine(**{**base, **options})
    attrs = vars(e.species).copy()
    del attrs["get_profs_from_vec"]
    e.species = Profiles(**attrs, y=e.solver.y_curr.copy())
    e.solver.Svec = lambda s: np.array([s.rate, s.rate, 0.])
    probe = Probe(e, rates, certify, lag)
    e.flux_models.get_models_list = lambda: [probe]
    return e, probe


@patch("t3d.trinity_lib.check_for_stop_file", return_value=False)
class TestTransportCertification(unittest.TestCase):
    def test_full_check_preserves_bdf_history_and_advances_once(self, stop):
        e, probe = run_setup([1., 0., 0., 0.])
        e.evolve_profiles()
        self.assertEqual(probe.modes, ["normal", "normal", "final", "terminal"])
        self.assertEqual(probe.accepted, [(1, "normal"), (2, "final")])
        self.assertEqual(e.time.time, .25)
        # u' stops at t=.125, but BDF2 retains the previous increment / 3.
        self.assertAlmostEqual(e.solver.y_curr[0], 1.125 + .125/3.)
        self.assertAlmostEqual(probe.states[-1][-1], e.solver.y_curr[0])
        self.assertEqual((e.solver.y_old[0], e.solver.y_m[0]), (1., 1.125))
        self.assertTrue(e.time.steady_certified and e.time.diagnostics_current)
        self.assertEqual(e.time.steady_rms, 0.)
        self.assertTrue(e.logger.save.call_args.kwargs["final"])

    def test_both_failed_full_check_and_failed_post_step_resume_evolution(self, stop):
        e, probe = run_setup([0., 1., 0., 0., 1., 0., 0., 0.], alpha=0)
        e.evolve_profiles()
        self.assertEqual(probe.modes, ["normal", "final", "normal", "final", "terminal",
                                      "normal", "final", "terminal"])
        self.assertEqual(e.time.step_idx, 3)
        self.assertAlmostEqual(e.solver.y_curr[0], 1.125)
        self.assertTrue(e.time.steady_certified)

    def test_uncertified_termination_is_an_error(self, stop):
        for options, rates, why in [({"N_steps": 1}, [0., 0., 1.], "N_steps"),
                                    ({"t_max": .125}, [1.], "t_max")]:
            with self.subTest(why=why):
                e, _ = run_setup(rates, **options)
                with self.assertRaisesRegex(RuntimeError, why):
                    e.evolve_profiles()
                self.assertFalse(e.time.steady_certified)
        stop.side_effect = [False, True]
        e, probe = run_setup([0., 0.])
        with self.assertRaisesRegex(RuntimeError, "stop requested"):
            e.evolve_profiles()
        self.assertEqual(probe.modes, ["normal", "final"])
        self.assertFalse(e.time.steady_certified)

    def test_disabled_uses_ordinary_steady_exit(self, stop):
        e, probe = run_setup([0.], certify=False)
        e.evolve_profiles()
        self.assertEqual(probe.modes, ["normal"])
        self.assertEqual(e.time.step_idx, 0)

    def test_lagged_probe_uses_new_profile_without_advancing_twice(self, stop):
        e, probe = run_setup([.08, .08], certify=False, lag=True, N_steps=1, newton_threshold=.02)
        e.evolve_profiles()
        self.assertEqual(probe.accepted, [(1, "diagnostic")])
        self.assertEqual(probe.states, [(0, 0, 0, 1.), (0, 0, 0, 1.01)])
        self.assertEqual(e.solver.y_curr[0], 1.01)

    def test_failed_probe_refreshes_at_next_iterate_or_rollback(self, stop):
        for iterations, trial, result in [(2, (0, 1, 0, 1.01), 1.01), (1, (0, 0, 1, 1.), 1.005)]:
            with self.subTest(iterations=iterations):
                e, probe = run_setup([.08, 4., .08], certify=False, lag=True, N_steps=1,
                                     max_newton_iter=iterations, newton_threshold=.02)
                e.evolve_profiles()
                self.assertEqual(probe.modes, ["normal", "diagnostic", "fresh"])
                self.assertEqual(probe.states[-1], trial)
                self.assertEqual(probe.accepted, [(1, "fresh")])
                self.assertAlmostEqual(e.solver.y_curr[0], result)
                self.assertEqual(e.solver.y_m[0], 1.)

    def test_failed_probe_job_does_not_mutate_original_state(self, stop):
        e, probe = run_setup([.08, RuntimeError("probe failed")], certify=False, lag=True)
        with self.assertRaisesRegex(RuntimeError, "probe failed"):
            e.evolve_profiles()
        self.assertEqual((e.time.step_idx, e.species.rate, e.species.y[0]), (0, .08, 1.))
        self.assertEqual(probe.accepted, [])

    def test_disallow_stateful_gx_surrogate_for_extra_evaluations(self, stop):
        e, probe = run_setup([0.])
        probe.build_ReLU = True
        with self.assertRaisesRegex(ValueError, "build_ReLU"):
            e.evolve_profiles()
        self.assertEqual(probe.modes, [])
