"""Deterministic SFINCS refinement policy tests. No solver jobs are launched."""
import json
from unittest import TestCase

import numpy as np

from t3d.flux_models._sfincs_accuracy import Accuracy, root_intervals


class TestAccuracy(TestCase):
    def test_default_policy_and_namelist(self):
        policy = Accuracy({})
        self.assertFalse(policy.enabled)
        self.assertEqual((policy.interval, policy.max_refinements), (10, 2))
        self.assertEqual(policy.initial({}), {
            "ntheta": 15, "nzeta": 15, "nxi": 16, "nx": 5,
            "solvertolerance": 1.e-6, "er_search_tolerance_f": 1.e-10,
        })

    def test_initial_effective_angular_grid_and_independent_variants(self):
        policy = Accuracy({"sfincs_convergence": True, "sfincs_check_interval": 3,
                           "sfincs_max_refinements": 0, "sfincs_refinement_factor": 1.5})
        self.assertTrue(policy.enabled)
        self.assertEqual((policy.interval, policy.max_refinements), (3, 0))
        res = {"ntheta": 6, "nzeta": 10, "nxi": 8, "nx": 2, "solvertolerance": 1.e-4}
        nml = {"resolutionparameters": res, "general": {"er_search_tolerance_f": 1.e-12}}
        baseline = policy.initial(nml)
        self.assertEqual(baseline, dict(res, ntheta=7, nzeta=11, er_search_tolerance_f=1.e-12))
        self.assertEqual(res["ntheta"], 6)
        before = baseline.copy()
        joint = policy.refined(baseline)
        self.assertEqual([joint[k] for k in ("ntheta", "nzeta", "nxi", "nx")], [11, 17, 12, 3])
        for name in ("solvertolerance", "er_search_tolerance_f"):
            self.assertAlmostEqual(joint[name] / baseline[name], 0.1)
        full = policy.variants(baseline, full=True)
        self.assertEqual([name for name, _ in full], [
            "ntheta", "nzeta", "nxi", "nx", "solvertolerance", "er_search_tolerance_f", "joint"])
        for name, settings in full[:-1]:
            self.assertEqual(settings, {**baseline, name: joint[name]})
        self.assertEqual(full[-1], ("joint", joint))
        self.assertEqual(policy.variants(baseline, full=False), [("joint", joint)])
        self.assertEqual(baseline, before)
        res["forceoddnthetaandnzeta"] = False
        self.assertEqual(policy.initial(nml)["ntheta"], 6)

    def test_reject_bad_configuration(self):
        for name, val in (("convergence", 1), ("check_interval", 0), ("check_interval", True),
                          ("max_refinements", 1.5), ("max_refinements", -1),
                          ("max_refinements", float("inf")), ("refinement_factor", 1.),
                          ("refinement_factor", float("nan")), ("flux_rtol", float("inf")),
                          ("particle_atol", -1.), ("heat_atol", "1e-8"), ("er_atol", False),
                          ("er_rtol", -1.e-6)):
            with self.subTest(name=name, value=val), self.assertRaisesRegex(ValueError, name):
                Accuracy({"sfincs_" + name: val})

    def test_bad_inputs_or_unrepresentable_refinement(self):
        policy = Accuracy({})
        for name, val in (("ntheta", 4), ("nzeta", 0), ("nxi", -1), ("nx", 1.5),
                          ("solvertolerance", 0.), ("er_search_tolerance_f", np.nan)):
            group = "general" if name == "er_search_tolerance_f" else "resolutionparameters"
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, name):
                policy.initial({group: {name: val}})
        for name, val in (("solvertolerance", 5.e-324), ("nx", 2**31 - 1)):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, name):
                policy.refined({**policy.initial({}), name: val})

    def test_mixed_errors_are_symmetric_and_checked_per_species(self):
        policy = Accuracy({"sfincs_particle_atol": 1.e-14, "sfincs_heat_atol": 1.e-11})
        a = (np.array([1.e-5, 1.e-12]), [-1.e-7, 0.], 2.)
        b = ([1.01e-5, 1.05e-12], [-1.01e-7, 1.e-11], np.float64(2.01))
        result = policy.compare(a, b)
        self.assertEqual(result, policy.compare(b, a))
        self.assertEqual(json.loads(json.dumps(result, allow_nan=False)), result)
        self.assertIs(result["passed"], False)
        self.assertTrue(result["heat"]["passed"])
        self.assertTrue(result["er"]["passed"])
        particle = result["particle"]
        self.assertFalse(particle["passed"])
        self.assertGreater(particle["abs_error"][1], particle["limit"][1])
        self.assertTrue(policy.compare(a, a)["passed"])
        self.assertFalse(policy.compare(a, (a[0], [-1.e-7, 2.e-11], 2.))["passed"])
        self.assertFalse(policy.compare(a, (a[0], a[1], 3.))["passed"])

    def test_sign_reversal_veto_even_with_loose_relative_tolerance(self):
        policy = Accuracy({"sfincs_er_rtol": 2., "sfincs_er_atol": 1.e-3})

        def state(er):
            return [0.], [0.], er

        flip = policy.compare(state(-1.), state(1.))
        self.assertTrue(flip["er_sign_change"])
        self.assertFalse(flip["er"]["passed"])
        self.assertFalse(flip["passed"])
        self.assertFalse(policy.compare(state(1.e-4), state(-0.1))["passed"])
        self.assertTrue(policy.compare(state(-1.e-4), state(1.e-4))["passed"])

    def test_malformed_or_nonfinite_data_cannot_pass(self):
        policy = Accuracy({})
        state = ([1., 0.], [0., 0.], 1.)
        for b in (([1.], state[1], 1.), (state[0], [[0.], [0.]], 1.), (*state[:2], [1.]),
                  ([np.inf, 0.], state[1], 1.), (state[0], [0., np.nan], 1.),
                  (*state[:2], np.nan)):
            with self.subTest(value=b), self.assertRaises(ValueError):
                policy.compare(state, b)
        with self.assertRaises(ValueError):
            policy.compare(([], [], 0.), ([], [], 0.))

    def test_gradient_response_cannot_reverse_under_small_flux_errors(self):
        policy = Accuracy({})
        base, a, b = ([1.], [1.], 0.), ([1.001], [1.], 0.), ([.999], [1.], 0.)
        self.assertTrue(policy.compare(a, b)["passed"])
        self.assertFalse(policy.compare_response(base, a, base, b)["passed"])
        self.assertTrue(policy.compare_response(base, a, base, a)["passed"])

    def test_root_scan_does_not_double_count_sampled_roots(self):
        e = [-2., -1., 0., 1., 2.]
        self.assertEqual(root_intervals(e, [-1., -1., 0., 1., 2.], 1.e-8), [[0., 0.]])
        self.assertEqual(root_intervals(e, [1., -1., 0., 1.e-9, -1.], 1.e-8), [[-2., -1.], [0., 1.]])
        self.assertEqual(root_intervals(e, [1., 2., 3., 4., 5.], 1.e-8), [])
        with self.assertRaises(ValueError):
            root_intervals(e, [0., np.nan, 0., 1., 2.], 1.e-8)
