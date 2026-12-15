"""Test T3D's SFINCS scheduling through the real namelist and HDF5 interfaces."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace as NS
from unittest import TestCase
from unittest.mock import Mock, patch

import f90nml
import h5py
import numpy as np

from t3d.Grid import Grid
from t3d.Profiles import FluxProfile, GridProfile
from t3d.flux_models.SFINCS import SFINCS_FluxModel


class TestSfincsPolicyJobs(TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "sfincs").touch()
        self.template = self.root / "template"
        self.template.write_text(
            "&general\n Er_search_tolerance_f=1d-10, Er_min=-20., Er_max=20.\n/\n"
            "&resolutionparameters\n Ntheta=7, Nzeta=11, Nxi=8, Nx=2, solverTolerance=1d-4\n/\n"
            "&physicsparameters\n dPhiHatdrN=0.\n/\n")
        wout = self.root / "wout_test.nc"
        wout.write_bytes(b"test equilibrium")
        self.grid = grid = Grid({"grid": {"N_radial": 3, "flux_label": "torflux"}})
        self.time = NS(step_idx=0, iter_idx=0, retry_generation=0, alpha=1., rms=1.e-3,
                       rms_converged=1.e-5)
        self.geo = NS(geo_file=str(wout), geo_option="vmec", Btor=1., B_scale=1.,
                      a_minor=.5, a_minor_vmec=.5, grho=FluxProfile(1., grid))
        # With unit reference profiles these yield a heat conversion factor of 1.
        self.norms = NS(rho_star=1., a_meters=.5, vtfac=2.)
        ref = NS(n=lambda: GridProfile(1., grid), p=lambda: GridProfile(1., grid))
        self.species = NS(
            N_species=2, ref_species=ref, n_evolve_keys=["electron"], T_evolve_keys=["hydrogen"],
            get_charges=lambda normalize: np.array([1., -1.]),
            get_masses=lambda normalize: np.array([1., .00054]),
            get_profiles_on_flux_grid=lambda **kwargs: (np.ones((2, 2)), np.ones((2, 2)), None),
            get_grads_on_flux_grid=self.gradients, add_flux=Mock(),
            add_dflux_dkn=Mock(), add_dflux_dkT=Mock())
        self.shift = 0.
        self.fail_probe = False
        self.multiple_roots = False
        self.jobs = []

    def gradients(self, pert_n=None, pert_T=None):
        kn = np.ones((2, 2))
        kt = np.ones((2, 2)) + self.shift
        if pert_n is not None:
            kn += .5
            kt -= .5
        if pert_T is not None:
            kt[0] += .5
        return kn, kt, kn + kt, np.full(2, .5)

    def configure(self, **options):
        pars = {"sfincs_template": str(self.template), "sfincs_outputs": str(self.root / "jobs"),
                "cpus_total": 1, "sfincs_cache": False, **options}
        with patch.dict(os.environ, SFINCS_PATH=str(self.root), GK_SYSTEM="local"):
            self.model = SFINCS_FluxModel(pars, self.grid, self.time)
        self.addCleanup(self.model.log.finalize)
        self.model.submit_sfincs_job = self.submit

    def submit(self, flux_dir):
        """Only the external executable is replaced. Read every actual submitted input."""
        folder = Path(flux_dir)
        nml = f90nml.read(str(folder / "input.namelist"))
        geo, sp = nml["geometryparameters"], nml["speciesparameters"]
        phys, res = nml["physicsparameters"], nml["resolutionparameters"]
        self.assertTrue((folder / geo["equilibriumfile"]).is_file())
        rho = geo["rn_wish"]
        face = int(np.argmin(np.abs(self.grid.midpoints - rho)))
        kn, kt = -sp["dnhatdrns"][0], -sp["dthatdrns"][0]
        kind = "n" if kn > 1.25 else "T" if kt > 1.25 else "base"
        levels = tuple(res[k] for k in ("ntheta", "nzeta", "nxi", "nx", "solvertolerance"))
        levels += (nml["general"]["er_search_tolerance_f"],)
        self.jobs.append((face, kind, levels, phys["dphihatdrn"]))
        # A different electric field per face and probe detects warm-start pollution.
        er = (2., -3.)[face] + {"base": 0., "n": .2, "T": .4}[kind]
        fixed = not nml["general"]["ambipolarsolve"]
        scan = folder.name.startswith("scan")
        if scan:
            er = -phys["dphihatdrn"] / self.geo.a_minor
        elif self.multiple_roots and not fixed and res["nx"] > 2:
            er = -er
        elif fixed:
            self.assertAlmostEqual(-phys["dphihatdrn"] / self.geo.a_minor, er)
        heat = (1. + kt) * 1.e-7
        if self.fail_probe and face == 0:
            # Only the coarse T probe fails. A 1% base flux shift on promotion
            # makes a mixed-resolution finite difference detectable as well.
            if res["nx"] > 2:
                heat *= 1.01
            elif kind == "T":
                heat *= 2.
        path = folder / "sfincsOutput.h5"
        with h5py.File(path, "w") as f:
            f.update(finished=1, integerToRepresentTrue=1, integerToRepresentFalse=-1,
                     includePhi1=-1, NIterations=1, RHSMode=1, geometryScheme=geo["geometryscheme"],
                     inputRadialCoordinate=geo["inputradialcoordinate"],
                     inputRadialCoordinateForGradients=geo["inputradialcoordinateforgradients"],
                     aHat=self.geo.a_minor, Er=er, rN=rho, psiN=rho**2, Delta=phys["delta"],
                     alpha=phys["alpha"], nu_n=phys["nu_n"], dPhiHatdrN=-self.geo.a_minor*er,
                     Ntheta=res["ntheta"], Nzeta=res["nzeta"], Nxi=res["nxi"], Nx=res["nx"],
                     solverTolerance=res["solvertolerance"])
            for key in ("Zs", "mHats", "nHats", "THats", "dnHatdrN", "dTHatdrN"):
                f[key] = sp[key.lower() + ("s" if key.startswith("d") else "")]
            current = (er**2 - 4.) * 1.e-7 if scan else 0.
            f["particleFlux_vm_rN"] = [[kn * 1.e-7 + current], [kn * 1.e-7]]
            f["heatFlux_vm_rN"] = [[heat], [-1.e-7]]
        record = "Solving with Er = {}\nLinear solve converged due to CONVERGED_RTOL iterations 4\n"
        (folder / "output.out").write_text("".join(record.format(e) for e in (-20., 20., er))
                                           + "Brent algorithm successful.\n")
        if fixed:
            (folder / "output.out").write_text(
                "Entering main solver loop.\nLinear solve converged due to CONVERGED_RTOL iterations 4\n")
        return str(path)

    def evaluate(self, mode="normal"):
        self.jobs.clear()
        for callback in (self.species.add_flux, self.species.add_dflux_dkT, self.species.add_dflux_dkn):
            callback.reset_mock()
        self.time.evaluation_mode = mode
        self.model.set_evaluation(mode)
        self.model.compute_fluxes(self.species, self.geo, self.norms)
        self.model.collect_results(self.species, self.geo, self.norms)
        self.species.add_flux.assert_called_once()
        return self.species.add_flux.call_args[0][1]

    def accept_step(self):
        self.time.step_idx += 1
        self.time.iter_idx = self.time.retry_generation = 0
        self.model.on_step_accepted()

    def test_full_check_covers_every_face_and_gradient(self):
        self.configure(sfincs_convergence=True)
        self.evaluate()
        for face in range(2):
            for kind in ("base", "n", "T"):
                levels = [v for i, k, v, _ in self.jobs if i == face and k == kind]
                baseline = (7, 11, 8, 2, 1.e-4, 1.e-10)
                finer = (9, 15, 10, 3, 1.e-5, 1.e-11)
                expected = [baseline, finer] + [baseline[:i] + (v,) + baseline[i+1:]
                                                  for i, v in enumerate(finer)]
                expected += [finer] + expected[2:-1]  # fixed Er skips the Brent tolerance
                self.assertEqual(len(levels), 14)
                np.testing.assert_allclose(sorted(levels), sorted(expected), rtol=1.e-12, atol=0.)
        self.evaluate("final")
        self.assertEqual(len(self.jobs), 2 * 3 * 14)
        self.accept_step()
        self.evaluate("terminal")
        self.assertEqual(len(self.jobs), 2 * 14)
        self.assertEqual({k for _, k, _, _ in self.jobs}, {"base"})

    def test_periodic_checks_rotate_on_accepted_steps(self):
        self.configure(sfincs_convergence=True, sfincs_check_interval=2)
        self.evaluate()
        for step in range(1, 5):
            self.accept_step()
            self.evaluate()
            refined = [(i, k) for i, k, v, _ in self.jobs if v[3] > 2]
            expected = [] if step % 2 else [(step // 2 - 1, k) for k in ("base", "n", "T")]
            self.assertCountEqual(refined, expected)
            self.assertEqual(len(self.jobs), 6 + len(expected))

    def test_failed_probe_promotes_whole_face_before_taking_difference(self):
        self.configure(sfincs_convergence=True, sfincs_max_refinements=1)
        self.fail_probe = True
        heat = self.evaluate()
        derivative = self.species.add_dflux_dkT.call_args[0][2]
        np.testing.assert_allclose(heat[0], [2.02e-7, 2.e-7], atol=0.)
        np.testing.assert_allclose(derivative[0], [1.01e-7, 1.e-7], atol=0.)
        self.accept_step()
        self.evaluate()
        self.assertEqual({(i, k, v[3]) for i, k, v, _ in self.jobs},
                         {(i, k, 3-i) for i in range(2) for k in ("base", "n", "T")})

    def test_exhaustion_never_publishes_partial_fluxes(self):
        self.configure(sfincs_convergence=True, sfincs_max_refinements=0)
        self.fail_probe = True
        with self.assertRaises(RuntimeError):
            self.evaluate()
        self.species.add_flux.assert_not_called()
        self.species.add_dflux_dkn.assert_not_called()
        self.species.add_dflux_dkT.assert_not_called()

    def test_warm_start_uses_accepted_base_field_only(self):
        self.configure(sfincs_warm_start=True)
        self.evaluate()
        self.assertEqual({seed for _, k, _, seed in self.jobs if k == "base"}, {0.})
        self.assertEqual({(i, seed) for i, k, _, seed in self.jobs if k != "base"}, {(0, -1.), (1, 1.5)})
        self.time.retry_generation += 1
        self.evaluate()
        self.assertEqual({seed for _, k, _, seed in self.jobs if k == "base"}, {0.})
        self.assertEqual({(i, seed) for i, k, _, seed in self.jobs if k != "base"}, {(0, -1.), (1, 1.5)})
        self.accept_step()
        self.evaluate()
        self.assertEqual({(i, seed) for i, _, _, seed in self.jobs}, {(0, -1.), (1, 1.5)})

    def test_exact_cache_rejects_a_changed_gradient(self):
        self.configure(sfincs_cache=True)
        heat = self.evaluate().copy()
        self.assertEqual(len(self.jobs), 6)
        self.time.iter_idx += 1
        np.testing.assert_array_equal(self.evaluate(), heat)
        self.assertEqual(self.jobs, [])
        self.shift = .001
        self.time.iter_idx += 1
        updated = self.evaluate()
        self.assertEqual(len(self.jobs), 6)
        self.assertTrue(np.all(updated[0] > heat[0]))
        Path(self.geo.geo_file).write_bytes(b"new equilibrium at same path")
        self.time.iter_idx += 1
        self.evaluate()
        self.assertEqual(len(self.jobs), 6)

    def test_jacobian_reuse_refreshes_base_and_can_be_overridden(self):
        self.configure(sfincs_reuse_jacobian=True)
        heat = self.evaluate().copy()
        self.assertEqual(len(self.jobs), 6)
        slope = self.species.add_dflux_dkT.call_args[0][2].copy()
        self.time.iter_idx += 1
        self.shift = .001
        updated = self.evaluate()
        self.assertTrue(self.model.reused_derivatives)
        self.assertEqual([k for _, k, _, _ in self.jobs], ["base", "base"])
        self.assertTrue(np.all(updated[0] > heat[0]))
        np.testing.assert_array_equal(self.species.add_dflux_dkT.call_args[0][2], slope)
        self.time.iter_idx += 1
        self.evaluate("fresh")
        self.assertEqual(len(self.jobs), 6)
        self.assertFalse(self.model.reused_derivatives)

    def test_explicit_and_diagnostic_evaluations_do_not_submit_probes(self):
        self.configure()
        for alpha, mode in ((0., "normal"), (1., "diagnostic")):
            self.time.alpha = alpha
            self.evaluate(mode)
            self.assertEqual([k for _, k, _, _ in self.jobs], ["base", "base"])
            self.species.add_dflux_dkn.assert_not_called()
            self.species.add_dflux_dkT.assert_not_called()

    def test_zero_drive_requires_a_completed_zero_initial_residual(self):
        path = self.root / "sfincsOutput.h5"
        for norm, done, valid in (("0.0E+00", True, True), ("1.e-9", True, False), ("0", False, False)):
            line = "Solving with Er = 0.\nResidual function norm: " + norm + "\n"
            if done:
                line += "Done with the main solve.\n"
            (self.root / "output.out").write_text(line * 3 + "Brent algorithm successful.\n")
            if valid:
                SFINCS_FluxModel._check_solver_log(path)
            else:
                with self.assertRaises(RuntimeError):
                    SFINCS_FluxModel._check_solver_log(path)

    def test_stalled_newton_refreshes_and_checks_all_faces(self):
        self.configure(sfincs_convergence=True, sfincs_reuse_jacobian=True)
        self.evaluate()
        self.time.iter_idx = 1
        self.evaluate()
        self.assertEqual(len(self.jobs), 2)
        self.time.iter_idx = 2
        self.time.rms *= 2
        self.evaluate()
        self.assertEqual(len(self.jobs), 2 * 3 * 2)
        self.assertFalse(self.model.reused_derivatives)

    def test_repeated_evaluation_gets_distinct_paths(self):
        self.configure(sfincs_cache=True)
        self.evaluate()
        old = Path(self.model.outs_jk[0][0])
        self.evaluate()
        self.assertTrue(old.is_file())
        self.assertNotEqual(old, Path(self.model.outs_jk[0][0]))
        self.assertFalse(self.jobs)

    def test_sign_change_triggers_scan_and_blocks_ambiguous_root(self):
        self.multiple_roots = True
        self.time.alpha = 0.
        self.configure(sfincs_convergence=True)
        with self.assertRaisesRegex(RuntimeError, "Ambiguous SFINCS electric-field branch"):
            self.evaluate()
        self.species.add_flux.assert_not_called()
        self.assertIn("current_scan", (Path(self.model.out_dir) / "evaluations.jsonl").read_text())
