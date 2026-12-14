"""SFINCS v3 linear ambipolar interface checks. No external solver required."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace as NS
from unittest import TestCase
from unittest.mock import Mock

import h5py
import numpy as np

from t3d.Grid import Grid
from t3d.Profiles import FluxProfile, GridProfile
from t3d.flux_models.SFINCS import SFINCS_FluxModel


class TestAmbipolarInterface(TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        m = self.m = SFINCS_FluxModel.__new__(SFINCS_FluxModel)
        grid = Grid({"grid": {"N_radial": 3, "flux_label": "torflux"}})
        m.__dict__.update(log=Mock(), info=Mock(), grid=grid, rho=grid.midpoints,
                          current_atol=1.e-14, current_rtol=1.e-3, _submitted={},
                          N_fluxtubes=2, label="SFINCS")
        template = self.root / "template"
        template.write_text("&physicsparameters\n delta=.004, alpha=1., nu_n=.00833\n/\n"
                            "&general\n ambipolarSolve=.true., Er_search_tolerance_f=1.e-10\n/\n")
        m.read_sfincs_input(template)
        self.geo = NS(Btor=1., a_minor=1., a_minor_vmec=1., B_scale=1.,
                      geo_option="vmec", grho=FluxProfile(1., grid))
        self.species = NS(N_species=2, ref_species=NS(n=lambda: GridProfile(1., grid),
                                                     p=lambda: GridProfile(1., grid)))
        self.norms = NS(rho_star=1., a_meters=1., vtfac=1.)
        self.paths = []
        self.good = ("Solving with Er = 0\nLinear solve converged due to CONVERGED_RTOL iterations 4\n"
                     "Nonlinear solve did not converge due to DIVERGED_MAX_IT iterations 1\n") * 3
        self.good += "Brent algorithm successful.\n"
        for i, rho in enumerate(m.rho):
            folder = self.root / str(i)
            folder.mkdir()
            path = folder / "sfincsOutput.h5"
            self.paths.append(path)
            (folder / "output.out").write_text(self.good)
            m._submitted[path] = {}
            with h5py.File(path, "w") as f:
                f.update(finished=1, integerToRepresentTrue=1, integerToRepresentFalse=-1,
                         includePhi1=-1, NIterations=1, RHSMode=1, geometryScheme=5,
                         inputRadialCoordinate=3, inputRadialCoordinateForGradients=3,
                         aHat=1., Er=2., rN=rho, psiN=rho**2, Delta=.004, alpha=1., nu_n=.00833)
                for key, x in {"Zs": [1., -1.], "mHats": [1., .00054], "nHats": [.3, .3],
                               "THats": [1., 2.], "dnHatdrN": [-.1, -.1], "dTHatdrN": [-1., -2.]}.items():
                    f[key] = x
                    m._submitted[path][key.lower() + ("s" if key.startswith("d") else "")] = x
                f["particleFlux_vm_rN"] = [[1.e-7], [1.e-7]]
                f["heatFlux_vm_rN"] = [[2.e-7], [-3.e-7]]

    def read(self):
        return self.m.read_sfincs_fluxes(self.paths, self.species, self.geo, self.norms)

    def test_valid_two_species_and_ordered_namelists(self):
        self.assertEqual(list(self.m.namelist)[:4], ["general", "geometryparameters",
                                                     "speciesparameters", "physicsparameters"])
        p, q = self.read()
        np.testing.assert_allclose(p, np.sqrt(2.) * 1.e-7)
        np.testing.assert_allclose(q[1], -np.sqrt(8.) * 3.e-7)

    def test_refuse_rescaled_wout(self):
        self.m.run_sfincs = Mock()
        for key, val in (("a_minor", 2.), ("B_scale", .5)):
            geo = NS(**vars(self.geo))
            setattr(geo, key, val)
            with self.assertRaisesRegex(ValueError, "rescaling"):
                self.m.compute_fluxes(self.species, geo, self.norms)
        self.m.run_sfincs.assert_not_called()

    def test_desc_uses_the_exported_wout_radius_for_output_validation(self):
        self.geo.geo_option = "desc"
        self.geo.a_minor = 1.000002
        self.m._wout_radius = 1.
        self.read()
        self.m._wout_radius = 2.
        with self.assertRaisesRegex(ValueError, "aHat"):
            self.read()

    def test_bad_template(self):
        for group, key, value in [("general", "er_min", 100.), ("general", "ner_ambipolarsolve", 2),
                                  ("physicsparameters", "includephi1", True), ("physicsparameters", "er", 2.)]:
            self.m.namelist[group][key] = value
            with self.assertRaises(ValueError):
                self.m._check_template()
            del self.m.namelist[group][key]

    def test_failed_or_missing_ksp_confirmation(self):
        log = self.paths[0].with_name("output.out")
        for tag in ("Linear solve did not converge due to DIVERGED_ITS", "missing"):
            log.write_text(self.good.replace("Linear solve converged due to CONVERGED_RTOL", tag, 1))
            with self.assertRaises(RuntimeError):
                self.read()

    def test_false_brent_success_and_relative_residual(self):
        for pair in ([1.e-7, 6.e-7], [1.e-8, 1.003e-8]):
            with h5py.File(self.paths[0], "r+") as f:
                f["particleFlux_vm_rN"][:, 0] = pair
            with self.assertRaisesRegex(RuntimeError, "ambipolarity"):
                self.read()

    def test_wrong_face_or_species_and_missing_field_value(self):
        self.paths.reverse()
        with self.assertRaisesRegex(ValueError, "rN"):
            self.read()
        self.paths.reverse()
        for key, value in (("Zs", [-1., 1.]), ("Er", np.nan), ("dTHatdrN", [1., 2.]),
                           ("inputRadialCoordinateForGradients", 1)):
            with h5py.File(self.paths[0], "r+") as f:
                old = f[key][()]
                f[key][...] = value
            with self.assertRaisesRegex(ValueError, key):
                self.read()
            with h5py.File(self.paths[0], "r+") as f:
                f[key][...] = old
