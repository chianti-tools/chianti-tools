"""Display-only label and BHW replot regressions (no atomic data download)."""
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
from chianti_tools.synth import format_line_label, format_line_text
from chianti_tools.synth.line_labels import LINE_DISPLAY_LABELS
from chianti_tools.synth.plotting import pretty_line_label, plot_ppv_arrays
from chianti_tools.rt.bhw_plotting import plot_velocity_profiles, plot_ppv_moments, plot_hybrid_maps


class LineLabels(unittest.TestCase):
    def test_catalogue(self):
        self.assertEqual(len(LINE_DISPLAY_LABELS), 33)
        self.assertEqual(len(set(LINE_DISPLAY_LABELS.values())), 33)
        cases = {"OIII5007": "[O III] 5007", "OIII_5007": "[O III] 5007",
                 "HeII4686": "He II 4686", "HeII_4686": "He II 4686",
                 "Halpha": "Hα 6563", "Hbeta": "Hβ 4861", "OVI_1032": "O VI 1032",
                 "FeXXV_w": "Fe XXV w", "FeXXVI_Lyalpha2": "Fe XXVI Lyα2",
                 "other_line": "other_line"}
        for key, expected in cases.items():
            self.assertEqual(format_line_label(key), expected)
            self.assertEqual(format_line_label(expected), expected)

    def test_scope_and_numeric_metadata(self):
        title = "hot sensitivity HeII4686 RR (approximate sensitivity, not qualified coverage)"
        expected = title.replace("HeII4686", "He II 4686")
        self.assertEqual(format_line_text(title), expected)
        self.assertEqual(format_line_text(expected), expected)
        self.assertEqual(format_line_text("XHeII4686 or Halpha2"), "XHeII4686 or Halpha2")
        self.assertEqual(pretty_line_label("o_3", 5008.24), "[O III] 5008.24 Å")
        self.assertEqual(pretty_line_label("o_3", 5007), "[O III] 5007 Å")

    def test_public_ppv_default_and_internal(self):
        a = np.ones((2,2))
        e = np.arange(3)*1e21
        v = np.arange(3,dtype=float)
        data = dict(metadata_json='{"slit_width_pc":1000}', los_axis='x',
                    label='OIII_5007', power_unit='erg/s', ion='o_3',
                    wavelength_A=5008.24, horizontal_edges_cm=e, vertical_edges_cm=e,
                    velocity_edges_kms=v, channel_edges_kms=v, channel_maps=np.ones((2,2,2)),
                    moment0=a, moment1_kms=a, moment2_kms=a,
                    pv_position_edges_cm=e, pv_luminosity=a, profile_density=np.ones(2),
                    slit_profile_density=np.ones(2))
        for mode, label in (("pretty","[O III] 5007"),("internal","OIII_5007")):
            with patch("chianti_tools.synth.plotting.save_publication") as save:
                plot_ppv_arrays(data,"unused",ion_labels=mode)
                self.assertEqual(save.call_args_list[0].args[0]._suptitle.get_text(),label+" — LOS x")
                self.assertEqual(save.call_args_list[1].args[0]._suptitle.get_text(),label+" — velocity channels")
        self.assertEqual(data["wavelength_A"],5008.24)
        self.assertEqual(data["label"],"OIII_5007")

    def test_profile_render(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            path = d/"profiles.npz"
            a = np.ones((2,3,1,2))
            np.savez(path, line_names=["Halpha"], phase_names=["warm_PIE","hot_CIE"],
                     axes=list("xyz"), velocity_edges_km_s=[-1.,0.,2.],
                     bulk_bin_power_erg_s=a, thermal_bin_power_erg_s=a)
            original = path.read_bytes()
            with patch("chianti_tools.rt.bhw_plotting.save_publication") as save:
                plot_velocity_profiles(path,d/"plots")
                fig, stem = save.call_args.args
                self.assertTrue(fig._suptitle.get_text().startswith("Hα 6563 — frozen contributions"))
                self.assertEqual(stem.name,"Halpha")
            self.assertEqual(path.read_bytes(),original)
            plot_velocity_profiles(path,d/"plots",dpi=60)
            self.assertTrue((d/"plots/Halpha.png").is_file())

    def test_moment_render(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            c,m = d/"OIII_5007_x.npz",d/"OIII_5007_x_moments.npz"
            np.savez(c,line="OIII_5007",los_axis="x",sky_axes=["y","z"],
                     spatial_edges_cm=[[0,1e21,2e21],[0,1e21,2e21]])
            np.savez(m,analytic_moments=np.ones((3,5,2,2)),
                     analytic_surface_brightness_erg_s_cm2_sr=np.ones((2,2)),
                     kinematic_geometric_fraction=np.ones((2,2,2))*.25)
            with patch("chianti_tools.rt.bhw_plotting.save_publication") as save:
                plot_ppv_moments(m,c,d/"moment")
                self.assertTrue(save.call_args.args[0]._suptitle.get_text().startswith("[O III] 5007"))
            with self.assertRaises(ValueError):
                plot_ppv_moments(d/"Halpha_x_moments.npz",c,d/"bad")
            plot_ppv_moments(m,c,d/"plot/moment",dpi=60)
            self.assertTrue((d/"plot/moment.png").is_file())

    def test_hybrid_title(self):
        e=np.arange(3)*1e21
        maps={a:dict(horizontal_edges_cm=e,vertical_edges_cm=e,slice_center_cm=e[1],
                     slice_value=np.ones((2,2)),slice_status=np.ones((2,2)),
                     intrinsic_intensity=np.ones((2,2)),known_geometric_fraction=np.ones((2,2))*.25)
              for a in "xyz"}
        with tempfile.TemporaryDirectory() as d:
            with patch("chianti_tools.synth.plotting.save_publication") as save:
                plot_hybrid_maps(maps,"hot sensitivity HeII4686 RR (approximate sensitivity, not qualified coverage)",
                                 "erg cm^-3 s^-1",Path(d)/"map")
                title=save.call_args.args[0]._suptitle.get_text()
                self.assertEqual(title,"hot sensitivity He II 4686 RR (approximate sensitivity, not qualified coverage) — optically thin hybrid, Uniform grid")


if __name__ == "__main__":
    unittest.main()
