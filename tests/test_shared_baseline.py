import unittest
import numpy as np
import nmr_core as core


class SharedBaselineTest(unittest.TestCase):
    def test_as_imported_zero_baseline_preserves_signed_signal(self):
        data = core.SpectrumData(np.arange(5.), np.array([-2., 2., 4., 2., -2.]))
        original = data.y.copy()
        self.assertAlmostEqual(core.integrate_abs_area(data, 0, 4, 999, 'as_imported'), 6.)
        self.assertAlmostEqual(core.integrate_abs_area(data, .5, 3.5, -999, 'as_imported'), 7.)
        self.assertAlmostEqual(core.integrate_abs_area(data, .5, 0, 999, 'as_imported'), -.5)
        fig = core.make_figure(data, integration_baseline_mode='as_imported', integration_baseline_value=999)
        line = next(s for s in fig.layout.shapes if s.name == 'Shared integration baseline')
        self.assertEqual((line.y0, line.y1), (0., 0.))
        np.testing.assert_array_equal(data.y, original)

    def test_full_spectrum_rank_and_signed_area(self):
        data = core.SpectrumData(np.arange(9.), np.array([-10., -4., -3., -2., -1., 0., 10., 0., 0.]))
        original = data.y.copy()
        for mode, level in [('global_lowest_1', -10), ('global_lowest_3', -3), ('global_lowest_5', -1)]:
            self.assertEqual(core.global_baseline(data, mode), level)
            for lo, hi in [(5, 7), (4, 8), (0, 2)]:
                expected = np.trapezoid(data.y[lo:hi+1] - level, x=data.x[lo:hi+1])
                self.assertAlmostEqual(core.integrate_abs_area(data, lo, hi, 999, mode), expected)
            fig = core.make_figure(data, integration_baseline_mode=mode)
            line = next(s for s in fig.layout.shapes if s.name == 'Shared integration baseline')
            self.assertEqual((line.y0, line.y1), (level, level))
        np.testing.assert_array_equal(data.y, original)
        self.assertLess(core.integrate_abs_area(data, 0, 2, 0, 'global_lowest_5'), 0)

    def test_short_spectrum_and_nonfinite_baseline_points(self):
        data = core.SpectrumData(np.arange(4.), np.array([np.nan, 3., 1., np.inf]))
        self.assertEqual(core.global_baseline(data, 'global_lowest_5'), 3.)
