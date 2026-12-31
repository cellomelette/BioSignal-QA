import unittest
import numpy as np
from audit import audit, beat_indices, designs, envelope, spectrum, synthetic


class SignalTests(unittest.TestCase):
    def test_reference(self):
        self.assertEqual(audit()["beats"],32)

    def test_specs(self):
        _, loss, stop = designs().T
        self.assertTrue((loss <= [.8,1,1]).all())
        self.assertTrue((stop >= [20,25,44]).all())

    def test_roundoff(self):
        x = synthetic()
        e = envelope(x+1e-14j*np.sin(np.arange(len(x))),256)
        self.assertTrue(np.isrealobj(e) and np.all(e>=0))
        np.testing.assert_allclose(e,envelope(x,256),atol=1e-12)

    def test_invalid(self):
        for v in (np.nan, np.inf, .01j):
            with self.assertRaises(ValueError):
                envelope(synthetic()+v,256)

    def test_silence(self):
        self.assertEqual(len(beat_indices(np.zeros(512),256)),0)

    def test_polarity_and_gain(self):
        x = synthetic()
        np.testing.assert_array_equal(beat_indices(x,256),beat_indices(-2*x,256))

    def test_fft_even_odd(self):
        for n in [200,201]:
            f,a = spectrum(12+3*np.cos(2*np.pi*12*np.arange(n)/n),n)
            self.assertAlmostEqual(a[0],0)
            self.assertAlmostEqual(a[12],3)
            self.assertAlmostEqual(f[a.argmax()],12)

    def test_nyquist(self):
        self.assertAlmostEqual(spectrum((-1.)**np.arange(200),200)[1][-1],1)
