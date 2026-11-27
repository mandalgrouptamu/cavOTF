import numpy as np
from cavotf.dynamics import jtok

def test_uniform_displacement_excites_only_the_zero_mode():
    displacements = np.array([1.0, 1.0])
    momenta = np.zeros(2)
    mode_frequencies = np.array([1.0, 2.0])

    qk, pk = jtok(displacements, momenta, 1.0, mode_frequencies)

    np.testing.assert_allclose(qk, [np.sqrt(2.0), 0.0], atol=1e-12)
    np.testing.assert_allclose(pk, [0.0, 0.0], atol=1e-12)
