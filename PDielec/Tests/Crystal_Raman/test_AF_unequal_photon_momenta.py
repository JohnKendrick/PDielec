"""Finite Stokes momentum in geometry/dominant NAC (eq-layer-qph/qhat)."""
from types import MethodType, SimpleNamespace

import numpy as np
import pytest
from numpy.testing import assert_allclose

from PDielec.GUI.CrystalScenarioTab import CrystalScenarioTab
from PDielec.Tests.Crystal_Raman.conftest import build_system


def scenario():
    """Capture NAC directions while retaining branch metadata and complex tensors."""
    obj = CrystalScenarioTab.__new__(CrystalScenarioTab)
    obj.notebook = SimpleNamespace(settingsTab=SimpleNamespace(
        settings={"Optical permittivity": np.eye(3) * 4}))
    obj.directions = []

    def nac(tensors, frequencies, sigmas, direction, eps, return_mode_map=False):
        obj.directions.append(direction.copy())
        return (np.array([110., 220., 330.]),
                [np.eye(3) * (i + 1j) for i in range(3)],
                np.array([7., 8., 9.]), np.array([2, 0, 1]))

    obj._compute_nac_dynamical_matrix = nac
    return obj


def calculate(obj, method, side, incidence, collection, frequencies=None, rotation=None):
    """Run either production NAC helper using an isotropic n=2 slab."""
    kwargs = dict(
        G_total=np.eye(3) if rotation is None else rotation,
        raman_tensors_physical=[np.eye(3)] * 3,
        frequencies_cm1=np.array([500., 2000., 5000.]) if frequencies is None else frequencies,
        sigmas_cm1=np.array([3., 4., 5.]), incident_angle_rad=incidence,
        scatter_angle_rad=collection, collection_side=side,
        laser_freq_cm1=20000., modes_selected=[True, False, True])
    if method == "dominant":
        kwargs.update(system=build_system([(1e-7, 2.)]), layer_idx=0, incident_pol="p")
    return getattr(obj, "_compute_nac_modes_" + method)(**kwargs)


@pytest.mark.parametrize("method", ["geometry", "dominant"])
@pytest.mark.parametrize("side", ["superstrate", "substrate"])
def test_unequal_magnitudes_give_mode_dependent_nac_directions(method, side):
    """Direction follows kL-r*kS, not the equal-magnitude angular bisector."""
    obj = scenario()
    frequencies = np.array([500., 2000., 5000.])
    actual = calculate(obj, method, side, .5, -.2, frequencies)
    k_l = np.array([np.sin(.5), 0, np.sqrt(4 - np.sin(.5)**2)])
    k_s = np.array([np.sin(-.2), 0, np.sqrt(4 - np.sin(-.2)**2)])
    if side == "superstrate":
        k_s[2] *= -1
    expected = [k_l - (1 - freq/20000)*k_s for freq in frequencies]
    expected = [q / np.linalg.norm(q) for q in expected]
    assert_allclose(obj.directions, expected, atol=1e-12)
    assert not np.allclose(expected[0], expected[-1])
    assert_allclose(actual[0], [110, 220, 330])
    assert_allclose(actual[1], [np.eye(3)*(i+1j) for i in range(3)])
    assert_allclose(actual[2], [7, 8, 9])
    np.testing.assert_array_equal(actual[3], [True, True, False])


@pytest.mark.parametrize("method", ["geometry", "dominant"])
def test_collinear_forward_finite_shift_retains_nac(method):
    """Finite-shift forward momentum is along the ray, not zero (eq-layer-qph)."""
    obj = scenario()
    result = calculate(obj, method, "substrate", .4, .4)
    ray = np.array([np.sin(.4)/2, 0, np.sqrt(1-(np.sin(.4)/2)**2)])
    assert result[0] is not None
    assert obj.directions
    assert_allclose(obj.directions, np.tile(ray, (len(obj.directions), 1)), atol=1e-12)


@pytest.mark.parametrize("method", ["geometry", "dominant"])
def test_backscatter_direction_and_crystal_rotation_are_preserved(method):
    """Antiparallel rays share a NAC direction for any finite Stokes shift."""
    obj = scenario()
    angle = .4
    rotation = np.array([[0., 0., 1.], [0., 1., 0.], [-1., 0., 0.]])
    calculate(obj, method, "superstrate", angle, -angle, rotation=rotation)
    ray = np.array([np.sin(angle)/2, 0, np.sqrt(1-(np.sin(angle)/2)**2)])
    expected = rotation.T @ ray
    assert_allclose(obj.directions, np.tile(expected, (len(obj.directions), 1)), atol=1e-12)


@pytest.mark.parametrize("method", ["geometry", "dominant"])
def test_invalid_stokes_seeds_retain_to_data_without_nac(method):
    """Zero/unstable modes and nonpositive Stokes photons cannot seed NAC."""
    obj = scenario()
    frequencies = np.array([0., -100., 21000.])
    result = calculate(obj, method, "substrate", 0., 0., frequencies)
    assert not obj.directions
    assert_allclose(result[0], frequencies)
    assert_allclose(result[2], [3, 4, 5])
    np.testing.assert_array_equal(result[3], [True, False, True])


def test_invalid_laser_is_rejected():
    """NAC momentum requires a finite positive laser wavenumber."""
    obj = scenario()
    with pytest.raises(ValueError, match="laser|Laser"):
        obj._compute_nac_modes_photon_momenta(
            np.eye(3), [np.eye(3)]*3, [100., 200., 300.], [5.]*3,
            np.array([0., 0., 2.]), np.array([0., 0., -2.]),
            np.eye(3)*4, 0.)


@pytest.mark.parametrize("method", ["geometry", "dominant"])
def test_forward_polar_mode_has_analytic_longitudinal_shift(method):
    """The actual eigensolver retains eq-layer-dnac splitting in forward collection."""
    from scipy.constants import atomic_mass, c, elementary_charge, epsilon_0

    from PDielec.Constants import wavenumber

    obj = scenario()
    obj.reader = SimpleNamespace(
        nions=1, volume=100., masses=[1.], born_charges=[np.diag([0., 0., 1.])],
        hessian=np.diag((np.array([500., 2000., 5000.])*wavenumber)**2),
        mass_weighted_normal_modes=np.eye(3).reshape(3, 1, 3))
    obj.settings = {"Raman electro-optic term": False}
    obj._compute_nac_dynamical_matrix = MethodType(CrystalScenarioTab._compute_nac_dynamical_matrix, obj)
    result = calculate(obj, method, "substrate", 0., 0.)
    # SI reference: a unit Born charge, one amu, 100 A^3, epsilon_infinity=4.
    delta_omega2 = elementary_charge**2 / (epsilon_0*4*100e-30*atomic_mass)
    expected = np.sqrt(5000.**2 + delta_omega2/(2*np.pi*c*100)**2)
    assert_allclose(result[0], [500., 2000., expected], rtol=1e-7)
    assert result[0][2] > 5000.
