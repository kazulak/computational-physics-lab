import numpy as np
import pytest

from chern import berry_flux, chern, edge_modes, haldane, ribbon

T2, M_C = 0.1, 3 * np.sqrt(3) * 0.1  # exact critical offset at phi = pi / 2


def two_level_chern(H, n=400):
    """Independent route for 2 x 2 models: how often the unit vector d(k)/|d(k)| wraps the sphere, as an integral."""
    k = 2 * np.pi * np.arange(n) / n
    h = H(k[:, None], k[None, :])
    d = np.stack([h[..., 0, 1].real, -h[..., 0, 1].imag, (h[..., 0, 0] - h[..., 1, 1]).real / 2], -1)
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    d1, d2 = [(np.roll(d, -1, a) - np.roll(d, 1, a)) / 2 for a in (0, 1)]
    return np.sum(d * np.cross(d1, d2)) / (4 * np.pi)


@pytest.mark.parametrize("phi", [0.3, np.pi / 2, -1.0, 2.5])
def test_phase_boundary_is_haldanes(phi):
    """|C| = 1 inside |M| < 3 sqrt(3) t2 |sin phi|, 0 outside, and C is odd in phi."""
    M_c = 3 * np.sqrt(3) * T2 * abs(np.sin(phi))
    inside = [chern(haldane(s * M_c, phi)) for s in (-0.95, 0.0, 0.95)]
    assert inside == [inside[0]] * 3 and abs(inside[0]) == 1
    assert chern(haldane(0.0, -phi)) == -inside[0]
    assert chern(haldane(1.05 * M_c, phi)) == chern(haldane(-1.05 * M_c, phi)) == 0


@pytest.mark.parametrize("M", [0.0, 0.3, 0.8])
def test_agrees_with_the_winding_of_the_two_level_hamiltonian(M):
    H = haldane(M, np.pi / 2)
    assert two_level_chern(H) == pytest.approx(chern(H), abs=5e-3)


def test_total_flux_is_an_integer_on_any_grid_and_in_any_gauge():
    H = haldane(0.2, 1.0)
    for n in (5, 8, 13, 40):
        total = berry_flux(H, n).sum() / (2 * np.pi)
        assert abs(total - round(total)) < 1e-12
    assert chern(H, 8) == chern(H, 40)


def test_time_reversal_and_full_filling_give_zero():
    assert chern(haldane(0.1, 0.0)) == 0  # phi = 0: H(-k) = H(k)*
    assert chern(haldane(0.1, 1.0), filled=2) == 0  # all bands together are trivial


def test_gap_closes_at_the_dirac_point():
    """At M = M_c the two bands touch at one corner of the Brillouin zone, (2 pi/3, -2 pi/3) or its partner."""
    corner = 2 * np.pi / 3
    gaps = [np.ptp(np.linalg.eigvalsh(haldane(M_C, np.pi / 2)(s * corner, -s * corner))) for s in (1, -1)]
    assert min(gaps) < 1e-12 and max(gaps) == pytest.approx(4 * M_C)


def test_ribbon_with_closed_boundary_has_the_bulk_spectrum():
    """Wrapping the strip's outermost hoppings around must reproduce the energies of H(k1, 2 pi j / W)."""
    H, W, k1 = haldane(0.2, 0.7), 9, 0.4
    strip = ribbon(H, W)(k1)
    strip[:2, -2:] += strip[2:4, :2]  # hop m = -1 from cell 0 to cell W - 1
    strip[-2:, :2] += strip[:2, 2:4]  # hop m = +1 from cell W - 1 to cell 0
    bulk = np.linalg.eigvalsh(H(k1, 2 * np.pi * np.arange(W) / W))
    assert np.allclose(np.linalg.eigvalsh(strip), np.sort(bulk.ravel()), atol=1e-12)


@pytest.mark.parametrize("M, phi", [(0.0, np.pi / 2), (0.0, -np.pi / 2), (0.3, np.pi / 2), (0.8, np.pi / 2)])
def test_bulk_boundary_correspondence(M, phi):
    """The net number of gap-crossing states on one edge equals the bulk Chern number, sign included."""
    H = haldane(M, phi)
    assert edge_modes(H, energy=0.1) == edge_modes(H, energy=-0.1) == chern(H)
