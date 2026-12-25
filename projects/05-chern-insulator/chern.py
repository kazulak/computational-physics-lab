"""Topology of band insulators from the Bloch Hamiltonian alone.

Write down H(k), a function from momenta (k1, k2) in [0, 2 pi)^2 to Hermitian matrices, 2 pi-periodic in both.
Everything else is derived from it:
    chern(H)          Chern number of the lowest band(s), an exact integer on any grid
    ribbon(H, W)      Hamiltonian of a strip W cells wide with open edges, from the Fourier series of H
    edge_modes(...)   how many states cross the gap on one edge
k1, k2 are components along the reciprocal lattice vectors, so the Brillouin zone is a square torus.
"""

import numpy as np


# ---------------------------------------------------------------- the model: one function
def haldane(M, phi, t=1.0, t2=0.1):
    """Haldane's honeycomb model: hopping t between sublattices A and B, t2 exp(+-i phi) within each, and a
    sublattice offset +-M. Zero net magnetic flux, yet |C| = 1 for |M| < 3 sqrt(3) t2 |sin phi|."""
    def H(k1, k2):
        k1, k2 = np.broadcast_arrays(k1, k2)
        f = t * (1 + np.exp(1j * k1) + np.exp(1j * k2))
        shift = 2 * t2 * np.cos(phi) * (np.cos(k1) + np.cos(k2) + np.cos(k1 - k2))
        mass = M - 2 * t2 * np.sin(phi) * (np.sin(k1) - np.sin(k2) - np.sin(k1 - k2))
        return np.stack([np.stack([shift + mass, f], -1), np.stack([f.conj(), shift - mass], -1)], -2)

    return H


# ---------------------------------------------------------------- bulk
def berry_flux(H, n=24, filled=1):
    """Berry flux of the filled bands through each plaquette of an n x n grid (Fukui-Hatsugai-Suzuki).

    A link is the phase of the overlap between neighbouring states; the flux is minus the phase around a
    plaquette, which is the standard sign (Berry connection A = i <u|grad u>).
    Arbitrary phases of the eigenvectors cancel, and every link is used once in each direction, so the
    fluxes add up to 2 pi times an integer."""
    k = 2 * np.pi * np.arange(n) / n
    V = np.linalg.eigh(H(k[:, None], k[None, :]))[1][..., :filled]

    def link(axis):
        overlap = np.linalg.det(np.swapaxes(V.conj(), -1, -2) @ np.roll(V, -1, axis))
        return overlap / np.abs(overlap)

    U1, U2 = link(0), link(1)
    return -np.angle(U1 * np.roll(U2, -1, 0) / (np.roll(U1, -1, 1) * U2))


def chern(H, n=24, filled=1):
    return round(berry_flux(H, n, filled).sum() / (2 * np.pi))


# ---------------------------------------------------------------- edges
def ribbon(H, width, reach=1):
    """k1 -> Hamiltonian of a strip that is periodic along 1 and `width` cells wide along 2.

    The hoppings by m cells along 2 are the Fourier coefficients of H in k2 (zero beyond `reach`);
    opening the boundary means placing them on the block diagonals without wrapping around."""
    q = 2 * np.pi * np.arange(2 * reach + 1) / (2 * reach + 1)

    def strip(k1):
        blocks = H(k1, q)
        return sum(np.kron(np.eye(width, k=m), np.tensordot(np.exp(-1j * m * q), blocks, 1) / len(q))
                   for m in range(-reach, reach + 1))

    return strip


def ribbon_bands(H, width, k1):
    """Energies E[k, band] and weight on the lower half of the strip minus weight on the upper half."""
    strip = ribbon(H, width)
    E, V = np.linalg.eigh(np.array([strip(k) for k in k1]))
    return E, np.einsum("kib,i->kb", np.abs(V) ** 2, np.sign(np.arange(V.shape[1]) - V.shape[1] / 2 + 0.5))


def edge_modes(H, energy, width=30, n_k=400):
    """Net number of states crossing `energy` upwards on the upper edge of the strip. Choose an energy inside the
    bulk gap but away from points where states of the two edges cross each other (E = 0 for phi = pi/2)."""
    E, side = ribbon_bands(H, width, 2 * np.pi * (np.arange(n_k) + 0.5) / n_k)
    above = E > energy
    change = np.roll(above, -1, 0).astype(int) - above
    return int((change * (side > 0)).sum())
