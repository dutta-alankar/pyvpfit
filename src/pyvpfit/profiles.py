"""Absorption profiles: Voigt, Lyman continuum and Kramers-Heisenberg hydrogen."""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, gammaln, roots_genlaguerre, wofz

from .atomdata import Line
from .constants import C_KMS, DAMP, LYMAN_LIMIT, TAU0


def voigt(a, u):
    """The Voigt function H(a, u), normalised so that H(0, 0) = 1."""
    return wofz(np.asarray(u) + 1j * np.asarray(a)).real


def line_tau(wave: np.ndarray, line: Line, z: float, b: float) -> np.ndarray:
    """Optical depth per unit column density for one transition."""
    u = C_KMS / b * (line.wave * (1 + z) / wave - 1)
    a = DAMP * line.gamma * line.wave / b
    return TAU0 * line.f * line.wave / b * voigt(a, u)


def lyman_continuum(rest: np.ndarray, limit: float = 912.645) -> np.ndarray:
    """H I photoionisation cross-section (cm^2) shortward of ``limit`` (rest A)."""
    return np.where(rest < limit, 6.30e-18 * (rest / LYMAN_LIMIT) ** 3, 0.0)


def _hydrogen_states(ell: int, size: int = 70, scale: float = 1.5):
    """Hydrogen pseudo-states of angular momentum ``ell`` on a Laguerre mesh.

    Returns energies (hartree) and radial functions u(r) times the square root of the
    quadrature weight at the mesh points. All angular momenta share the same mesh, so
    dipole integrals reduce to dot products.
    """
    x, weights = roots_genlaguerre(160, 0.0)
    r = x * scale
    lam = 1 / scale
    rho = x
    alpha = 2 * ell + 2
    n = np.arange(size)
    # Orthonormal Laguerre functions phi_n = c r^(ell+1) exp(-rho/2) L_n^(2l+2)(rho)
    norm = np.exp(0.5 * (gammaln(n + 1) - gammaln(n + alpha + 1)))
    poly = np.array([eval_genlaguerre(k, alpha, rho) for k in n])
    basis = norm[:, None] * rho ** (ell + 1) * poly * np.sqrt(lam)
    dpoly = np.array([-eval_genlaguerre(k - 1, alpha + 1, rho) if k else 0 * rho for k in n])
    deriv = norm[:, None] * rho**ell * np.sqrt(lam) * lam * ((ell + 1 - rho / 2) * poly + rho * dpoly)
    root = np.sqrt(weights * scale)  # the weight exp(-x) is the product of two exp(-x/2)
    basis, deriv = basis * root, deriv * root
    potential = ell * (ell + 1) / (2 * r**2) - 1 / r
    hamiltonian = 0.5 * deriv @ deriv.T + (basis * potential) @ basis.T
    overlap = basis @ basis.T
    energy, vectors = eigh(hamiltonian, overlap)
    return energy, vectors.T @ basis, r


@lru_cache(maxsize=1)
def _dipoles():
    es, us, r = _hydrogen_states(0)
    ep, up, _ = _hydrogen_states(1)
    ed, ud, _ = _hydrogen_states(2)
    return es, ep, ed, (us * r) @ up.T, (ud * r) @ up.T


def _kh_cross_section(omega: np.ndarray, energies: np.ndarray, damping: np.ndarray, levels: int = 9) -> np.ndarray:
    """Rayleigh plus Raman cross-section (cm^2) of ground-state hydrogen.

    ``omega`` is the photon energy in hartree; ``energies`` and ``damping`` are the
    measured transition energies and widths of the first few p states. Second-order (Kramers-Heisenberg)
    amplitudes are summed over a complete set of p pseudo-states, bound and continuum.
    """
    es, ep, ed, dsp, ddp = _dipoles()
    alpha = 7.2973525693e-3
    bohr2 = (5.29177210903e-9) ** 2
    gap = ep - es[0]
    width = np.zeros_like(ep)
    known = min(8, len(damping))  # the pseudo-states are accurate bound states up to here
    gap[:known], width[:known] = energies[:known], damping[:known]
    total = np.zeros_like(omega)
    finals = [(es[n], dsp[n], 1 / 9) for n in range(levels)] + [(ed[n], ddp[n], 2 / 9) for n in range(levels - 2)]
    absorb = 1 / (gap[None, :] - omega[:, None] - 0.5j * width[None, :])
    for energy, dipole, angular in finals:
        out = omega - (energy - es[0])
        is_open = out > 0
        if not is_open.any():
            continue
        emit = 1 / (gap[None, :] + out[is_open, None])
        amplitude = ((absorb[is_open] + emit) * (dipole * dsp[0])[None, :]).sum(1)
        total[is_open] += angular * omega[is_open] * out[is_open] ** 3 * np.abs(amplitude) ** 2
    return 8 * np.pi / 3 * alpha**4 * bohr2 * total


@lru_cache(maxsize=4)
def _kh_ratio(lines: tuple[Line, ...]):
    """Tabulated ratio of the Kramers-Heisenberg to the summed-Lorentzian opacity."""
    logwave = np.concatenate(
        [np.arange(np.log(914.5), np.log(1900.0), 5e-5), np.linspace(np.log(1901.0), np.log(2e4), 400)]
    )
    wave = np.exp(logwave)
    omega = 0.5 * LYMAN_LIMIT / wave  # photon energy in units of twice the ionisation energy
    lorentz = np.zeros_like(wave)
    gammas = []
    for line in lines:
        nu0, nu = C_KMS * 1e13 / line.wave, C_KMS * 1e13 / wave
        hwhm = line.gamma / (4 * np.pi)
        lorentz += 0.0265400886 * line.f * (hwhm / np.pi) / ((nu - nu0) ** 2 + hwhm**2)
        gammas.append(line.gamma * 2.4188843265857e-17)
    energies = np.array([0.5 * LYMAN_LIMIT / line.wave for line in lines])
    ratio = np.empty_like(wave)
    for chunk in np.array_split(np.arange(len(wave)), 16):
        ratio[chunk] = _kh_cross_section(omega[chunk], energies, np.array(gammas)) / lorentz[chunk]
    # The theory has its own oscillator strengths: match the table's at the first line
    offset = np.abs(wave - lines[0].wave)
    ratio /= ratio[(offset > 0.3) & (offset < 0.8)].mean()
    # within a few thermal widths of a line centre the resonance dominates: force unity
    for line in lines:
        ratio[np.abs(wave / line.wave - 1) < 1e-4] = 1.0
    return logwave, ratio


def kh_ratio(rest: np.ndarray, lines: list[Line]) -> np.ndarray:
    """Factor converting summed Lyman-series Voigt opacity to Kramers-Heisenberg."""
    series = tuple(sorted((x for x in lines if x.f > 1e-10), key=lambda x: -x.wave))
    logwave, ratio = _kh_ratio(series)
    return np.interp(np.log(rest), logwave, ratio, left=1.0)
