"""Chi-squared minimisation with a damped Gauss-Newton (Levenberg-Marquardt) method."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .constants import FWHM_SIGMA
from .model import Model, Region
from .params import ParameterMap, Values
from .startfile import Component
from .stats import aicc, chi2_prob, ks_flux, ks_normal, runs_prob


@dataclass
class RegionStats:
    start: float
    end: float
    chi2: float
    npix: int
    prob_low: float
    prob_high: float
    maxdev: float
    ks_prob: float
    fit: np.ndarray = field(repr=False)


@dataclass
class FitResult:
    """Outcome of one minimisation (fixed set of components)."""

    components: list[Component]
    x: np.ndarray
    pmap: ParameterMap
    model: Model
    chi2: float
    npix: int
    iterations: int
    covariance: np.ndarray | None = None
    rescaled: bool = True
    dropped: int = 0
    regions: list[RegionStats] = field(default_factory=list)
    ks_prob: float = 1.0
    runs: float = 1.0

    @property
    def dof(self) -> int:
        return self.npix - self.pmap.nfree

    @property
    def reduced(self) -> float:
        return self.chi2 / max(self.dof, 1)

    @property
    def prob(self) -> float:
        return chi2_prob(self.chi2, self.dof)

    @property
    def aicc(self) -> float:
        return aicc(self.chi2, self.pmap.nfree, self.npix)

    @property
    def values(self):
        return self.pmap.expand(self.x)


Report = Callable[[int, float, int, list[Component]], None]


class Fitter:
    """Minimises chi-squared for a model with a fixed list of components."""

    def __init__(self, model: Model, pmap: ParameterMap):
        self.model, self.pmap, self.setup = model, pmap, model.setup
        self.regions = model.regions
        self.npix = sum(int(r.good.sum()) for r in self.regions)
        self.data = np.concatenate([r.data[r.good] for r in self.regions])
        self.rms = np.concatenate([r.rms[r.good] for r in self.regions])
        self.err = np.concatenate([r.err[r.good] for r in self.regions])

    def predict(self, x: np.ndarray) -> np.ndarray:
        fluxes = self.model.flux(self.pmap.expand(x))
        return np.concatenate([f[r.good] for f, r in zip(fluxes, self.regions)])

    def _approximate(self, x: np.ndarray, k: int, centre: Values) -> np.ndarray:
        """Flux for a derivative in the way of VPFIT: equal width changes, and no lines held from earlier fits."""
        moved = self.pmap.expand(x)
        self.pmap.equal_shift(k, centre, moved)
        presets = [r.preset for r in self.regions]
        for region in self.regions:
            region.preset = None
        try:
            fluxes = self.model.flux(moved)
        finally:
            for region, preset in zip(self.regions, presets):
                region.preset = preset
        return np.concatenate([f[r.good] for f, r in zip(fluxes, self.regions)])

    def chi2_of(self, flux: np.ndarray) -> float:
        return float((((self.data - flux) / self.rms) ** 2).sum())

    def jacobian(self, x: np.ndarray) -> np.ndarray:
        """Two-sided finite-difference derivatives of the model flux."""
        jac = np.empty((self.npix, len(x)))
        centre = self.pmap.expand(x)
        for k, step in enumerate(self.pmap.steps()):
            up, down = x.copy(), x.copy()
            up[k] += step
            down[k] -= step
            up, down = self.pmap.clip(up), self.pmap.clip(down)
            if self.setup.vpfitderivs:
                change = self._approximate(up, k, centre) - self._approximate(down, k, centre)
            else:
                change = self.predict(up) - self.predict(down)
            jac[:, k] = change / (up[k] - down[k])
        return jac

    def run(self, report: Report | None = None, max_iterations: int | None = None) -> FitResult:
        setup, pmap = self.setup, self.pmap
        x = pmap.start()
        self.model.choose_sampling(pmap.expand(x).b)
        flux = self.predict(x)
        chi2 = self.chi2_of(flux)
        dof = max(self.npix - len(x), 1)
        limit = setup.maxitn if max_iterations is None else max_iterations
        if report:
            report(0, chi2, dof, pmap.to_components(x))
        damping = 1e-3 if chi2 / dof > 2 else 0.0
        iteration = 0
        jac = None
        while iteration < limit and len(x):
            iteration += 1
            jac = self.jacobian(x)
            weighted = jac / self.rms[:, None]
            gradient = weighted.T @ ((self.data - flux) / self.rms)
            hessian = weighted.T @ weighted
            x_new, flux_new, chi2_new, damping = self._step(x, flux, chi2, hessian, gradient, damping)
            change = (chi2 - chi2_new) / max(chi2_new, 1e-30)
            x, flux, chi2 = x_new, flux_new, chi2_new
            if report:
                report(iteration, chi2, dof, pmap.to_components(x))
            thresholds = setup.chisqthres
            enough = thresholds[0] if chi2 / dof < thresholds[1] else thresholds[2]
            if (change < enough and iteration >= setup.minitn) or _stop_file("stop"):
                break
        return self._finish(x, flux, chi2, iteration)

    def _step(self, x, flux, chi2, hessian, gradient, damping):
        """One damped step, raising the damping until chi-squared does not increase."""
        scale = np.sqrt(np.maximum(np.diag(hessian), 1e-30))
        normal = hessian / np.outer(scale, scale)
        limits = self.pmap.max_steps()
        for _ in range(14):
            matrix = normal + np.eye(len(x)) * (damping + 1e-12)
            step = np.linalg.lstsq(matrix, gradient / scale, rcond=1e-13)[0] / scale
            trial = self.pmap.clip(x + np.clip(step, -limits, limits))
            trial_flux = self.predict(trial)
            trial_chi2 = self.chi2_of(trial_flux)
            if np.isfinite(trial_chi2) and trial_chi2 <= chi2:
                return trial, trial_flux, trial_chi2, 0.0 if damping < 1e-4 else damping / 10
            damping = max(damping * 10, 1e-3)
        return x, flux, chi2, damping

    def evaluate(self) -> FitResult:
        """Statistics and errors at the starting values, without fitting."""
        x = self.pmap.start()
        self.model.choose_sampling(self.pmap.expand(x).b)
        flux = self.predict(x)
        return self._finish(x, flux, self.chi2_of(flux), 0)

    def _finish(self, x: np.ndarray, flux: np.ndarray, chi2: float, iteration: int) -> FitResult:
        covariance = errors = None
        rescaled = not any(r.spec.has_rms for r in self.regions)
        dof = max(self.npix - len(x), 1)
        if len(x):
            weighted = self.jacobian(x) / self.err[:, None]
            hessian = weighted.T @ weighted
            scale = np.sqrt(np.maximum(np.diag(hessian), 1e-30))
            covariance = np.linalg.pinv(hessian / np.outer(scale, scale), rcond=1e-13) / np.outer(scale, scale)
            if rescaled:
                covariance = covariance * chi2 / dof
            errors = np.sqrt(np.maximum(np.diag(covariance), 0.0))
        result = FitResult(
            self.pmap.to_components(x, errors),
            x,
            self.pmap,
            self.model,
            chi2,
            self.npix,
            iteration,
            covariance,
            rescaled,
        )
        residual = (self.data - flux) / self.rms
        result.ks_prob = ks_normal(residual)[1]
        result.runs = runs_prob(residual)
        start = 0
        fluxes = self.model.flux(self.pmap.expand(x))
        for region, fit in zip(self.regions, fluxes):
            n = int(region.good.sum())
            part = residual[start : start + n]
            start += n
            chi = float((part**2).sum())
            good = region.good
            deviation, prob = ks_flux(region.data[good], fit[good], region.rms[good])
            result.regions.append(
                RegionStats(
                    float(region.wave[0]),
                    float(region.wave[-1]),
                    chi,
                    n,
                    chi2_prob(chi, n - len(x)),
                    chi2_prob(chi, n),
                    deviation,
                    prob,
                    fit,
                )
            )
        return result


def _stop_file(name: str) -> bool:
    """Consume a ``stop``-type request file, if the user has created one."""
    path = Path(name)
    if path.is_file():
        path.unlink()
        return True
    return False


def velocity_precision(region: Region, flux: np.ndarray) -> float:
    """Limiting velocity precision (km/s) of a region (Murphy, Webb & Flambaum)."""
    from .constants import C_KMS

    slope = np.gradient(flux, region.wave)
    good = region.good
    weight = ((slope * region.wave / region.rms) ** 2)[good].sum()
    return float(C_KMS / np.sqrt(weight)) if weight > 0 else np.inf


def resolution_pixels(region: Region) -> float:
    """Instrument sigma in data pixels near the middle of a region."""
    if region.resolution.is_pixel:
        kernel = region.resolution.kernel(region.centre)
        x = np.arange(len(kernel)) - len(kernel) // 2
        mean = (kernel * x).sum()
        return float(np.sqrt((kernel * (x - mean) ** 2).sum())) / region.nsub
    from .constants import C_KMS

    pixel = float(np.median(np.diff(region.wave) / region.wave[1:])) * C_KMS
    return float(region.resolution.fwhm_velocity(region.centre)) / FWHM_SIGMA / pixel
