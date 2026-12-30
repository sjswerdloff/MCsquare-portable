"""From maps of the beam behind a slab to the central multiple-scattering angle, as Verbeek et al. (2021) define it."""

import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf

Z_MEASURE = 81.0  # cm, detector plane of the paper, from the upstream face of the slab


def pixel_gauss(edges: np.ndarray, centre: float, sigma: float) -> np.ndarray:
    """Integral of a normal distribution over each pixel: the size of the pixel then needs no correction."""
    return 0.5 * np.diff(erf((edges - centre) / (np.sqrt(2) * sigma)))


def fit_map(m: np.ndarray, dx: float, sigma_guess: float, cut: float, profile: bool = False) -> tuple[float, float, float]:
    """Fits a round 2D Gaussian to the pixels within cut x sigma of the axis. Returns sigma and the centre (cm).

    Weights: the expected variance of a pixel is proportional to its expected content.
    profile: weights 1/r instead, so that every radius counts the same. That is the plain least-squares fit of a
    Gaussian to a profile through the axis, which is what the paper does, but it uses all the pixels.
    """
    n = m.shape[0]
    edges = (np.arange(n + 1) - n / 2) * dx
    mid = 0.5 * (edges[1:] + edges[:-1])
    r = np.hypot(mid[:, None], mid[None, :])
    total = m.sum()
    sigma, cx, cz = sigma_guess, 0.0, 0.0
    for _ in range(25):
        use = r <= max(cut * sigma, 1.5 * dx)
        expected = np.outer(pixel_gauss(edges, cz, sigma), pixel_gauss(edges, cx, sigma))
        w = 1 / np.sqrt(np.maximum(r[use], 0.5 * dx)) / expected.max() if profile else 1 / np.sqrt(np.maximum(expected[use], 1e-12))

        def miss(p: np.ndarray, use: np.ndarray = use, w: np.ndarray = w) -> np.ndarray:
            model = p[0] * np.outer(pixel_gauss(edges, p[3], abs(p[1])), pixel_gauss(edges, p[2], abs(p[1])))
            return (model[use] - m[use] / total) * w

        p = least_squares(miss, [1.0, sigma, cx, cz], x_scale=[1, sigma, sigma, sigma], xtol=1e-10, ftol=1e-12, gtol=None).x
        new = abs(p[1])
        done = abs(new - sigma) < 1e-5 * sigma
        sigma, cx, cz = new, p[2], p[3]
        if done:
            break
    return float(sigma), float(cx), float(cz)


def angles(z: np.ndarray, sigma2: np.ndarray, t: float, sigma2_measured: float | None = None) -> dict[str, float]:
    """Two angles (mrad) from sigma^2 at several depths z (cm) behind a slab of thickness t.

    exit: sigma^2(L) = A L^2 + 2 C L + S, with L from the downstream face; the angle is sqrt(A).
    paper: the paper's definition at its detector plane, z = 81 cm. The virtual point source lies sigma^2 / C(z) before
      the plane, C(z) being half the slope of sigma^2 (Eq. 7); the profile there is turned into a function of the angle
      with the inverse-square factor (Eqs. 8, 9) and fitted with a Gaussian (Eq. 10).
    sigma2_measured: if given, the width at 81 cm to use with the virtual source found from z and sigma2.
    """
    x = z - t
    w = 1 / sigma2
    m = np.stack([x**2, 2 * x, np.ones_like(x)], axis=1)
    a, c, s = np.linalg.lstsq(m * w[:, None], sigma2 * w, rcond=None)[0]
    lm = Z_MEASURE - t
    at_plane = a * lm**2 + 2 * c * lm + s
    z_vps = at_plane / (a * lm + c)
    sig = np.sqrt(at_plane if sigma2_measured is None else sigma2_measured)
    r = np.linspace(-3 * sig, 3 * sig, 601)
    theta = np.arctan(r / z_vps)
    f = (1 + (r / z_vps) ** 2) * np.exp(-(r**2) / (2 * sig**2))
    p = least_squares(lambda q: q[0] * np.exp(-(theta**2) / (2 * (q[1] * sig / z_vps) ** 2)) - f, [1.0, 1.0]).x
    return {
        "exit": 1e3 * float(np.sqrt(a)),
        "paper": 1e3 * float(abs(p[1]) * sig / z_vps),
        "z_vps": float(z_vps),
        "fit_worst": float(np.max(np.abs(m @ np.array([a, c, s]) / sigma2 - 1))),
    }


def synthetic(
    theta_mrad: float, t: float, z: np.ndarray, dx: float, n: int, protons: int, seed: int, cut: float, profile: bool
) -> np.ndarray:
    """sigma^2 at each depth from protons drawn with a known angle, through the same pixels and the same fit.

    Position and direction at the exit have the correlation of a slab that scatters evenly over its depth:
    <angle^2> = A, <angle x> = A t / 2, <x^2> = A t^2 / 3.
    """
    rng = np.random.default_rng(seed)
    a = theta_mrad * 1e-3
    out = []
    direction = rng.normal(0, a, (2, protons))
    place = direction * t / 2 + rng.normal(0, a * t / np.sqrt(12), (2, protons))
    edges = (np.arange(n + 1) - n / 2) * dx
    for zi in z:
        x, y = place + direction * (zi - t)
        m = np.histogram2d(x, y, bins=[edges, edges])[0]
        out.append(fit_map(m, dx, a * (zi - t / 2) * 1.1, cut, profile)[0] ** 2)
    return np.array(out)
