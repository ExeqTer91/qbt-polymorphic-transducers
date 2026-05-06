"""
orientation_grid.py — Fibonacci sphere orientation grid.

The Fibonacci sphere is deterministic given n_orientations.
No randomization is added. If perturbation is needed in future,
fix and log the random seed (addendum item 12).

Generation method: sunflower/Fibonacci spiral on sphere.
    phi_k = 2*pi*k / golden_ratio
    cos(theta_k) = 1 - (2k+1)/n_orientations
"""

import numpy as np

GOLDEN_RATIO = (1.0 + np.sqrt(5.0)) / 2.0


def fibonacci_sphere(n: int) -> np.ndarray:
    """
    Return (n, 3) array of unit vectors distributed on the sphere.

    Parameters
    ----------
    n : number of orientations

    Returns
    -------
    pts : (n, 3) float64 array, columns = (x, y, z) = (sin θ cos φ, sin θ sin φ, cos θ)
    """
    k = np.arange(n, dtype=float)
    cos_theta = 1.0 - (2.0 * k + 1.0) / n
    sin_theta = np.sqrt(np.maximum(0.0, 1.0 - cos_theta**2))
    phi = 2.0 * np.pi * k / GOLDEN_RATIO

    x = sin_theta * np.cos(phi)
    y = sin_theta * np.sin(phi)
    z = cos_theta

    pts = np.column_stack([x, y, z])
    norms = np.linalg.norm(pts, axis=1)
    assert np.allclose(norms, 1.0, atol=1e-12), "Fibonacci points not on unit sphere"
    return pts


def fibonacci_angles(n: int) -> tuple:
    """
    Return (theta, phi) arrays for Fibonacci sphere grid.

    Returns
    -------
    theta : (n,) polar angle in [0, pi]
    phi   : (n,) azimuthal angle in [0, 2*pi)
    """
    k = np.arange(n, dtype=float)
    cos_theta = 1.0 - (2.0 * k + 1.0) / n
    theta = np.arccos(np.clip(cos_theta, -1.0, 1.0))
    phi = (2.0 * np.pi * k / GOLDEN_RATIO) % (2.0 * np.pi)
    return theta, phi


def legacy_meridian_grid(n: int = 9) -> tuple:
    """
    Old v2 meridian grid: theta in [0, pi], phi = 0.
    Used only in legacy mode for v2/v3 comparison.
    """
    theta = np.linspace(0.0, np.pi, n)
    phi = np.zeros(n)
    return theta, phi


def log_grid_info(n: int, label: str = "v3") -> dict:
    """Return loggable metadata for the orientation grid."""
    return {
        'label': label,
        'n_orientations': n,
        'method': 'Fibonacci sphere (sunflower spiral, deterministic)',
        'golden_ratio': GOLDEN_RATIO,
        'random_seed': None,
    }
