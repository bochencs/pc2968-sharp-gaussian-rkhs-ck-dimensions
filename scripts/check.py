"""Numerical checks of PC-2968 kernel normalizations and the outer contour."""

from math import log, pi

import numpy as np
from scipy.special import roots_laguerre


def circle(radius):
    # Midpoint quadrature in the difference of the two angular variables.
    count = 128 * radius
    difference = (np.arange(count) + 0.5) * (2 * pi / count)
    weight = 2 * (1 - difference / (2 * pi)) / count
    sphere = np.sinc(2 * radius * np.sin(difference / 2) / pi)
    line = np.sinc(radius * difference / pi)
    hs = np.sqrt(weight @ np.square(sphere - line))
    defect = 1 - 2 * radius * (weight @ np.square(line))
    assert 0 < defect < log(radius) / radius
    return hs * radius ** (2 / 3), radius * defect / log(radius)


def outer_contour(degree, epsilon, log_log_radius):
    angles = np.arange(4096) * (2 * pi / 4096)
    cos2, sin2 = np.cos(angles) ** 2, np.sin(angles) ** 2
    weight = (cos2**degree + sin2**degree) / 2
    base = log(4 / epsilon**2)
    log_weight = np.log(weight) + degree * log(2)
    constant = base + log_weight.mean()
    if degree < 2:
        np.testing.assert_allclose(constant, base, atol=1e-13, rtol=0)
    if degree == 2:
        # w_2=(3+cos(4 theta))/8 and its log mean is elementary.
        exact = base + log(4) + log((3 + np.sqrt(8)) / 16)
        np.testing.assert_allclose(constant, exact, atol=1e-13, rtol=0)

    # Solve the log contour and enforce the tail equation by the polynomial p_k.
    level = log_log_radius
    radius = np.full_like(weight, level)
    for _ in range(30):
        ratio = np.ones_like(weight)
        for j in range(1, degree + 1):
            ratio = 1 + j * ratio / radius
        negative_log_h = level + base + log(ratio.mean())
        radius = negative_log_h + log_weight + degree * np.log(radius)
    assert np.all(radius > degree)
    np.testing.assert_allclose(
        radius - log_weight - degree * np.log(radius), negative_log_h,
        atol=5e-11, rtol=0,
    )
    # Integrate the shifted exponential tails independently by Gauss-Laguerre.
    nodes, weights = roots_laguerre(10)
    radial_tail = np.exp(level - radius) * (
        (2 * (radius[:, None] + nodes)) ** degree @ weights
    )
    moments = [
        np.mean(cos2**j * sin2 ** (degree - j) * radial_tail)
        for j in range(degree + 1)
    ]
    expected = epsilon**2 / 4
    np.testing.assert_allclose(
        [moments[0], moments[-1], max(moments)], expected, atol=2e-11, rtol=0,
    )
    expansion = (
        level + degree * log(level) + constant
        + degree * (degree * log(level) + constant + 1) / level
    )
    return constant, radius.mean(), abs(radius.mean() - expansion)


if __name__ == "__main__":
    for radius in (64, 256, 1024, 4096):
        print("circle", radius, *[f"{v:.9g}" for v in circle(radius)])
    for degree in (0, 1, 2, 4, 8):
        errors = []
        for log_log_radius in (100, 1000, 10000):
            constant, mean, error = outer_contour(degree, 0.5, log_log_radius)
            errors.append(error)
            print("contour", degree, log_log_radius,
                  f"{constant:.10f} {mean:.10f} {error:.6g}")
        if degree:
            assert errors[2] < errors[1] / 10 < errors[0] / 100
