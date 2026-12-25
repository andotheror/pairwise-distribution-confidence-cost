#!/usr/bin/env python3
"""Independent numerical checks for the bounded-menu minimax theorem."""

import itertools
import math

import numpy as np


def menu_kernel(p, menu_size):
    """Return the transition kernel of the uniform menu-winner chain."""
    n = len(p)
    transition = np.zeros((n, n))
    normalizer = math.comb(n - 1, menu_size - 1)
    for i in range(n):
        others = [j for j in range(n) if j != i]
        for proposal in itertools.combinations(others, menu_size - 1):
            menu = (i,) + proposal
            mass = sum(p[j] for j in menu)
            if mass == 0:
                transition[i, list(menu)] += 1 / (menu_size * normalizer)
            else:
                transition[i, list(menu)] += p[list(menu)] / (mass * normalizer)
    return transition


def symmetrize(transition, p):
    return np.sqrt(p)[:, None] * transition / np.sqrt(p)[None, :]


def green_diagonal(transition, p):
    """Return centered-coordinate diagonals of the Green operator."""
    n = len(p)
    fundamental = np.linalg.inv(
        np.eye(n) - transition + np.ones((n, 1)) @ p[None, :]
    )
    answer = np.empty(n)
    for i in range(n):
        centered = np.eye(n)[i] - p[i]
        answer[i] = np.dot(p * centered, fundamental @ centered)
    return answer


def stationary_coordinate_mse(transition, p, horizon):
    n = len(p)
    answer = np.zeros(n)
    power = np.eye(n)
    for lag in range(horizon):
        weight = horizon if lag == 0 else 2 * (horizon - lag)
        for i in range(n):
            centered = np.eye(n)[i] - p[i]
            answer[i] += weight * np.dot(p * centered, power @ centered)
        power = power @ transition
    return answer / horizon**2


def check_profile(p):
    n = len(p)
    kernels = [None, None] + [menu_kernel(p, k) for k in range(2, n + 1)]
    pair_green = green_diagonal(kernels[2], p)

    for k in range(2, n + 1):
        transition = kernels[k]
        sym = (symmetrize(transition, p) + symmetrize(transition, p).T) / 2
        eigenvalues = np.linalg.eigvalsh(sym)
        assert np.allclose(p @ transition, p, rtol=2e-9, atol=2e-10)
        assert np.allclose(transition.sum(axis=1), 1, rtol=2e-9, atol=2e-10)
        assert eigenvalues[0] >= -2e-9, (n, k, eigenvalues[0])
        assert eigenvalues[-1] <= 1 + 2e-9, (n, k, eigenvalues[-1])

        alpha = (k - 1) / (n - 1)
        assert np.all(transition >= alpha * p[None, :] - 2e-10)
        residual = (transition - alpha * np.ones((n, 1)) @ p[None, :]) / (
            1 - alpha
        ) if alpha < 1 else np.ones((n, 1)) @ p[None, :]
        if alpha < 1:
            assert np.all(residual >= -2e-9)
            assert np.allclose(residual.sum(axis=1), 1, atol=2e-9)
            assert np.allclose(p @ residual, p, atol=2e-9)

        current_green = green_diagonal(transition, p)
        assert np.all(current_green <= pair_green + 2e-8), (
            n,
            k,
            np.max(current_green - pair_green),
        )
        for horizon in (1, 2, 5, 20):
            mse = stationary_coordinate_mse(transition, p, horizon)
            assert np.all(mse <= 2 * current_green / horizon + 2e-8)

        if k < n:
            next_sym = symmetrize(kernels[k + 1], p)
            difference = (sym - next_sym + (sym - next_sym).T) / 2
            assert np.linalg.eigvalsh(difference)[0] >= -3e-9, (
                n,
                k,
                np.linalg.eigvalsh(difference)[0],
            )


def bernoulli_kl(x, y):
    return x * math.log(x / y) + (1 - x) * math.log((1 - x) / (1 - y))


def check_bounded_menu_channel():
    worst_ratio = 0.0
    for n in range(4, 129):
        for eps in np.geomspace(1e-5, 1 / 16, 50):
            a0 = 0.5 - 2 * eps
            a1 = 0.5 + 2 * eps
            for light_count in {1, min(2, n - 1), max(1, (n - 1) // 2), n - 1}:
                r0 = light_count * (1 - a0) / (
                    (n - 1) * a0 + light_count * (1 - a0)
                )
                r1 = light_count * (1 - a1) / (
                    (n - 1) * a1 + light_count * (1 - a1)
                )
                ratio = bernoulli_kl(r0, r1) * n / (light_count * eps**2)
                worst_ratio = max(worst_ratio, ratio)
    assert worst_ratio < 200
    return worst_ratio


def main():
    rng = np.random.default_rng(20260730)
    checked = 0
    for n in range(2, 11):
        candidates = [np.ones(n) / n]
        for heavy_mass in (0.1, 0.3, 0.7, 0.95, 1 - 1e-6):
            if n == 2 and heavy_mass < 0.5:
                continue
            p = np.full(n, (1 - heavy_mass) / (n - 1))
            p[0] = heavy_mass
            candidates.append(p)
        for slope in (-5.0, -2.0, 2.0, 5.0):
            p = np.exp(slope * np.linspace(-1, 1, n))
            candidates.append(p / p.sum())
        for concentration in (0.1, 1.0, 10.0):
            for p in rng.dirichlet(np.full(n, concentration), size=3):
                p = np.maximum(p, 1e-9)
                candidates.append(p / p.sum())
        for p in candidates:
            check_profile(p)
            checked += 1

    ratio = check_bounded_menu_channel()
    print(f"checked {checked} mass profiles across every menu size")
    print(f"worst normalized bounded-menu KL: {ratio:.6f}")
    print("all bounded-menu theorem checks passed")


if __name__ == "__main__":
    main()
