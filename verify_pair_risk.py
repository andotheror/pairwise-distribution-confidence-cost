#!/usr/bin/env python3
"""Independent numerical checks for the pairwise trajectory theorem."""

import math

import numpy as np


def kernel(p):
    n = len(p)
    transition = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j and p[i] + p[j] > 0:
                transition[i, j] = p[j] / ((n - 1) * (p[i] + p[j]))
        transition[i, i] = 1.0 - transition[i].sum()
    return transition


def hminus_diagonal(p):
    """Return the coordinate diagonals of the exact Green function."""
    transition = kernel(p)
    n = len(p)
    fundamental = np.linalg.inv(
        np.eye(n) - transition + np.ones((n, 1)) @ p[None, :]
    )
    answer = np.empty(n)
    for i in range(n):
        centered = np.eye(n)[i] - p[i]
        answer[i] = np.dot(p * centered, fundamental @ centered)
    return answer


def comparison_profile_bound(p):
    """Evaluate the explicit capped-mass comparison formula."""
    order = np.argsort(-p)
    sorted_p = p[order]
    n = len(p)
    capped = np.array(
        [(k + 1) * sorted_p[k] + sorted_p[k + 1 :].sum() for k in range(n)]
    )
    energy = np.zeros(n)
    parts = np.zeros((n, 3))
    for index in range(n):
        i = index + 1
        if i > 2:
            ks = np.arange(2, i)
            mass = capped[ks - 1]
            parts[index, 0] = np.sum(
                (1 - mass) ** 2 / (ks * (ks - 1) * mass)
            )
        if i > 1:
            mass = capped[index]
            parts[index, 1] = (i - mass) ** 2 / (i * (i - 1) * mass)
        if i < n:
            ks = np.arange(i + 1, n + 1)
            mass = capped[ks - 1]
            parts[index, 2] = np.sum(mass / (ks * (ks - 1)))
        energy[index] = n * sorted_p[index] ** 2 * parts[index].sum()
    answer = np.zeros(n)
    answer[order] = energy
    return answer, parts


def min_graph_green(p):
    """Direct pseudoinverse check of the comparison Green function."""
    n = len(p)
    laplacian = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            conductance = min(p[i], p[j]) / n
            laplacian[i, i] += conductance
            laplacian[j, j] += conductance
            laplacian[i, j] -= conductance
            laplacian[j, i] -= conductance
    inverse = np.linalg.pinv(laplacian, rcond=1e-12)
    answer = np.zeros(n)
    for i in range(n):
        source = p[i] * (np.eye(n)[i] - p)
        answer[i] = source @ inverse @ source
    return answer


def bernoulli_kl(x, y):
    return x * math.log(x / y) + (1 - x) * math.log((1 - x) / (1 - y))


def stationary_coordinate_mse(p, horizon):
    P = kernel(p)
    n = len(p)
    answer = np.zeros(n)
    power = np.eye(n)
    for lag in range(horizon):
        weight = horizon if lag == 0 else 2 * (horizon - lag)
        for i in range(n):
            f = np.eye(n)[i] - p[i]
            answer[i] += weight * np.dot(p * f, power @ f)
        power = power @ P
    return answer / horizon**2


def check_profile(p):
    n = len(p)
    P = kernel(p)
    sym = np.sqrt(p)[:, None] * P / np.sqrt(p)[None, :]
    eigenvalues = np.linalg.eigvalsh((sym + sym.T) / 2)
    assert eigenvalues[0] >= -2e-10, eigenvalues[0]
    assert eigenvalues[-1] <= 1 + 2e-10, eigenvalues[-1]

    h = hminus_diagonal(p)
    comparison, parts = comparison_profile_bound(p)
    direct = min_graph_green(p)
    assert np.allclose(comparison, direct, rtol=2e-7, atol=2e-9)
    assert np.all(h <= 2 * comparison + 2e-8)

    order = np.argsort(-p)
    ps = p[order]
    component_sums = np.sum(ps[:, None] * np.sqrt(parts), axis=0)
    assert component_sums[0] <= 1 + 1e-10
    assert component_sums[1] <= 2 * math.sqrt(2) + 1e-10
    assert component_sums[2] <= 1 + 1e-10

    for horizon in (1, 2, 5, 20, 100):
        mse = stationary_coordinate_mse(p, horizon)
        assert np.all(mse <= 2 * h / horizon + 2e-9)
        tv_upper = 0.5 * np.sqrt(np.maximum(mse, 0)).sum()
        theorem_upper = (2 + 2 * math.sqrt(2)) * math.sqrt(n / horizon)
        assert tv_upper <= theorem_upper + 1e-9


def check_lower_bound_channel():
    worst_ratio = 0.0
    for n in range(4, 257):
        for eps in np.geomspace(1e-5, 1 / 16, 80):
            a0 = 0.5 - 2 * eps
            a1 = 0.5 + 2 * eps
            r0 = (1 - a0) / (1 + (n - 2) * a0)
            r1 = (1 - a1) / (1 + (n - 2) * a1)
            kl = bernoulli_kl(r0, r1)
            worst_ratio = max(worst_ratio, kl * n / eps**2)
    # The analytic proof uses a deliberately loose universal constant.
    assert worst_ratio < 200
    return worst_ratio


def main():
    rng = np.random.default_rng(20260730)
    checked = 0
    for n in range(2, 41):
        candidates = [np.ones(n) / n]
        for delta in (1e-5, 1e-3, 0.03, 0.3, 0.7):
            p = np.full(n, delta / (n - 1))
            p[0] = 1 - delta
            candidates.append(p)
        for slope in (-3.0, -1.0, 0.3, 1.0, 3.0):
            p = np.exp(slope * np.linspace(-1, 1, n))
            candidates.append(p / p.sum())
        for alpha in (0.05, 0.2, 1.0, 5.0, 50.0):
            for p in rng.dirichlet(np.full(n, alpha), size=3):
                p = np.maximum(p, 1e-10)
                candidates.append(p / p.sum())
        for p in candidates:
            check_profile(p)
            checked += 1
    ratio = check_lower_bound_channel()
    print(f"checked {checked} mass profiles")
    print(f"worst normalized two-point KL: {ratio:.6f}")
    print("all trajectory-theorem checks passed")


if __name__ == "__main__":
    main()
