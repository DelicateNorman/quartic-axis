"""Exploratory search of the full integral, followed by higher-order quadrature."""

import numpy as np
from scipy.optimize import minimize
from scipy.special import roots_legendre


def rules(m, angles):
    u, w = roots_legendre(m)
    u = (1 + u) * 0.5
    w = w * 0.5
    t = u / (1 - u)
    w = w / (1 - u) ** 2
    z = (np.sqrt(t)[:, None] * np.exp(2j * np.pi * np.arange(angles) / angles)).ravel()
    D = np.stack(
        [
            z * z,
            abs(z) ** 2,
            1j * abs(z) ** 2,
            np.conj(z * z),
            1j * np.conj(z * z),
            z,
            1j * z,
            np.conj(z),
            1j * np.conj(z),
            np.ones_like(z),
            1j * np.ones_like(z),
        ]
    )
    W = np.repeat(w, angles) / angles
    v = z * z * abs(z) ** 2

    def opt(a):
        r = v + a @ D
        d = 1 + 0.25 * abs(r) ** 2
        return -np.sum(W / d), 0.5 * (D @ (r.conj() * W / d**2)).real

    return opt


def main():
    f = rules(80, 40)
    refined = rules(164, 96)
    p = np.r_[-2.454587219064242, np.zeros(10)]
    best = -refined(p)[0]
    print("axis", best)
    J = np.array(
        [
            (refined(p + 0.00005 * e)[1] - refined(p - 0.00005 * e)[1]) / 0.0001
            for e in np.eye(11)
        ]
    )
    print("minus Hessian", np.linalg.eigvalsh(J))
    assert 0.15 < np.linalg.eigvalsh(J)[0] < 0.16
    rng = np.random.default_rng(2111)
    m = []
    for scale in (0.28, 1.0, 3.0, 8.0):
        points = []
        for i in range(24):
            v = scale * rng.normal(size=11) + (p if i % 2 else 0)
            if i % 4 == 1:
                v[5:9] = 0
            if i % 4 == 2:
                v[1:5] = 0
            if i % 4 == 3:
                v[5:] = 0
            r = minimize(
                f, v, method="BFGS", jac=True, options={"maxiter": 130, "gtol": 2.0e-7}
            )
            points.append(r.x)
        out = np.array([(-refined(y)[0], np.linalg.norm(y - p)) for y in points])
        print(
            "scale",
            scale,
            "endpoints",
            len(out),
            "near axis",
            np.sum(out[:, 1] < 0.01),
            "best",
            out[:, 0].max(),
            flush=True,
        )
        m.extend(out.tolist())
    far = [a for a, r in m if r >= 0.01]
    print("outside .01", len(far), "best", max(far, default=None))
    print("apparent improvements >1e-6", sum(a > best + 1e-6 for a, r in m))


if __name__ == "__main__":
    main()
