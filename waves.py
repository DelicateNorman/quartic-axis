"""Diagnostic: full Voigt tensors and three polarizations versus the limiting integral."""

import numpy as np
from scipy.special import roots_legendre


def tensor(k, p):
    a = p[0]
    b, c, d, e, f = [p[j] + 1j * p[j + 1] for j in (1, 3, 5, 7, 9)]
    H = np.diag([4.0, 4.0, 5.0, 2.0, 2.0, 1.0])

    def put(i, j, x):
        H[i - 1, j - 1] += x
        H[j - 1, i - 1] = H[i - 1, j - 1]

    put(1, 2, 2)
    put(1, 3, 1)
    put(2, 3, 1)
    u = k**0.5
    put(1, 1, u * (a + b.real + c.real))
    put(2, 2, u * (a - b.real + c.real))
    put(1, 2, u * (a - c.real))
    put(1, 6, u * (b.imag + c.imag) / 2)
    put(2, 6, u * (b.imag - c.imag) / 2)
    slope = d + e
    m = 1j * (d - e)
    v = k**0.75 / 2
    put(1, 5, v * slope.real)
    put(2, 4, -v * m.real)
    put(1, 4, v * slope.imag)
    put(2, 5, v * m.imag)
    put(5, 5, k * f.real / 2)
    put(4, 4, -k * f.real / 2)
    put(4, 5, k * f.imag / 2)
    assert np.linalg.eigvalsh(H)[0] > 0
    return H


def sample(n, p, radial=155, angles=64):
    x, w = roots_legendre(radial)
    t = (1 + x) / (1 - x)
    z = np.sqrt(t[:, None]) * np.exp(2j * np.pi * np.arange(angles) / angles)
    k = 10.0 ** (-n)
    H = tensor(k, p)
    r = k**0.25 * z.ravel()
    xyz = np.column_stack((r.real, r.imag, np.ones(len(r))))
    xyz /= np.linalg.norm(xyz, axis=1, keepdims=True)
    E = np.eye(3)
    B = np.stack(
        [
            xyz[:, i, None] * E[j] + (i != j) * xyz[:, j, None] * E[i]
            for i, j in [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
        ],
        axis=1,
    )
    G = B.transpose(0, 2, 1) @ H @ B
    J = 1j * np.cross(xyz[:, None, :], E).transpose(0, 2, 1)
    ev, U = np.linalg.eigh(G + k * J)
    assert ev.min() > 0
    h = np.sum(U.conj() * (J @ U), axis=1).real
    assert np.max(abs(h.sum(axis=1))) < 2e-13
    v = (h * h).sum(axis=1).reshape(z.shape).mean(axis=1)
    return np.dot(w / (1 - x) ** 2, v / (1 + k**0.5 * t) ** 1.5)


def limit(p):
    x, w = roots_legendre(260)
    t = (1 + x) / (1 - x)
    z = np.sqrt(t[:, None]) * np.exp(2j * np.pi * np.arange(180) / 180)
    V = np.stack(
        [
            z * z,
            t[:, None] + 0 * z,
            1j * t[:, None] + 0 * z,
            z.conj() ** 2,
            1j * z.conj() ** 2,
            z,
            1j * z,
            z.conj(),
            1j * z.conj(),
            1 + 0 * z,
            1j + 0 * z,
        ]
    )
    r = z * z * t[:, None] + np.einsum("i,ijk->jk", p, V)
    return np.dot(2 * w / (1 - x) ** 2, (1 / (1 + 0.25 * abs(r) ** 2)).mean(axis=1))


def main():
    p = np.zeros(11)
    for x in [
        p,
        np.r_[-2.454587219, p[1:]],
        np.array([-1, 0.22, -0.31, 0.28, 0.34, 0.8, 0.25, -0.56, 0.3, 0.73, -0.32]),
    ]:
        y = limit(x)
        s = [sample(n, x) for n in (3, 5, 7, 9)]
        print(
            "polarizations", *[f"{v:.9f}" for v in s], "limit", f"{y:.10f}", flush=True
        )
        assert abs(y - s[-1]) < 0.001


if __name__ == "__main__":
    main()
