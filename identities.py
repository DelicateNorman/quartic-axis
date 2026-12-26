"""Symbolic checks: Voigt expansion and second-variation integrals."""

import sympy as sp


def verify():
    x, y = sp.symbols("x y", real=True)
    A, B, C, D, E, F, G, H, J, K, L = sp.symbols("A B C D E F G H J K L", real=True)
    V = sp.Matrix([[x, 0, 0], [0, y, 0], [0, 0, 1], [0, 1, y], [1, 0, x], [y, x, 0]])
    c = sp.Matrix(
        [
            [A + B + D, A - D, 0, G / 2, F / 2, (C + E) / 2],
            [A - D, A - B + D, 0, -H / 2, J / 2, (C - E) / 2],
            [0, 0, 0, 0, 0, 0],
            [G / 2, -H / 2, 0, -K / 2, L / 2, 0],
            [F / 2, J / 2, 0, L / 2, K / 2, 0],
            [(C + E) / 2, (C - E) / 2, 0, 0, 0, 0],
        ]
    )
    dx = F + sp.I * G
    dy = H + sp.I * J
    M = V.T * c * V
    z = x + sp.I * y
    assert (
        sp.expand(
            M[0, 0]
            - M[1, 1]
            + 2 * sp.I * M[0, 1]
            - (
                A * z**2
                + (B + sp.I * C) * z * sp.conjugate(z)
                + (D + sp.I * E) * sp.conjugate(z) ** 2
                + dx * x
                + dy * y
                + K
                + sp.I * L
            )
        )
        == 0
    )
    print("Voigt map verified")
    a, b = sp.symbols("A b", positive=True)
    J0 = 3 * a / 4
    J1 = (sp.pi / 2 + b * J0) / 2
    J2 = b * J1 - 2 / b
    K = sp.symbols("k:7")
    eq = [
        2 * K[j + 3] - 3 * b * K[j + 2] + b * b * K[j + 1] - v
        for j, v in enumerate([1, J0, 2 * J1, 3 * J2])
    ]
    eq += [
        K[j + 4] - 2 * b * K[j + 3] + b * b * K[j + 2] - 4 * (v - K[j])
        for j, v in enumerate([J0, J1, J2])
    ]
    sol = sp.solve(eq, K, dict=True)[0]
    r = [sp.factor(sol[K[j]] - v / 2) for j, v in enumerate([J0, J1, J2])]
    assert sp.factor(r[0] - (3 * a * b**4 + 288 * a - 16 * b) / (16 * (64 + b**4))) == 0
    assert sp.factor(r[1] - b * r[0] / 2 - sp.pi / 16) == 0
    assert (
        sp.factor(r[2] - b * r[1] + (48 * a * b**3 + 512) / (32 * b * (64 + b**4))) == 0
    )
    print("Integrated moment identities verified")


if __name__ == "__main__":
    verify()
