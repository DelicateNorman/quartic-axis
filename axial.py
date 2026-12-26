"""Reproducible ball bounds for the axial optimum and its full second variation."""

from flint import arb as R, acb as C, ctx


def data(b):
    h = C(-(b**2) / 4, 2).sqrt()
    F = C(0, 2) / h * (R.pi() / 2 + (b / (2 * h)).atan())
    return F.real, F.imag, ((C(0, 4) + b * F) / C(-(b**2), 8)).real


def main():
    ctx.prec = 270
    lo = R(2)
    hi = R(3)
    assert data(lo)[2] > 0 and data(hi)[2] < 0
    for _ in range(145):
        b = (lo + hi) / 2
        d = data(b)[2]
        if d > 0:
            lo = b
        else:
            assert d < 0
            hi = b
    b = lo.union(hi)
    a, B, d = data(b)
    D = 64 + b**4
    assert d.contains(0)
    assert (8 * b * B + 32 - b**3 * a).contains(0)
    r0 = (3 * a * b**4 + 288 * a - 16 * b) / (16 * D)
    r1 = b * r0 / 2 + R.pi() / 16
    r2 = b * r1 - (48 * a * b**3 + 512) / (32 * b * D)
    det = r0 * r2 - r1**2
    curvature = -(3 * b * b * a + 32 / b) / D
    for label, num in zip(
        ["b", "value", "curvature", "R0", "R1", "R2", "det"],
        [b, a, curvature, r0, r1, r2, det],
    ):
        print(label, num.str(22))
    assert R("2.4545") < b < R("2.4547") and R("2.74203") < a < R("2.74205")
    assert (
        r0 > R(".65")
        and r1 > R(".99")
        and r2 > R("2.13")
        and det > R(".40")
        and curvature < R("-.62")
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
