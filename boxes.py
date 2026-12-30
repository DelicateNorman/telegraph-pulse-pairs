"""Uniform solution of the stationary pair equations around prescribed prices."""

from flint import arb, acb, arb_mat
from verify import check, require

TARGETS = [
    (".4", "1.5", ".63", ".93", ".6039698801008234", ".5044544174113662"),
    (".2", "1.2", ".57", ".85", ".9035306968557208", ".7046755092448586"),
    (".3", ".7", ".8", ".9", "1.5513136585259855", ".97451822364871"),
    (".5", "1", ".73", ".85", "1.2111795630015678", ".9040830052423323"),
]


def jet(eta, v, a, b):
    z = acb(1 - v * v, 2 * eta * v).sqrt()
    w = z.conjugate()
    c = (z * a).cosh()
    s = (z * a).sinh() / z
    d = (w * b).cosh()
    t = (w * b).sinh() / w
    k = 1 + v * v
    h = c * d + k * s * t
    ha = z * z * s * d + k * c * t
    hb = w * w * t * c + k * s * d
    hab = z * z * w * w * s * t + k * c * d
    require(h.real > 1 and (h * h - 1).real > 0)
    root = (h * h - 1).sqrt()
    require(abs(h + root) > 1)

    def second(i, j, ij):
        return (ij / root - h * i * j / root**3).real

    aa = second(ha, ha, z * z * h)
    ab = second(ha, hb, hab)
    bb = second(hb, hb, w * w * h)
    return arb_mat([[(ha / root).real], [(hb / root).real]]), arb_mat(
        [[aa, ab], [ab, bb]]
    )


def cover(params, R="1e-10", eps="1e-12"):
    eta, v, p, q, a, b = map(arb, params)
    r = arb(R)
    unit = arb_mat([[1, 0], [0, 1]])
    target = arb_mat([[p + arb(0, eps)], [q + arb(0, eps)]])
    x = a + arb(0, R)
    y = b + arb(0, R)
    require(x > 0 and y > 0)
    grad, J = jet(eta, v, a, b)
    C = J.inv()
    _, D = jet(eta, v, x, y)
    delta = C * (grad - target)
    E = unit - C * D
    for i in range(2):
        require(abs(delta[i, 0]) + r * (abs(E[i, 0]) + abs(E[i, 1])) < r)
    print("targets", params[2:4], "times", params[4:])
    return check((eta, v, x, y))


if __name__ == "__main__":
    print("total", sum(cover(row) for row in TARGETS))
    for row in TARGETS:
        try:
            cover(row, eps=".1")
        except ValueError:
            continue
        raise ArithmeticError("oversized target accepted")
    print("rejected oversized targets", len(TARGETS))
