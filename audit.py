"""Independent numerical checks from the two physical generators."""

from mpmath import mp
from verify import CASES, make
from boxes import TARGETS


def gain(eta, v):
    def generator(y):
        return mp.matrix(
            [[eta - 1 + 1j * v * y, 1 + eta], [1 - eta, -1 - eta - 1j * v * y]]
        )

    A, B = generator(1), generator(-1)

    def product(a, b):
        P = mp.expm(b * B) * mp.expm(a * A)
        eig = mp.eig(P, left=False, right=False)
        return a + b + mp.log(max(map(abs, eig)))

    return product


def require(q):
    if not q:
        raise ArithmeticError("audit mismatch")


def direct():
    for case in CASES:
        eta, v, a, b = map(mp.mpf, case)
        g = gain(eta, v)
        p = mp.diff(g, (a, b), (1, 0))
        q = mp.diff(g, (a, b), (0, 1))
        f = g(a, b) - p * a - q * b
        _, margin, forms = make(case)
        values = [p, q, f]
        arb_values = [forms[0][4], forms[1][4], 2 * margin]
        errors = [
            abs(x - mp.mpf(y.mid().str(70, radius=False)))
            for x, y in zip(values, arb_values)
        ]
        require(max(errors) < mp.mpf("1e-48"))
        print("raw", case, "p q 2d", *[mp.nstr(x, 23) for x in values])


def prescribed():
    for case in TARGETS:
        eta, v, p, q, a0, b0 = map(mp.mpf, case)
        g = gain(eta, v)

        def equations(a, b):
            return mp.diff(g, (a, b), (1, 0)) - p, mp.diff(g, (a, b), (0, 1)) - q

        a, b = mp.findroot(equations, (a0, b0))
        require(max(abs(a - a0), abs(b - b0)) < mp.mpf("1e-14"))
        require(max(map(abs, equations(a, b))) < mp.mpf("1e-48"))
        print(
            "prescribed",
            case[:4],
            "a b 2d",
            *[mp.nstr(x, 23) for x in [a, b, g(a, b) - p * a - q * b]]
        )


def real_checks():
    for row in [
        (".6", ".85", ".94"),
        ("1", ".12", ".62"),
        ("1.5", ".15", ".9"),
        ("5", ".8", ".2"),
    ]:
        v, p, q = map(mp.mpf, row)
        phase = mp.atan2(p - q, 2 * v)
        width = mp.acos(v * (p + q) / mp.sqrt(4 * v * v + (p - q) ** 2))
        l, u = (-phase - width) / 2, (-phase + width) / 2

        def integrate(f):
            return mp.quad(f, [l, 0, u])

        def rate(s, x):
            return 1 / (v - s * mp.sin(2 * x))

        a = integrate(lambda x: rate(1, x))
        b = integrate(lambda x: rate(-1, x))
        W = integrate(
            lambda x: (mp.cos(2 * x) - p) * rate(1, x)
            + (mp.cos(2 * x) - q) * rate(-1, x)
        )
        g = gain(0, v)
        err = max(
            abs(g(a, b) - a * p - b * q - W),
            abs(mp.diff(g, (a, b), (1, 0)) - p),
            abs(mp.diff(g, (a, b), (0, 1)) - q),
        )
        require(err < mp.mpf("1e-48") and W > 0)
        print("symmetric", row, "a b advantage", *[mp.nstr(x, 23) for x in [a, b, W]])


if __name__ == "__main__":
    for digits in [55, 85]:
        print("decimal working precision", digits)
        mp.dps = digits
        direct()
        prescribed()
        real_checks()
