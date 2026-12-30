"""Prove a nonconstant two-interval certificate from exact input decimals."""

from flint import arb, acb, acb_mat, ctx

ctx.prec = 256
I = acb_mat([[1, 0], [0, 1]])
CASES = [
    (".4", "1.5", ".6", ".5"),
    (".2", "1.2", ".9", ".7"),
    (".3", ".7", "1.5", "1"),
    (".5", "1", "1.2", ".9"),
]


def adj(M):
    return M.conjugate().transpose()


def require(q):
    if not q:
        raise ValueError("uncertified comparison")


def vector_norm(v):
    return (adj(v) * v)[0, 0].real.sqrt()


def make(case):
    eta, v, a, b = map(arb, case)
    z = acb(1 - v * v, 2 * eta * v).sqrt()
    w = acb(eta, v)
    y = (1 - eta**2).sqrt()
    A = acb_mat([[w, y], [y, -w]])
    B = adj(A)

    def E(t):
        return I * (z * t).cosh() + A * ((z * t).sinh() / z)

    J = E(a)
    L = adj(E(b))
    P = L * J
    t = P.trace() / 2
    h = (t * t - 1).sqrt()
    lam = t + h
    if abs(lam) < 1:
        lam = t - h
    require(abs(lam) > 1)
    proj = (P - I * (1 / lam)) * (1 / (lam - 1 / lam))
    x = proj * acb_mat([[1], [0]])
    x = x * (1 / vector_norm(x))
    u = adj(proj) * x
    n = vector_norm(J * x)
    y = J * x * (1 / n)
    w = adj(L) * u * (n / lam.conjugate())
    p = (adj(u) * A * x)[0, 0].real
    q = (adj(w) * B * y)[0, 0].real
    require(z.real < p < q < 1)
    ell = abs(lam).log()
    margin = (ell - a * p - b * q) / 2
    require(margin > 0)
    shift = n.log() - a * p - margin

    def form(x, l, s):
        return (l * adj(l)) * s.exp() + (I - x * adj(x)) * (-s).exp()

    X = form(x, u, shift)
    Y = form(y, w, -shift)
    return z, margin, [(A, X, Y, a, p, 1), (B, Y, X, b, q, -1)]


def trace_coefficients(A, X, Y, z):
    Z = A * (1 / z)
    W = X.inv()
    norm = lambda U, V: (W * adj(U) * Y * V).trace() / 2
    j = norm(I, I).real
    k = norm(Z, Z).real
    m = norm(I, Z)
    return (j + k) / 2, m.real, (j - k) / 2, -m.imag


def check(case, verbose=True, change=0):
    z, gain, parts = make(case)
    a, b = 2 * z.real, 2 * z.imag
    total = 0
    for A, X, Y, t, p, sgn in parts:
        u, v, w, r = trace_coefficients(A, X, Y, z if sgn > 0 else z.conjugate())
        r *= sgn
        if change == 1:
            p += arb(".02")
        if change == 2:
            gain -= arb(".02")
        if change == 3:
            u += arb(".01")
        d = 2 * p
        e = 2 * gain

        def diff(x):
            return (
                (e + d * x).cosh()
                - u * (a * x).cosh()
                - v * (a * x).sinh()
                - w * (b * x).cos()
                - r * (b * x).sin()
            )

        def grad(x):
            return (
                d * (e + d * x).sinh()
                - a * u * (a * x).sinh()
                - a * v * (a * x).cosh()
                + b * w * (b * x).sin()
                - b * r * (b * x).cos()
            )

        def curvature(x):
            return (
                d * d * (e + d * x).cosh()
                - a * a * (u * (a * x).cosh() + v * (a * x).sinh())
                + b * b * (w * (b * x).cos() + r * (b * x).sin())
            )

        require(diff(t).contains(0) and grad(t).contains(0))
        T = arb(1)
        while not (e + (d - a) * T).exp() / 2 > abs(u) + abs(v) + abs(w) + abs(r):
            T *= 2
            require(T <= 128)
        near = t / 8
        while not curvature((t - near).union(t + near)) > 0:
            near /= 2
            require(near > t / 4096)
        stack = [(arb(0), t - near, 0), (t + near, T, 0)]
        require(t + near < T)
        count = 0
        while stack:
            L, R, depth = stack.pop()
            require(depth < 40)
            m = (L + R) / 2
            interval = L.union(R)
            if diff(m) + grad(interval) * (interval - m) > 0:
                count += 1
            else:
                stack.extend([(L, m, depth + 1), (m, R, depth + 1)])
        total += count
        if verbose:
            print(
                "p",
                p.str(14),
                "time",
                t.str(4),
                "near",
                near.str(5),
                "tail",
                T.str(5),
                "intervals",
                count,
            )
    if verbose:
        print("pair gain", (2 * gain).str(14))
    return total


if __name__ == "__main__":
    print("total intervals", sum(check(case) for case in CASES))
    for case in CASES:
        for mode in (1, 2, 3):
            try:
                check(case, False, mode)
            except ValueError:
                continue
            raise ArithmeticError("mutation accepted")
    print("rejected mutations", len(CASES) * 3)
