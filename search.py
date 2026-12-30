"""Heuristic finite-period search. No upper bounds."""

import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm


def objective(eta, v, p, q, n):
    z = np.sqrt(1 - v * v + 2j * eta * v)
    alpha = z.real
    I = np.eye(2, dtype=complex)
    w = eta + 1j * v
    h = np.sqrt(1 - eta**2)
    A = np.array([[w, h], [h, -w]])
    V = (I + A / z) / 2
    W = I - V
    shifted = np.tile([p - alpha, q - alpha], n)

    def run(times):
        F = V + W * np.exp(-2 * z * times[:, None, None])
        F[1::2] = F[1::2].conj()
        prefix = [I]
        for B in F:
            prefix.append(B @ prefix[-1])
        eig, X = np.linalg.eig(prefix[-1])
        j = abs(eig).argmax()
        lam = eig[j]
        x = X[:, j]
        u = np.linalg.inv(X)[j, :]
        gradient = np.empty(2 * n)
        for i in reversed(range(2 * n)):
            B = A if i % 2 == 0 else A.conj()
            gradient[i] = (u @ (B - alpha * I) @ prefix[i + 1] @ x / lam).real
            u = u @ F[i]
        return (times @ shifted - np.log(abs(lam))) / n, (shifted - gradient) / n

    def raw(times):
        P = I
        for i, t in enumerate(times):
            P = expm(t * (A if i % 2 == 0 else A.conj())) @ P
        return (times @ np.tile([p, q], n) - np.log(max(abs(np.linalg.eigvals(P))))) / n

    return run, raw


def scan(seed=72358):
    rng = np.random.default_rng(seed)
    maxerr = 0
    excess = []
    print("eta v p q G1 G2-G1 G3-G1 G4-G1")
    for _ in range(36):
        eta = rng.uniform(0.02, 0.88)
        v = np.exp(rng.uniform(np.log(0.3), np.log(5)))
        alpha = np.sqrt(1 - v * v + 2j * eta * v).real
        p, q = alpha + (1 - alpha) * rng.uniform(0.02, 0.98, 2)
        tmax = 12 / max(v, 1)
        scores = []
        for n in range(1, 5):
            f, raw = objective(eta, v, p, q, n)
            starters = tmax * np.exp(rng.uniform(-4, 0, (16, 2 * n)))
            if n > 1:
                starters[0] = np.tile(pair, n)
                starters[1:5] = starters[0] * rng.uniform(0.65, 1.35, (4, 2 * n))
            x = starters[-1]
            g, grad = f(x)
            fd = np.array(
                [(raw(x + u) - raw(x - u)) / (2e-6) for u in 1e-6 * np.eye(2 * n)]
            )
            maxerr = max(maxerr, np.max(abs(grad - fd)))
            if abs(g - raw(x)) > 1e-9:
                raise ArithmeticError("value mismatch")
            best = min(
                (
                    minimize(
                        f,
                        t,
                        method="L-BFGS-B",
                        jac=True,
                        bounds=[(1e-6, tmax)] * (2 * n),
                        options={"ftol": 1e-14, "gtol": 1e-9},
                    )
                    for t in starters
                ),
                key=lambda r: r.fun,
            )
            if n == 1:
                pair = best.x
            if abs(best.fun - raw(best.x)) > 1e-9:
                raise ArithmeticError("value mismatch")
            scores.append(-best.fun)
        diff = np.array(scores[1:]) - scores[0]
        excess.extend(diff)
        print(
            *(f"{u:.9f}" for u in [eta, v, p, q, scores[0]]),
            *(f"{u:.2e}" for u in diff),
        )
    print("largest absolute gradient error", f"{maxerr:.3g}")
    print(
        "apparent improvements > 1e-8", sum(t > 1e-8 for t in excess), "of", len(excess)
    )


if __name__ == "__main__":
    scan()
