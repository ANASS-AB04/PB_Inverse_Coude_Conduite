#!/usr/bin/env python3
"""
Projet 4 -- cas simple 1D : écoulement établi dans un canal plan.

Section y dans (0,1), u(0) = u(1) = 0, débit imposé  int u = Q.
Équation : -mu u'' + alpha_q(rho) u = G   (G = multiplicateur du débit).

Discrétisation : n mailles, U_j au centre de la maille j.
    [A(rho)  B^T] [U]   [0]      A = (mu/h) T + h diag(alpha_q(rho))
    [B       0  ] [P] = [Q]      B = h (1 ... 1),   P = -G
C'est le même système de point selle qu'en 2D, avec une seule contrainte.

Critère  : Phi(rho) = 1/2 U^T A U
Gradient : dPhi/drho_j = 1/2 h alpha_q'(rho_j) U_j^2   (pas d'adjoint à résoudre)
"""
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

MU, ABAR, Q = 1.0, 2.5e4, 0.2
FIG = Path(__file__).resolve().parent.parent / "figures"


def alpha(rho, q):
    return ABAR * q * (1 - rho) / (q + rho)


def dalpha(rho, q):
    return -ABAR * q * (1 + q) / (q + rho) ** 2


def etat(rho, q):
    """Résout le système de point selle. Renvoie U, P et Phi = 1/2 U^T A U."""
    n = len(rho)
    h = 1.0 / n
    T = sp.diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1]).tolil()
    T[0, 0] = T[-1, -1] = 3                      # paroi u = 0 à distance h/2
    A = (MU / h) * T.tocsc() + sp.diags(h * alpha(rho, q))
    B = sp.csr_matrix(h * np.ones((1, n)))
    M = sp.bmat([[A, B.T], [B, None]], format="csc")
    b = np.zeros(n + 1)
    b[-1] = Q
    X = spla.spsolve(M, b)
    U, P = X[:-1], X[-1]
    return U, P, 0.5 * U @ (A @ U)


def gradient(rho, q, U):
    h = 1.0 / len(rho)
    return 0.5 * h * dalpha(rho, q) * U ** 2


def validation_poiseuille():
    """rho = 1 (fluide partout) : u = 6Q y(1-y), G = 12 mu Q."""
    print("1. Validation : Poiseuille (rho = 1)")
    ns = np.array([10, 20, 40, 80, 160, 320, 640])
    err = []
    for n in ns:
        y = (np.arange(n) + 0.5) / n
        U, P, _ = etat(np.ones(n), q=0.1)
        u = 6 * Q * y * (1 - y)
        err.append(np.max(np.abs(U - u)) / np.max(u))
        print(f"   n = {n:4d}   erreur relative max = {err[-1]:.2e}   G_h = {-P:.5f} (exact {12 * MU * Q:.5f})")
    err = np.array(err)
    print(f"   pente : {np.polyfit(np.log(1 / ns), np.log(err), 1)[0]:.2f} (attendu 2)\n")

    fig, ax = plt.subplots(figsize=(4.2, 3))
    ax.loglog(1 / ns, err, "o-", color="#257de0", label="erreur sur $U$")
    ax.loglog(1 / ns, 0.5 * err[-1] * (ns[-1] / ns) ** 2, "--", color="#8a8a8a", label="pente 2")
    ax.set_xlabel("$h$")
    ax.set_ylabel("erreur relative max")
    ax.set_title("Canal 1D : validation sur Poiseuille", loc="left", fontsize=10)
    ax.legend(frameon=False)
    ax.grid(color="#e6e6e6")
    fig.savefig(FIG / "canal1d_validation.pdf", bbox_inches="tight")
    fig.savefig(FIG / "canal1d_validation.png", dpi=200, bbox_inches="tight")


def test_taylor(n=100, q=0.1):
    """|j(rho + t d) - j(rho) - t grad.d| doit décroître comme t^2."""
    print(f"2. Test de Taylor (n = {n}, q = {q})")
    rng = np.random.default_rng(0)
    rho = rng.uniform(0.2, 0.8, n)
    d = rng.uniform(-1, 1, n)
    U, _, j0 = etat(rho, q)
    g = gradient(rho, q, U)
    ts = np.logspace(-1, -8, 8)
    r = np.array([abs(etat(rho + t * d, q)[2] - j0 - t * (g @ d)) for t in ts])
    for t, ri in zip(ts, r):
        print(f"   t = {t:.0e}   reste = {ri:.2e}")
    print(f"   pente sur t >= 1e-5 : {np.polyfit(np.log(ts[:5]), np.log(r[:5]), 1)[0]:.2f} (attendu 2)")

    fig, ax = plt.subplots(figsize=(4.2, 3))
    ax.loglog(ts, r, "o-", color="#257de0", label="reste de Taylor")
    ax.loglog(ts, 0.1 * r[0] * (ts / ts[0]) ** 2, "--", color="#8a8a8a", label="pente 2")
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$|j(\rho+t\delta)-j(\rho)-t\,\nabla j\cdot\delta|$")
    ax.set_title("Canal 1D : test de Taylor", loc="left", fontsize=10)
    ax.legend(frameon=False)
    ax.grid(color="#e6e6e6")
    fig.savefig(FIG / "canal1d_taylor.pdf", bbox_inches="tight")
    fig.savefig(FIG / "canal1d_taylor.png", dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    validation_poiseuille()
    test_taylor()
