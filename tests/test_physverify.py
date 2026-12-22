# pylint: disable=invalid-name
"""
Verify that ofiber agrees with convergent numerical solutions.

These tests compare ofiber with a reference whose own error is known to shrink
as h**2.  The difference can only keep shrinking at that rate if both converge
to the same number, so an error in ofiber appears as a plateau.  They use
`physverify.order.check_order` and run only locally, with `make physverify`.
The equations and their sources are listed in test_verification.py.
"""

import numpy as np
import pytest
import scipy.constants
import scipy.sparse
import scipy.sparse.linalg
from scipy.linalg import eigh_tridiagonal
import ofiber

C0 = scipy.constants.speed_of_light


def _assert_order(hs, errors, expected):
    """
    Assert that errors shrink as hs**expected, using physverify.

    Args:
        hs:       step sizes, coarse to fine
        errors:   the error measured at each step size
        expected: the order of convergence that theory predicts
    """
    order = pytest.importorskip("physverify.order")
    result = order.check_order(hs, errors, expected=expected)
    assert result.status == "PASS", result.message


def _fem_eigenvalue(V, index, n, length, *, ell=None, odd=False, core=1.0, clad=1.0):
    """
    Solve a step-index waveguide with linear finite elements.

    Positions are in units of the core radius (or half thickness), so the core
    ends at 1.  The weak form of the wave equation is

        int p s (psi' v' + [ell**2/s**2 + V**2 (outside the core)] psi v)
            = U**2 int p s psi v

    with s = r for a fiber and s = 1 for a slab.  The weight p is 1 for LP and
    TE modes and 1/n**2 for TM modes; continuity of p psi' is then built in.
    No Bessel or trigonometric function is involved.

    Args:
        V:      k0 * (core radius or half thickness) * NA  [-]
        index:  which eigenvalue, counting from zero       [-]
        n:      elements per unit length                   [-]
        length: where the cladding is truncated            [-]
        ell:    azimuthal mode number, or None for a slab  [-]
        odd:    True for the antisymmetric slab modes
        core:   weight p inside the core                   [-]
        clad:   weight p outside the core                  [-]

    Returns:
        normalized propagation constant b = 1 - U**2/V**2  [-]
    """
    x = np.linspace(0, length, n * length + 1)
    h = 1 / n
    gauss, gauss_weight = np.polynomial.legendre.leggauss(4)
    s = x[:-1, None] + h * (1 + gauss) / 2
    inside = s < 1
    measure = np.where(inside, core, clad) * gauss_weight * h / 2
    potential = np.where(inside, 0.0, V**2)
    if ell is not None:
        measure = measure * s
        potential = potential + (ell / s) ** 2

    right = (1 + gauss) / 2
    left = 1 - right
    stiff = measure.sum(axis=1) / h**2

    def assemble(weight, slope):
        diagonal = np.zeros(len(x))
        diagonal[:-1] += (weight * left**2).sum(axis=1) + slope
        diagonal[1:] += (weight * right**2).sum(axis=1) + slope
        off = (weight * left * right).sum(axis=1) - slope
        first = 1 if odd or ell else 0  # psi(0)=0 for odd modes and for ell>0
        return scipy.sparse.diags([off, diagonal, off], [-1, 0, 1], format="csc")[first:-1, first:-1]

    A = assemble(measure * potential, stiff)
    M = assemble(measure, 0.0)
    U2 = scipy.sparse.linalg.eigsh(A, k=index + 1, M=M, sigma=0, return_eigenvectors=False)
    return 1 - np.sort(U2)[index] / V**2


@pytest.mark.parametrize(
    "V, ell, em, length",
    [(2.4, 0, 1, 8), (6.5, 0, 2, 5), (6.5, 1, 2, 6), (12.5, 3, 3, 4), (12.5, 5, 1, 3), (25.0, 0, 5, 3)],
)
def test_lp_eigenvalues_match_a_finite_element_solution(V, ell, em, length):
    """Verify finite elements converge at second order onto LP_mode_value()."""
    b = ofiber.LP_mode_value(V, ell, em)
    grids = [40, 80, 160, 320]
    errors = [_fem_eigenvalue(V, em - 1, n, length, ell=ell) - b for n in grids]
    _assert_order([1 / n for n in grids], errors, 2)


@pytest.mark.parametrize("V, mode, length", [(5.0, 0, 6), (5.0, 1, 10), (16.0, 3, 4), (16.0, 4, 4)])
def test_te_eigenvalues_match_a_finite_element_solution(V, mode, length):
    """Verify finite elements converge at second order onto the TE modes."""
    b = ofiber.TE_propagation_constant(V, mode)
    grids = [40, 80, 160, 320]
    errors = [_fem_eigenvalue(V / 2, mode // 2, n, length, odd=mode % 2 == 1) - b for n in grids]
    _assert_order([1 / n for n in grids], errors, 2)


@pytest.mark.parametrize(
    "V, n1, n2, mode, length",
    [(5.0, 1.5, 1.0, 0, 6), (5.0, 1.5, 1.0, 1, 14), (16.0, 3.5, 1.45, 3, 4), (16.0, 3.5, 1.45, 4, 5)],
)
def test_tm_eigenvalues_match_a_finite_element_solution(V, n1, n2, mode, length):
    """Verify finite elements converge at second order onto the TM modes."""
    b = ofiber.TM_propagation_constant(V, n1, n2, mode)
    grids = [40, 80, 160, 320]
    weights = {"core": 1 / n1**2, "clad": 1 / n2**2}
    errors = [_fem_eigenvalue(V / 2, mode // 2, n, length, odd=mode % 2 == 1, **weights) - b for n in grids]
    _assert_order([1 / n for n in grids], errors, 2)


@pytest.mark.parametrize("mode", [0, 1, 2, 3])
def test_parabolic_propagation_constants_match_finite_differences(mode):
    """Verify central differences converge at second order onto the betas."""
    lam, n1, Delta, a = 1.3e-6, 1.46, 0.01, 10e-6
    k0 = 2 * np.pi / lam
    V = k0 * a * n1 * np.sqrt(2 * Delta)
    beta = ofiber.parabolic_propagation_constant(mode, lam, n1, a, V)
    hs, errors = [], []
    for n in (200, 400, 800, 1600):
        x = np.linspace(-2.5, 2.5, n + 1)  # in units of a
        h = x[1] - x[0]
        # -psi'' + a**2 k0**2 (n1**2 - n(x)**2) psi = a**2 (k0**2 n1**2 - beta**2) psi
        well = (a * k0 * n1) ** 2 * 2 * Delta * x[1:-1] ** 2
        eigenvalue = eigh_tridiagonal(
            2 / h**2 + well, np.full(n - 2, -1 / h**2), select="i", select_range=(mode, mode), eigvals_only=True
        )[0]
        hs.append(h)
        errors.append(eigenvalue - a**2 * ((k0 * n1) ** 2 - beta**2))
    _assert_order(hs, errors, 2)


@pytest.mark.parametrize("V", [1.5, 2.0, 2.4])
def test_waveguide_dispersion_is_the_weak_guidance_limit_of_beta(V):
    """
    Verify Waveguide_Dispersion() against a second derivative of beta(omega).

    The textbook expression drops terms of relative size Delta, so it should
    approach the definition at first order as Delta shrinks at constant V.
    The indices are held constant, which removes the material dispersion.
    """
    n1, lam = 1.46, 1.55e-6
    omega = 2 * np.pi * C0 / lam
    Deltas, errors = [0.02, 0.01, 0.005, 0.0025], []
    for Delta in Deltas:
        NA = n1 * np.sqrt(2 * Delta)
        n2 = np.sqrt(n1**2 - NA**2)
        a = V * lam / (2 * np.pi * NA)

        def beta(w, a=a, NA=NA, n2=n2):
            return w / C0 * np.sqrt(n2**2 + ofiber.LP_mode_value(w / C0 * a * NA, 0, 1) * NA**2)

        h = 4e-3 * omega
        stencil = -beta(omega + 2 * h) + 16 * beta(omega + h) - 30 * beta(omega)
        stencil += 16 * beta(omega - h) - beta(omega - 2 * h)
        expected = -2 * np.pi * C0 / lam**2 * stencil / (12 * h**2)
        errors.append(ofiber.Waveguide_Dispersion(n1, n2, a, lam) / expected - 1)
    _assert_order(Deltas, errors, 1)


@pytest.mark.parametrize("offset, order", [(0.0, 1), (0.5, 2)])
def test_first_derivative_has_its_documented_order(offset, order):
    """Verify first order at the samples and second order midway between them."""
    hs, errors = [], []
    for n in (20, 40, 80, 160):
        x = np.linspace(0, 1.5, n + 1)
        h = x[1] - x[0]
        approximate = ofiber.first_derivative(x, np.sin(x))[:-1]
        hs.append(h)
        errors.append(np.max(np.abs(approximate - np.cos(x[:-1] + offset * h))))
    _assert_order(hs, errors, order)


def test_curvature_converges_to_the_ray_equation():
    """Verify curvature() is first order accurate for (1/2 beta**2) d(n**2)/dx."""
    n1, n2, q, a, theta = 1.46, 1.45, 3.0, 25e-6, 0.05
    hs, errors = [], []
    for n in (20, 40, 80, 160):
        x = np.linspace(0, 0.9 * a, n + 1)
        exact = -(n1**2 - n2**2) * q * (x / a) ** (q - 1) / a / (2 * (n1 * np.cos(theta)) ** 2)
        hs.append(1 / n)
        errors.append(np.max(np.abs(ofiber.curvature(n1, n2, q, a, x, theta) - exact)) * a)
    _assert_order(hs, errors, 1)
