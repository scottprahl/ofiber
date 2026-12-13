# pylint: disable=invalid-name
# pylint: disable=no-member
"""
Verify the numerical claims of ofiber against references that do not use it.

The other test modules check closed forms, identities, and published tables.
The tests here solve the underlying physics a second way, with a different
discretization or by quadrature, and compare the answers.  No reference below
was taken from the ofiber source.

Equations and where they came from:

* Scalar wave equation for the LP modes, (r psi')'/r + [k0**2 n**2 - beta**2
  - ell**2/r**2] psi = 0, with psi and psi' continuous at the core boundary.
  This is the weak-guidance form of Maxwell's equations, see Gloge, Appl. Opt.
  10, 2252 (1971).  LP_lm cuts off at the m-th zero of J_(l-1), same paper.
* Slab modes, psi'' + [k0**2 n**2 - beta**2] psi = 0.  Maxwell's equations make
  psi' continuous for TE (psi = E_y) and psi'/n**2 continuous for TM (psi = H_y).
* Chromatic dispersion D = -(2 pi c/lambda**2) d2(beta)/d(omega)**2, the
  definition of group-delay dispersion.
* Petermann-2 radius w**2 = 2 int(psi**2 r dr) / int(psi'**2 r dr), from
  Petermann, Electron. Lett. 19, 712 (1983).
* Parseval's theorem for the Hankel transform, int(F**2 k dk) = int(psi**2 r dr).
* Splice loss is the squared overlap integral of the two mode fields.
* Paraxial ray equation d2x/dz2 = (1/2 beta**2) d(n**2)/dx with the invariant
  beta = n cos(theta), from Snell's law in a layered medium.
* Delay of a ray is int(N ds)/c, where N = n - lambda dn/dlambda.
* n_d and V_d of the Schott glasses, and the Sellmeier constants of Malitson
  and Dodge, are the published values as collected (public domain) by
  <https://refractiveindex.info>.

The convergence tests compare ofiber with a reference whose own error is known
to shrink as h**2.  The difference can only keep shrinking at that rate if both
converge to the same number, so an error in ofiber appears as a plateau.  They
use `physverify.order.check_order` and carry the `physverify` marker.  An
ordinary pytest run, including the one in CI, leaves them out; run them with
`make physverify`.

ofiber contains no Runge-Kutta or other time-stepping scheme, so there are no
Butcher tableaux to verify.
"""

import numpy as np
import pytest
import scipy.constants
import scipy.sparse
import scipy.sparse.linalg
from scipy import special
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh_tridiagonal
import ofiber

C0 = scipy.constants.speed_of_light

# (name, n_d, V_d) as published by Schott
SCHOTT_CATALOGUE = [
    ("N-BK7", 1.51680, 64.17),
    ("F2", 1.62004, 36.37),
    ("F5", 1.60342, 38.03),
    ("FK5HTi", 1.48748, 70.47),
    ("K10", 1.50137, 56.41),
    ("K7", 1.51112, 60.41),
    ("LAFN7", 1.74950, 34.95),
    ("LASF35", 2.02204, 29.06),
    ("LF5", 1.58144, 40.85),
    ("LF5HTi", 1.58144, 40.89),
    ("LLF1", 1.54814, 45.75),
    ("LLF1HTi", 1.54815, 45.90),
    ("N-BAF10", 1.67003, 47.11),
    ("N-BAF4", 1.60568, 43.72),
    ("N-BAF51", 1.65224, 44.96),
    ("N-BAF52", 1.60863, 46.60),
    ("N-BAK1", 1.57250, 57.55),
    ("N-BAK2", 1.53996, 59.71),
    ("N-BAK4", 1.56883, 55.98),
    ("N-BALF4", 1.57956, 53.87),
    ("N-BALF5", 1.54739, 53.63),
    ("N-BASF2", 1.66446, 36.00),
    ("N-BASF64", 1.70400, 39.38),
    ("N-BK10", 1.49782, 66.95),
    ("N-F2", 1.62005, 36.43),
    ("N-FK5", 1.48749, 70.41),
    ("N-FK51A", 1.48656, 84.47),
    ("N-FK58", 1.45600, 90.90),
    ("N-K5", 1.52249, 59.48),
    ("N-KF9", 1.52346, 51.54),
    ("N-KZFS11", 1.63775, 42.41),
    ("N-KZFS2", 1.55836, 54.01),
    ("N-KZFS4", 1.61336, 44.49),
    ("N-KZFS5", 1.65412, 39.70),
    ("N-KZFS8", 1.72047, 34.70),
    ("N-LAF2", 1.74397, 44.85),
    ("N-LAF21", 1.78800, 47.49),
    ("N-LAF33", 1.78582, 44.05),
    ("N-LAF34", 1.77250, 49.62),
    ("N-LAF35", 1.74330, 49.40),
    ("N-LAF7", 1.74950, 34.82),
    ("N-LAK10", 1.72003, 50.62),
    ("N-LAK12", 1.67790, 55.20),
    ("N-LAK14", 1.69680, 55.41),
    ("N-LAK21", 1.64049, 60.10),
    ("N-LAK22", 1.65113, 55.89),
    ("N-LAK33B", 1.75500, 52.30),
    ("N-LAK34", 1.72916, 54.50),
    ("N-LAK7", 1.65160, 58.52),
    ("N-LAK8", 1.71300, 53.83),
    ("N-LAK9", 1.69100, 54.71),
    ("N-LASF31A", 1.88300, 40.76),
    ("N-LASF40", 1.83404, 37.30),
    ("N-LASF41", 1.83501, 43.13),
    ("N-LASF43", 1.80610, 40.61),
    ("N-LASF44", 1.80420, 46.50),
    ("N-LASF45", 1.80107, 34.97),
    ("N-LASF46A", 1.90366, 31.32),
    ("N-LASF46B", 1.90366, 31.32),
    ("N-LASF9", 1.85025, 32.17),
    ("N-PK51", 1.52855, 76.98),
    ("N-PK52A", 1.49700, 81.61),
    ("N-PSK3", 1.55232, 63.46),
    ("N-PSK53A", 1.61800, 63.39),
    ("N-SF1", 1.71736, 29.62),
    ("N-SF10", 1.72828, 28.53),
    ("N-SF11", 1.78472, 25.68),
    ("N-SF14", 1.76182, 26.53),
    ("N-SF15", 1.69892, 30.20),
    ("N-SF2", 1.64769, 33.82),
    ("N-SF4", 1.75513, 27.38),
    ("N-SF5", 1.67271, 32.25),
    ("N-SF57", 1.84666, 23.78),
    ("N-SF6", 1.80518, 25.36),
    ("N-SF66", 1.92286, 20.88),
    ("N-SF6HT", 1.80518, 25.36),
    ("N-SF8", 1.68894, 31.31),
    ("N-SK11", 1.56384, 60.80),
    ("N-SK14", 1.60311, 60.60),
    ("N-SK16", 1.62041, 60.32),
    ("N-SK2", 1.60738, 56.65),
    ("N-SK4", 1.61272, 58.63),
    ("N-SK5", 1.58913, 61.27),
    ("N-SSK2", 1.62229, 53.27),
    ("N-SSK5", 1.65844, 50.88),
    ("N-SSK8", 1.61773, 49.83),
    ("N-ZK7", 1.50847, 61.19),
    ("N-ZK7A", 1.50805, 61.04),
    ("P-BK7", 1.51640, 64.06),
    ("P-LAF37", 1.75550, 45.66),
    ("P-LAK35", 1.69350, 53.20),
    ("P-LASF47", 1.80610, 40.90),
    ("P-LASF50", 1.80860, 40.46),
    ("P-LASF51", 1.81000, 40.93),
    ("P-SF68", 2.00520, 21.00),
    ("P-SF69", 1.72250, 29.23),
    ("P-SF8", 1.68893, 31.25),
    ("P-SK57", 1.58700, 59.60),
    ("P-SK57Q1", 1.58600, 59.50),
    ("P-SK58A", 1.58913, 61.15),
    ("P-SK60", 1.61035, 57.90),
    ("SF1", 1.71736, 29.51),
    ("SF10", 1.72825, 28.41),
    ("SF11", 1.78472, 25.76),
    ("SF2", 1.64769, 33.85),
    ("SF4", 1.75520, 27.58),
    ("SF5", 1.67270, 32.21),
    ("SF56A", 1.78470, 26.08),
    ("SF57", 1.84666, 23.83),
]

# (name, B1, lambda1, B2, lambda2, B3, lambda3) with resonances in microns, from
# Malitson 1965 (SiO2), Fleming 1984 (GeO2), Malitson 1972 (sapphire),
# Dodge 1984 (MgF2), and Malitson 1963 (CaF2)
PUBLISHED_SELLMEIER = [
    ("SiO2", 0.6961663, 0.0684043, 0.4079426, 0.1162414, 0.8974794, 9.896161),
    ("GeO2", 0.80686642, 0.068972606, 0.71815848, 0.15396605, 0.85416831, 11.841931),
    ("sapphire (ordinary)", 1.4313493, 0.0726631, 0.65054713, 0.1193242, 5.3414021, 18.028251),
    ("sapphire (extraordinary)", 1.5039759, 0.0740288, 0.55069141, 0.1216529, 6.5927379, 20.072248),
    ("MgF2 (ordinary)", 0.48755108, 0.04338408, 0.39875031, 0.09461442, 2.3120353, 23.793604),
    ("MgF2 (extraordinary)", 0.41344023, 0.03684262, 0.50497499, 0.09076162, 2.4904862, 23.771995),
    ("CaF2", 0.5675888, 0.050263605, 0.4710914, 0.1003909, 3.8484723, 34.64904),
]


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


# --------------------------------------------------------------------------
# cylindrical step-index fiber
# --------------------------------------------------------------------------


@pytest.mark.physverify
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


def _guided_lp_modes(V, ell):
    """
    Count guided LP modes from their cutoffs alone.

    LP_lm is guided when V exceeds the m-th zero of J_(l-1).  For ell=0 the
    function is J_(-1) = -J_1, whose zero at the origin makes LP_01 cutoff-free.

    Args:
        V:   V-parameter of the fiber [-]
        ell: azimuthal mode number    [-]

    Returns:
        number of guided radial modes [-]
    """
    count = int(np.sum(special.jn_zeros(abs(ell - 1), int(V)) < V))
    return count + 1 if ell == 0 else count


@pytest.mark.parametrize("V", [12.5, 50.0, 100.0])
@pytest.mark.parametrize("ell", [0, 1, 2, 5])
def test_every_mode_above_cutoff_is_found(V, ell):
    """Verify LP_mode_values() returns as many modes as the cutoffs allow."""
    assert len(ofiber.LP_mode_values(V, ell)) == _guided_lp_modes(V, ell)


@pytest.mark.parametrize(
    "V, ell",
    [
        (110.0, 0),
        (150.0, 1),
        (200.0, 2),
        (300.0, 5),
        (600.0, 150),
        (1000.0, 0),
        (1000.0, 60),
        (300.0, 150),
        (1000.0, 290),
    ],
)
def test_every_mode_above_cutoff_is_found_at_large_V(V, ell):
    """
    Verify no mode goes missing in a highly multimode fiber.

    As V grows each root closes in on a pole of the eigenvalue equation, so a
    bracket that stops a fixed distance short of the pole skips the root.
    """
    assert len(ofiber.LP_mode_values(V, ell)) == _guided_lp_modes(V, ell)


@pytest.mark.parametrize("V, ell", [(300.0, 200), (1000.0, 290), (425.0, 410), (425.0, -410)])
def test_mode_quantities_are_right_where_the_bessel_functions_overflow(V, ell):
    """
    Verify the cladding field of a high-order mode against the wave equation.

    With y = r psi'/psi the radial equation becomes the Riccati equation
    r y' = ell**2 + (W r)**2 - y**2.  It is integrated inward from a distant
    point along with log(psi), so no Bessel function is involved.
    """
    b = ofiber.LP_mode_values(V, ell)[-1]
    W = V * np.sqrt(b)

    def riccati(r, y):
        return [(ell**2 + (W * r) ** 2 - y[0] ** 2) / r, y[0] / r]

    r = np.linspace(1.2, 1.0, 11)
    start = solve_ivp(riccati, (3, 1), [-np.hypot(ell, 3 * W), 0], "LSODA", dense_output=True, rtol=1e-11, atol=1e-11)
    log_psi = start.sol(r)[1]
    field = ofiber.LP_radial_field(V, b, ell, r)
    assert field / field[-1] == pytest.approx(np.exp(log_psi - log_psi[-1]), rel=1e-6)

    core = ofiber.LP_core_irradiance(V, b, ell)
    clad = ofiber.LP_clad_irradiance(V, b, ell)
    assert core + clad == pytest.approx(ofiber.LP_total_irradiance(V, b, ell), rel=1e-6)
    power = quad(lambda x: 2 * x * ofiber.LP_radial_field(V, b, ell, x) ** 2, 1, 1.5, points=[1.01, 1.1])[0]
    assert power == pytest.approx(clad / (core + clad), rel=1e-6)


@pytest.mark.parametrize("V, ell", [(212.0, 200), (425.0, 410)])
def test_dispersion_term_is_right_where_the_bessel_functions_overflow(V, ell):
    """Verify V d2(bV)/dV2 near cutoff at large ell by differencing b(V)."""
    h = 0.02
    bV = [v * ofiber.LP_mode_value(v, ell, 1) for v in V + h * np.arange(-2, 3)]
    expected = V * np.dot([-1, 16, -30, 16, -1], bV) / (12 * h**2)
    assert ofiber.V_d2bV_by_V(V, ell) == pytest.approx(expected, rel=1e-5)


def test_mode_quantities_have_the_right_limits_at_very_large_V():
    """
    Verify LP_01 quantities where the unscaled K_l(W) underflows to zero.

    The field of a strongly guided mode vanishes at the boundary, leaving
    psi = J_0(j r) with j the first zero of J_0.  Then U = j (1 - 1/V), all the
    power is in the core, and the Petermann-2 radius is sqrt(2)/j, since
    int(J_0(j r)**2 r dr) equals int(J_1(j r)**2 r dr) over the core.
    """
    V = 1000.0
    j = special.jn_zeros(0, 1)[0]
    b = ofiber.LP_mode_value(V, 0, 1)
    assert V * np.sqrt(1 - b) == pytest.approx(j * (1 - 1 / V), rel=1e-5)
    assert ofiber.PetermannW(V) == pytest.approx(np.sqrt(2) / j, rel=2 / V)
    core = ofiber.LP_core_irradiance(V, b, 0)
    clad = ofiber.LP_clad_irradiance(V, b, 0)
    # the sum only equals the total at an exact root, and 1/J_0(U)**2 magnifies
    # any error that brentq leaves in b by about V**3
    assert core + clad == pytest.approx(ofiber.LP_total_irradiance(V, b, 0), rel=1e-6)
    assert clad / core < 1e-6

    r = np.linspace(0, 1.05, 100001)
    irradiance = ofiber.LP_radial_irradiance(V, b, 0, r)
    assert 2 * np.trapezoid(irradiance * r, r) == pytest.approx(1, rel=1e-6)
    assert irradiance[0] == pytest.approx(1 / special.j1(j) ** 2, rel=3 / V)

    # V d2(bV)/dV2 for b = 1 - (j/V)**2 (1 - 1/V)**2 is -2 (j/V)**2 to leading order
    assert ofiber.V_d2bV_by_V(V, 0) == pytest.approx(-2 * (j / V) ** 2, rel=10 / V)


@pytest.mark.parametrize("V, ell, em", [(2.4, 0, 1), (6.5, 1, 1), (12.5, 3, 2)])
def test_lp_field_has_a_continuous_slope_at_the_core_boundary(V, ell, em):
    """Verify psi' matches across the boundary, the condition that selects the modes."""
    b = ofiber.LP_mode_value(V, ell, em)
    h = 1e-4

    def slope(direction):
        r = 1 + direction * h * np.arange(4)
        # the sample on the boundary itself is continuous, so either side may supply it
        f = ofiber.LP_radial_field(V, b, ell, r)
        return direction * (-11 * f[0] + 18 * f[1] - 9 * f[2] + 2 * f[3]) / (6 * h)

    assert slope(-1) == pytest.approx(slope(1), rel=1e-6)


@pytest.mark.parametrize("V, ell, em", [(2.4, 0, 1), (6.5, 1, 1), (6.5, 0, 2), (12.5, 3, 2)])
def test_far_field_carries_the_power_of_the_near_field(V, ell, em):
    """Verify power is conserved between the mode and its far-field pattern."""
    b = ofiber.LP_mode_value(V, ell, em)
    W = V * np.sqrt(b)

    def near(r):
        return ofiber.LP_radial_field(V, b, ell, r) ** 2 * r

    # for a=r=1 the irradiance at phi=0 is (k F)**2, where F is the transform of a
    # field equal to one at the core boundary; k only sets the largest k a sin(theta)
    k = 100.0

    def far(kasin):
        theta = np.arcsin(kasin / k)
        return ofiber.FF_irradiance_x(1.0, theta, 0.0, ell, 2 * np.pi / k, 1.0, V, b) / k**2 * kasin

    near_power = quad(near, 0, 1)[0] + quad(near, 1, 1 + 40 / W)[0]
    far_power = sum(quad(far, start, start + 5)[0] for start in range(0, 100, 5))
    boundary = ofiber.LP_radial_field(V, b, ell, 1.0) ** 2
    assert far_power * boundary == pytest.approx(near_power, rel=1e-5)


def _first_far_field_node(V, ell, em, kasin):
    """
    Bracket the first zero of the Hankel transform of a mode by quadrature.

    Args:
        V:     V-parameter of the fiber                [-]
        ell:   azimuthal mode number                   [-]
        em:    radial mode number                      [-]
        kasin: increasing trial values of k a sin(theta)

    Returns:
        the pair of trial values that enclose the zero
    """
    b = ofiber.LP_mode_value(V, ell, em)
    nodes, weights = np.polynomial.legendre.leggauss(200)
    edges = np.array([0, 1, 1 + 40 / (V * np.sqrt(b))])
    r = np.concatenate([lo + (hi - lo) * (1 + nodes) / 2 for lo, hi in zip(edges[:-1], edges[1:])])
    w = np.concatenate([(hi - lo) * weights / 2 for lo, hi in zip(edges[:-1], edges[1:])])
    field = ofiber.LP_radial_field(V, b, ell, r)
    transform = np.array([np.sum(w * r * field * special.jv(ell, k * r)) for k in kasin])
    i = np.nonzero(transform[:-1] * transform[1:] < 0)[0][0]
    return kasin[i], kasin[i + 1]


@pytest.mark.parametrize("V, ell, em", [(2.4, 0, 1), (6.5, 1, 1), (6.5, 0, 2), (50.0, 10, 1)])
def test_far_field_node_is_the_first_zero_of_the_hankel_transform(V, ell, em):
    """Verify FF_node_polar_angle() falls on the first zero found by quadrature."""
    lo, hi = _first_far_field_node(V, ell, em, np.arange(0.5, 30, 0.05))
    assert lo <= ofiber.FF_node_polar_angle(V, ell, em) <= hi


@pytest.mark.parametrize("V, ell, em", [(50.0, 25, 1), (50.0, 40, 1), (80.0, 40, 2)])
def test_far_field_node_is_found_for_a_mode_of_high_order(V, ell, em):
    """Verify the node of a high-order mode is found however large its angle."""
    lo, hi = _first_far_field_node(V, ell, em, np.arange(0.6 * ell, 60, 0.05))
    assert lo <= ofiber.FF_node_polar_angle(V, ell, em) <= hi


@pytest.mark.parametrize("V", [1.5, 2.4, 5.0])
def test_petermann_radius_matches_its_defining_integrals(V):
    """Verify PetermannW() against quadrature of psi**2 and psi'**2."""
    b = ofiber.LP_mode_value(V, 0, 1)
    U, W = V * np.sqrt(1 - b), V * np.sqrt(b)

    def integrate(core, clad):
        return quad(core, 0, 1)[0] + quad(clad, 1, 1 + 40 / W)[0]

    power = integrate(
        lambda r: (special.jv(0, U * r) / special.jv(0, U)) ** 2 * r,
        lambda r: (special.kv(0, W * r) / special.kv(0, W)) ** 2 * r,
    )
    slope = integrate(
        lambda r: (U * special.jvp(0, U * r) / special.jv(0, U)) ** 2 * r,
        lambda r: (W * special.kvp(0, W * r) / special.kv(0, W)) ** 2 * r,
    )
    assert ofiber.PetermannW(V) == pytest.approx(np.sqrt(2 * power / slope), rel=1e-7)


@pytest.mark.parametrize("w1, w2, u", [(5e-6, 5e-6, 2e-6), (4e-6, 6e-6, 0.0), (4e-6, 6e-6, 3e-6)])
def test_transverse_loss_is_the_overlap_of_two_gaussians(w1, w2, u):
    """Verify eqn 8.69 by integrating exp(-r**2/w**2) fields numerically."""
    x = np.linspace(-40e-6, 40e-6, 4001)
    dx = x[1] - x[0]

    def overlap(offset):
        f1 = np.exp(-(x**2) / w1**2)
        f2 = np.exp(-((x - offset) ** 2) / w2**2)
        return np.sum(f1 * f2) * dx / np.sqrt(np.sum(f1**2) * np.sum(f2**2)) / dx

    power = (overlap(u) * overlap(0.0)) ** 2
    assert ofiber.transverse_misalignment_loss_db(w1, w2, u) == pytest.approx(-10 * np.log10(power), rel=1e-9)


def test_angular_loss_is_the_overlap_with_a_tilted_wavefront():
    """Verify eqn 8.75 by integrating against the phase exp(i k n theta x)."""
    n, w, theta, lam = 1.45, 5e-6, np.radians(1.5), 1.3e-6
    x = np.linspace(-40e-6, 40e-6, 4001)
    irradiance = np.exp(-2 * x**2 / w**2)
    tilted = irradiance * np.exp(2j * np.pi * n * theta * x / lam)
    power = abs(tilted.sum() / irradiance.sum()) ** 2
    assert ofiber.angular_misalignment_loss_db(n, w, theta, lam) == pytest.approx(-10 * np.log10(power), rel=1e-9)


def test_longitudinal_loss_is_the_overlap_after_free_propagation():
    """
    Verify eqn 8.81 by propagating the plane-wave spectrum of a Gaussian.

    The spectrum of exp(-r**2/w**2) is exp(-q**2 w**2/4), and over a distance D
    each component gains the paraxial phase q**2 D/(2 n k0).
    """
    n, w, D, lam = 1.0, 5e-6, 80e-6, 1.3e-6
    q = np.linspace(0, 12 / w, 20001)
    spectrum = np.exp(-(q**2) * w**2 / 2) * q
    phase = np.exp(1j * q**2 * D * lam / (4 * np.pi * n))
    power = abs(np.trapezoid(spectrum * phase, q) / np.trapezoid(spectrum, q)) ** 2
    assert ofiber.longitudinal_misalignment_loss_db(n, w, D, lam) == pytest.approx(-10 * np.log10(power), rel=1e-6)


# --------------------------------------------------------------------------
# planar waveguides
# --------------------------------------------------------------------------


@pytest.mark.physverify
@pytest.mark.parametrize("V, mode, length", [(5.0, 0, 6), (5.0, 1, 10), (16.0, 3, 4), (16.0, 4, 4)])
def test_te_eigenvalues_match_a_finite_element_solution(V, mode, length):
    """Verify finite elements converge at second order onto the TE modes."""
    b = ofiber.TE_propagation_constant(V, mode)
    grids = [40, 80, 160, 320]
    errors = [_fem_eigenvalue(V / 2, mode // 2, n, length, odd=mode % 2 == 1) - b for n in grids]
    _assert_order([1 / n for n in grids], errors, 2)


@pytest.mark.physverify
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


@pytest.mark.parametrize("V", [50.0, 1000.0])
def test_every_slab_mode_above_cutoff_is_found(V):
    """Verify mode m is found whenever V exceeds its cutoff at m*pi."""
    guided = int(V // np.pi) + 1
    assert np.count_nonzero(ofiber.TE_crossings(V)) == guided
    assert np.count_nonzero(ofiber.TM_crossings(V, 3.5, 1.45)) == guided


@pytest.mark.physverify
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


# --------------------------------------------------------------------------
# dispersion
# --------------------------------------------------------------------------


@pytest.mark.physverify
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


# --------------------------------------------------------------------------
# graded-index routines
# --------------------------------------------------------------------------


@pytest.mark.physverify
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


@pytest.mark.physverify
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


def test_transverse_location_solves_the_ray_equation():
    """Verify eqn 4.13 against numerical integration of the paraxial ray equation."""
    n1, theta, Delta, a = 1.46, 0.1, 0.01, 25e-6
    beta = n1 * np.cos(theta)

    def ray(_z, y):  # x and z in units of a
        return [y[1], -2 * n1**2 * Delta * y[0] / beta**2]

    z = np.linspace(0, 150, 301)
    path = solve_ivp(ray, (0, 150), [0, np.tan(theta)], method="DOP853", t_eval=z, rtol=1e-11, atol=1e-13)
    assert np.allclose(ofiber.transverse_location(n1, theta, Delta, a, z * a) / a, path.y[0], atol=1e-8, rtol=0)


def test_ray_invariant_is_conserved_along_the_path():
    """Verify n(x)*cos(angle) stays at its launch value, using profile and path together."""
    n1, theta, Delta, a = 1.46, 0.1, 0.01, 25e-6
    z, h = np.linspace(0, 150 * a, 301), 1e-3 * a
    x = ofiber.transverse_location(n1, theta, Delta, a, z)
    ahead = ofiber.transverse_location(n1, theta, Delta, a, z + h)
    behind = ofiber.transverse_location(n1, theta, Delta, a, z - h)
    angle = np.arctan((ahead - behind) / (2 * h))
    index = ofiber.power_law_profile(n1, n1 * np.sqrt(1 - 2 * Delta), 2, a, x)
    assert np.allclose(index * np.cos(angle), n1 * np.cos(theta), rtol=1e-8)


@pytest.mark.parametrize("q", [1.0, 1.8, 2.0, 4.0, 10.0])
@pytest.mark.parametrize("P", [0.0, 0.1, -0.2])
def test_ray_delay_matches_integration_along_the_ray(q, P):
    """
    Verify eqn 5.4 by integrating the group index along a ray.

    Differentiating n**2 = n1**2 (1 - 2 Delta r**q) with respect to wavelength
    gives n N = n1 N1 [1 - 2 Delta r**q (1 - P/2)], where P is
    (n1/N1)(lambda/Delta) dDelta/dlambda.  Since ds = n dz/beta, the delay per
    unit length is the average of n N along z divided by beta c, and dz is
    proportional to dr/sqrt(n**2 - beta**2).
    """
    n1, N1, Delta, beta = 1.46, 1.475, 0.01, 1.452
    turn = ((1 - (beta / n1) ** 2) / (2 * Delta)) ** (1 / q)

    def dz(u):  # r = turn*sin(u) removes the singularity at the turning point
        r = turn * np.sin(u)
        return turn * np.cos(u) / np.sqrt(n1**2 * (1 - 2 * Delta * r**q) - beta**2)

    def delay(u):
        r = turn * np.sin(u)
        return n1 * N1 * (1 - 2 * Delta * r**q * (1 - P / 2)) * dz(u)

    nodes, weights = np.polynomial.legendre.leggauss(200)
    u = np.pi / 4 * (1 + nodes)
    expected = np.sum(weights * delay(u)) / np.sum(weights * dz(u)) / beta / C0
    assert ofiber.ray_delay(n1, q, beta, N1 - n1, P) == pytest.approx(expected, rel=1e-8)


# --------------------------------------------------------------------------
# coefficient tables
# --------------------------------------------------------------------------


@pytest.mark.parametrize("name, nd, Vd", SCHOTT_CATALOGUE)
def test_schott_glass_matches_the_published_index_and_abbe_number(name, nd, Vd):
    """Verify a table row reproduces n_d and V_d to the digits Schott publishes."""
    coef = ofiber.glass(ofiber.find_glass(name))
    d, F, C = (ofiber.n(coef, lam) for lam in (587.5618e-9, 486.1327e-9, 656.2725e-9))
    assert d == pytest.approx(nd, abs=6e-6)
    assert (d - 1) / (F - C) == pytest.approx(Vd, abs=6e-3)


def test_every_schott_glass_is_compared_with_the_catalogue():
    """Verify no Schott row of the table escapes the comparison above."""
    names = [str(name) for name in ofiber.ALL_GLASS_NAMES]
    schott = ["N-BK7"] + names[names.index("CaF2") + 1 :]
    assert [row[0] for row in SCHOTT_CATALOGUE] == schott


@pytest.mark.parametrize("name, B1, L1, B2, L2, B3, L3", PUBLISHED_SELLMEIER)
def test_crystal_and_silica_rows_match_the_published_constants(name, B1, L1, B2, L2, B3, L3):
    """Verify the index from each row against the constants in the original paper."""
    lam = np.linspace(0.45, 1.6, 24)
    expected = np.sqrt(1 + sum(B * lam**2 / (lam**2 - L**2) for B, L in ((B1, L1), (B2, L2), (B3, L3))))
    assert np.allclose(ofiber.n(ofiber.glass(ofiber.find_glass(name)), lam * 1e-6), expected, rtol=0, atol=1e-6)
