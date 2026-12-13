# pylint: disable=invalid-name
# pylint: disable=no-name-in-module
# pylint: disable=consider-using-f-string
# pylint: disable=too-many-arguments
# pylint: disable=no-member

"""
Useful routines for step-index cylindrical waveguides.

See <https://ofiber.readthedocs.io> for usage examples.

Based on chapter 8 of A. Ghatak, K. Thyagarajan, An Introduction to Fiber
Optics, Cambridge University Press, 1998 as well as Chen, Foundations for
Guided-Wave Optics, Wiley-Interscience, 2007.

Functions to calculate and plot modes for step index fibers.  Specifically::

    LP_mode_value(V, ell, em)
    LP_mode_values(V, ell)
    LP_core_irradiance(V, b, ell)
    LP_clad_irradiance(V, b, ell)
    LP_total_irradiance(V, b, ell)
    LP_radial_field(V, b, ell, r_over_a)
    LP_radial_irradiance(V, b, ell, r_over_a)
    gaussian_envelope_Omega(V)
    gaussian_radial_irradiance(V, r_over_a)
    plot_LP_modes(V, ell)

Functions to estimate losses::

    angular_misalignment_loss_db(n, w, theta, lambda0)
    bending_loss_db(n1, Delta, a, Rc, lambda0)
    longitudinal_misalignment_loss_db(n1, w, D, lambda0)
    transverse_misalignment_loss_db(w1, w2, u)

Functions to find equivalent core diameters::

    MFR(V)
    MFD(V)
    PetermannW(V)
    PetermannW_Approx(V)

And finally, a couple of routines to help with waveguide dispersion
calculations::

    V_d2bV_by_V(V, ell)
    V_d2bV_by_V_Approx(V, ell)
"""

import numpy as np
import matplotlib.pyplot as plt
import scipy.optimize
from scipy import special

# dB per neper; transverse and longitudinal losses below reach the same
# factor through np.log10, so keep this exact rather than rounding it
_DB_PER_NEPER = 10 / np.log(10)

# K_l(W) is evaluated below as special.kve = exp(W)*K_l(W).  The scaling cancels
# in ratios, while the unscaled K_l(W) underflows to zero for W above about 700

__all__ = (
    "LP_mode_value",
    "LP_mode_values",
    "plot_LP_modes",
    "LP_core_irradiance",
    "LP_clad_irradiance",
    "LP_total_irradiance",
    "LP_radial_field",
    "LP_radial_irradiance",
    "gaussian_envelope_Omega",
    "gaussian_radial_irradiance",
    "transverse_misalignment_loss_db",
    "angular_misalignment_loss_db",
    "longitudinal_misalignment_loss_db",
    "bending_loss_db",
    "MFR",
    "MFD",
    "PetermannW",
    "PetermannW_Approx",
    "V_d2bV_by_V",
    "V_d2bV_by_V_Approx",
    "FF_polar_irradiance_x",
    "FF_irradiance_x",
    "FF_node_polar_angle",
)


def _K_ratio(ell, W):
    """
    Calculate K_(ell-1)(W) / K_ell(W) without overflow.

    K_ell(W) overflows for large ell and small W, but this ratio does not.  Where
    that happens, the ratio is built up from K_0/K_1 using the recurrence
    K_(m+1) = K_(m-1) + (2*m/W) * K_m.

    Args:
        ell:    order of the denominator (integer)  [-]
        W:      argument of the Bessel functions    [-]

    Returns:
        ratio of adjacent modified Bessel functions [-]
    """
    K_ell = special.kve(ell, W)
    overflow = np.isinf(K_ell)
    with np.errstate(invalid="ignore"):
        direct = special.kve(ell - 1, W) / K_ell
    if not np.any(overflow):
        return direct

    if ell < 0:  # K_(-m) = K_m turns this into the reciprocal of a positive order
        return 1 / _K_ratio(1 - ell, W)

    ratio = special.kve(0, W) / special.kve(1, W)
    for m in range(1, int(ell)):
        ratio = 1 / (ratio + 2 * m / W)
    return np.where(overflow, ratio, direct)[()]


def _K_decay(ell, W, r):
    """
    Calculate K_ell(W*r) / K_ell(W) for r>=1 without overflow.

    When K_ell(W) overflows, the ratio is the same one for K_0 multiplied by
    the growth of K_m/K_(m-1) at W*r relative to W, for every m up to ell.

    Args:
        ell:    order of the Bessel functions (integer)  [-]
        W:      argument at the core boundary (scalar)   [-]
        r:      (radial position)/(core radius), r>=1    [-]

    Returns:
        cladding field relative to the core boundary     [-]
    """
    scale = np.exp(-W * (r - 1))
    if np.isfinite(special.kve(ell, W)):
        return special.kve(ell, W * r) / special.kve(ell, W) * scale

    decay = special.kve(0, W * r) / special.kve(0, W) * scale
    for m in range(1, abs(int(ell)) + 1):
        decay = decay * _K_ratio(m, W) / _K_ratio(m, W * r)
    return decay


def _LHS_eqn_8_40(b, V, ell):
    """
    Calculate the left hand side of the eigenvalue eqn 8.40 in Ghatak.

    Also works for ell=0 (but is multiplied by -1 relative to eqn 8.41).
    This is private method that should not be needed outside this module.

    Args:
        b:      normalized propagation constant  [-]
        V:      V-parameter for fiber            [-]
        ell:    desired fiber mode               [-]

    Returns:
        LHS of equation 8.40                     [-]
    """
    U = V * np.sqrt(1 - b)
    return U * special.jv(ell - 1, U) / special.jv(ell, U)


def _RHS_eqn_8_40(b, V, ell):
    """
    Calculate the right hand side of the eigenvalue eqn 8.40 in Ghatak.

    Also works for ell=0 (but is multiplied by -1 relative to eqn 8.41).
    This is private method that should not be needed outside this module.

    Args:
        b:      normalized propagation constant  [-]
        V:      V-parameter for fiber            [-]
        ell:    desired fiber mode               [-]

    Returns:
        RHS of equation 8.40                     [-]
    """
    W = V * np.sqrt(b)
    return -W * _K_ratio(ell, W)


def _cyl_mode_eqn(b, *args):
    """
    Return the difference of RHS and LHS of 8.40 in Ghatak.

    This function is zero when a guided mode exists in the step index fiber.
    This is a private function and should not be needed outside this module.

    Args:
        b:      normalized propagation constant  [-]
        *args: two term array with arg[0] = V-parameter and arg[1]=desired fiber mode

    Returns:
        LHS-RHS of equation 8.40                 [-]
    """
    V = args[0]
    ell = args[1]
    g1 = _LHS_eqn_8_40(b, V, ell)
    g2 = _RHS_eqn_8_40(b, V, ell)
    return g1 - g2


def _LP_mode_value(V, ell, em):
    """
    Calculate guided b for mode (ell,em) in a circular step-index fiber.

    b is the normalized propagation constant.  Each guided mode in an optical
    fiber has a specific value of b that depends on the fiber parameter V
    and the mode number.

    If no mode exists, a value of None is returned

    The LP_lm is specified by the (ell,em) to avoid confusion between the
    number 1 and the letter l.

    For cylindrical fibers, em is a positive integer: thus there are modes
    LP_01, LP_02, but not LP_10.

    Args:
        V:   V-parameter for optical fiber    [-]
        ell: primary fiber mode   (integer)   [-]
        em:  secondary fiber mode (integer>0) [-]

    Returns:
        guided normalized propagation constant for mode (ell,em)  [-]
    """
    if ell < 0:
        ell *= -1  # negative ells are same as positive ones

    if em <= 0:
        return None  # modes start with 1, e.g., LP_01

    if V <= 0:
        return None  # V must be positive

    abit = 1e-5  # smallest b that is considered guided
    tiny = 1e-9  # relative offset that keeps U away from the poles of eqn 8.40

    # The root U=V*sqrt(1-b) lies between consecutive zeros of J_ell, which are
    # poles of the eigenvalue equation.  It approaches the upper one as 1/V, so
    # the offset is relative to U; a fixed offset in b skips the root at large V.
    jnz = special.jn_zeros(ell, em)
    lo = max(abit, 1 - (jnz[em - 1] * (1 - tiny) / V) ** 2)

    if em == 1:
        # no pole below the first root, but U must exceed the cutoff value, the
        # first zero of J_(ell-1), which is itself greater than ell-1
        U_min = max(ell - 1, min(1, V * np.sqrt(abit)))
    else:
        U_min = jnz[em - 2] * (1 + tiny)
    hi = 1 - (U_min / V) ** 2

    if hi < lo:
        return None  # no such mode

    try:
        # fields at large V magnify an error in b by about V**3, so solve to round-off
        b = scipy.optimize.brentq(_cyl_mode_eqn, lo, hi, args=(V, ell), xtol=1e-15)
    except ValueError:  # happens when both hi and lo values have same sign
        return None  # therefore no such mode exists

    return b


def LP_mode_value(V, ell, em):
    """
    Calculate guided b for mode (ell,em) in a circular step-index fiber.

    b is the normalized propagation constant.  Each guided mode in an optical
    fiber has a specific value of b that depends on the fiber parameter V
    and the mode numbers ell and em.

    This is a wrapper function that handles V, ell, or em being possible
    arrays.  See `_LP_mode_value` for details of the calculation itself.

    Args:
        V:   V-parameter for optical fiber    [-]
        ell: primary fiber mode   (integer)   [-]
        em:  secondary fiber mode (integer>0) [-]

    Returns:
        guided normalized propagation constant for mode (ell,em)  [-]
    """
    if np.any(np.asarray(em) < 1):
        raise ValueError("The mode number 'em' must be one or greater.")

    if np.isscalar(V) + np.isscalar(ell) + np.isscalar(em) < 2:
        raise ValueError("only one of V, ell, and em can be an array")

    if not np.isscalar(V):
        b = np.zeros_like(V, dtype=float)
        for i, VV in enumerate(V):
            b[i] = LP_mode_value(VV, ell, em)
        return b

    if not np.isscalar(ell):
        b = np.zeros_like(ell, dtype=float)
        for i, ll in enumerate(ell):
            b[i] = LP_mode_value(V, ll, em)
        return b

    if not np.isscalar(em):
        b = np.zeros_like(em, dtype=float)
        for i, mm in enumerate(em):
            b[i] = LP_mode_value(V, ell, mm)
        return b

    return _LP_mode_value(V, ell, em)


def LP_mode_values(V, ell):
    """
    Calculate all guided b for mode ell in a circular step-index fiber.

    If there is no such mode, returns an empty array

    Note that in the returned array b[0] will correspond to LP_ell,1

    Args:
        V:   V-parameter for optical fiber    [-]
        ell: primary fiber mode   (integer)   [-]

    Returns:
        array of normalized propagation constant for mode ell  [-]
    """
    all_b = []
    em = 1
    while True:
        b = LP_mode_value(V, ell, em)
        if b is None:
            break
        all_b.append(b)
        em += 1

    return np.asarray(all_b)


def plot_LP_modes(V, ell):
    """
    Produce a plot show possible eigenvalue solutions for step index fiber.

    The solutions correspond to places where the curves cross one another.  No
    crossing means that there is no guided mode for that mode value.

    Args:
        V:   V-parameter for optical fiber    [-]
        ell: primary fiber mode   (integer)   [-]

    Returns:
        graph for mode ell   [matplotlib.pyplot object]
    """
    abit = 1e-5
    pltmin = -2 * V
    pltmax = 2 * V

    b = np.linspace(abit, 1 - abit, 251)

    g1 = _LHS_eqn_8_40(b, V, ell)
    g2 = _RHS_eqn_8_40(b, V, ell)

    # remove points so confusing vertical retrace lines are not shown
    np.place(g1, g1 < pltmin, np.nan)
    np.place(g2, g2 < pltmin, np.nan)

    plt.plot([0, 1], [0, 0], ":k")
    plt.plot(b, g1)
    plt.plot(b, g2)

    # plot and label all the crossings
    all_b = LP_mode_values(V, ell)
    for i, bb in enumerate(all_b):
        y = _LHS_eqn_8_40(bb, V, ell)
        plt.scatter([bb], [y], s=30)
        plt.annotate(r"   LP$_{%d%d}$" % (ell, i + 1), xy=(bb, y), va="top")

    plt.title(r"Modes for $\ell$=%d when V=%.3f" % (ell, V))
    plt.xlabel("b")
    plt.ylim(pltmin, pltmax)
    plt.xlim(0, 1)

    return plt


def LP_core_irradiance(V, b, ell):
    """
    Calculate the core irradiance for a step-index fiber.

    See Ghatak equation 8.56.  The returned value is the total
    core power divided by the area of the core.

    Args:
        V:      V-parameter for fiber            [-]
        b:      normalized propagation constant  [-]
        ell:    desired fiber mode               [-]

    Returns:
        total core power over core area          [-]
    """
    U = V * np.sqrt(1 - b)
    return 1 - special.jv(ell + 1, U) * special.jv(ell - 1, U) / special.jv(ell, U) ** 2


def LP_clad_irradiance(V, b, ell):
    """
    Calculate the cladding irradiance for a step-index fiber.

    See Ghatak equation 8.57.  The returned value is the total
    cladding power divided by the area of the core.

    Args:
        V:      V-parameter for fiber            [-]
        b:      normalized propagation constant  [-]
        ell:    desired fiber mode               [-]

    Returns:
        total cladding power over core area      [-]
    """
    W = V * np.sqrt(b)
    return _K_ratio(ell, W) / _K_ratio(ell + 1, W) - 1


def LP_total_irradiance(V, b, ell):
    """
    Calculate the total irradiance for a step-index fiber.

    See Ghatak equation 8.58.  The returned value is the total
    power (cladding + core) divided by the area of the core.

    Args:
        V:      V-parameter for fiber            [-]
        b:      normalized propagation constant  [-]
        ell:    desired fiber mode               [-]

    Returns:
        total power over core area               [-]
    """
    U = V * np.sqrt(1 - b)
    W = V * np.sqrt(b)
    return V**2 / U**2 * _K_ratio(ell, W) / _K_ratio(ell + 1, W)


def LP_radial_field(V, b, ell, r_over_a):
    """
    Calculate the normalized field in a step-index fiber.

    Args:
        V:        V-parameter for fiber            [-]
        b:        normalized propagation constant  [-]
        ell:      desired fiber mode               [-]
        r_over_a: (radial position)/(core radius)  [-]

    Returns:
        normalized field at point r_over_a         [-]
    """
    U = V * np.sqrt(1 - b)
    W = V * np.sqrt(b)
    r = abs(r_over_a)  # same value for negative radii

    A = special.jv(ell, U * r) / special.jv(ell, U)
    r_clad = np.maximum(r, 1)  # B is only used in the cladding
    B = _K_decay(ell, W, r_clad)
    values = np.where(r < 1, A, B)
    return values / np.sqrt(LP_total_irradiance(V, b, ell))


def LP_radial_irradiance(V, b, ell, r_over_a):
    """
    Calculate the normalized irradiance in a step-index fiber.

    The normalization is done such that
    integral_over_space/(area of core) = 1
    or
    2*np.trapezoid(LP(r_over_a)*r_over_a, r_over_a) =1

    Args:
        V:        V-parameter for fiber            [-]
        b:        normalized propagation constant  [-]
        ell:      desired fiber mode               [-]
        r_over_a: (radial position)/(core radius)  [-]

    Returns:
        normalized irradiance at points r_over_a   [-]
    """
    field = LP_radial_field(V, b, ell, r_over_a)
    return field**2


def gaussian_envelope_Omega(V):
    """
    Calculate the normalized irradiance in a step-index fiber.

    The normalization is done assuming
    the Gaussian envelope approximation for the LP_01 mode.

    Args:
        V:        V-parameter for fiber            [-]

    Returns:
        Omega_over_core_radius                     [-]
    """
    b = LP_mode_value(V, 0, 1)
    U = V * np.sqrt(1 - b)
    W = V * np.sqrt(b)
    Omega_over_a = special.jv(0, U) * V / U * special.kve(1, W) / special.kve(0, W)
    return Omega_over_a


def gaussian_radial_irradiance(V, r_over_a):
    """
    Calculate the normalized irradiance in a step-index fiber.

    The normalization is done assuming
    the Gaussian envelope approximation for the LP_01 mode. The result
    is normalized such that
    np.trapezoid(Gaussian(r_over_a)*r_over_a, r_over_a) = 1/2

    Args:
        V:        V-parameter for fiber            [-]
        r_over_a: (radial position)/(core radius)  [-]

    Returns:
        normalized irradiance at points r_over_a   [-]
    """
    Omega_over_a = gaussian_envelope_Omega(V)
    return 1 / Omega_over_a**2 * np.exp(-(r_over_a**2) / Omega_over_a**2)


def transverse_misalignment_loss_db(w1, w2, u):
    """
    Calculate the loss due to transverse fiber misalignment.

    See Ghatak eqn 8.69

    Args:
        w1:      mode field radius of first fiber  [m]
        w2:      mode field radius of second fiber [m]
        u:       transverse misalignment           [m]

    Returns:
        transverse misalignment loss in dB         [-]
    """
    sq = w1**2 + w2**2
    loss = (2 * w1 * w2 / sq) ** 2 * np.exp(-2 * u**2 / sq)
    return -10 * np.log10(loss)


def angular_misalignment_loss_db(n, w, theta, lambda0):
    """
    Calculate the loss due to angular fiber misalignment.

    See Ghatak eqn 8.75

    Args:
        n:        index of medium between fiber ends [-]
        w:        mode field radius                  [m]
        theta:    angular misalignment               [radians]
        lambda0:  wavelength in vacuum               [m]

    Returns:
        angular misalignment loss in dB    [-]
    """
    return _DB_PER_NEPER * (np.pi * w * theta * n / lambda0) ** 2


def longitudinal_misalignment_loss_db(n, w, D, lambda0):
    """
    Calculate the loss due to longitudinal fiber misalignment.

    See Ghatak eqn 8.81

    Args:
        n:        index of medium between fiber ends [-]
        w:        mode field radius                  [m]
        D:        longitudinal fiber separation      [m]
        lambda0:  wavelength in vacuum               [m]

    Returns:
        longitudinal misalignment loss dB       [-]
    """
    dhat = D * lambda0 / (2 * np.pi * n * w**2)
    return 10 * np.log10(1 + dhat**2)


def _bending_loss_db_scalar(n1, Delta, a, Rc, lambda0):
    """
    Calculate the bending loss in dB/m.

    The bending loss is given by eqn 10.29 in Ghatak.  This private method
    only works for scalar values.

    Args:
        a:        core radius                 [m]
        n1:       core index                  [-]
        Delta:    refractive index difference [-]
        Rc:       radius of curvature in      [m]
        lambda0:  wavelength in vacuum in     [m]

    Returns:
        bending loss in dB/m                  [1/m]
    """
    k0 = 2 * np.pi / lambda0
    V = k0 * a * n1 * np.sqrt(2 * Delta)
    b = LP_mode_value(V, 0, 1)
    if b is None:
        return np.nan
    U = V * np.sqrt(1 - b)
    W = V * np.sqrt(b)
    val = _DB_PER_NEPER * np.sqrt(np.pi / 4 / a / Rc)
    val *= (U / V / special.kve(1, W)) ** 2
    val *= W**-1.5
    # the 2*W undoes the exp(W) scaling of kve in the squared denominator
    val *= np.exp(2 * W - 2 * W**3 * Rc / 3 / k0**2 / a**3 / n1**2)
    return val


def bending_loss_db(n1, Delta, a, Rc, lambda0):
    """
    Calculate the bending loss in dB/m.

    This is a convenience method that works when a is an array.

    Args:
        a:        core radius                 [m]
        n1:       core index                  [-]
        Delta:    refractive index difference [-]
        Rc:       radius of curvature in      [m]
        lambda0:  wavelength in vacuum in     [m]

    Returns:
        bending loss in dB/m                  [1/m]
    """
    if np.isscalar(a):
        alpha = _bending_loss_db_scalar(n1, Delta, a, Rc, lambda0)
    else:
        alpha = np.empty_like(a, dtype=float)
        for i, aa in enumerate(a):
            alpha[i] = _bending_loss_db_scalar(n1, Delta, aa, Rc, lambda0)
    return alpha


def MFR(V):
    """
    Approximate the mode field radius for a step-index single mode fiber.

    The approximation is fairly accurate for V>1. In the multimode range
    (V > 2.405), it applies to the fundamental mode.

    D. Marcuse, "Loss analysis of single-mode fiber splices", Bell Syst.
    Tech. J., 56, 703 (1977)

    Args:
        V:      V-parameter of the fiber                            [--]

    Returns:
        approximate mode field radius normalized by the core radius [--]
    """
    return 0.65 + 1.619 * V**-1.5 + 2.879 * V**-6


def MFD(V):
    """
    Approximate the mode field diameter for a step-index single mode fiber.

    See MFR() for details.

    Args:
        V:      V-parameter of the fiber                              [--]

    Returns:
        approximate mode field diameter normalized by the core radius [--]
    """
    return 2 * MFR(V)


def _PetermannW_scalar(V):
    """
    Calculate the Petermann-2 radius for a step-index fiber.

    This private method only works when V is a scalar.

    Args:
        V:      V-parameter of the fiber                          [--]

    Returns:
        approximate Petermann-2 radius normalized by core radius  [--]
    """
    b = LP_mode_value(V, 0, 1)
    if b is None:
        return np.nan
    U = V * np.sqrt(1 - b)
    W = V * np.sqrt(b)
    denom = W * special.jv(0, U)
    return np.sqrt(2) * special.jv(1, U) / denom


def PetermannW(V):
    """
    Calculate the Petermann-2 radius for a step-index fiber.

    This is a convenience function that works when V is an array.

    Args:
        V:      V-parameter of the fiber                          [--]

    Returns:
        approximate Petermann-2 radius normalized by core radius  [--]
    """
    if np.isscalar(V):
        wp = _PetermannW_scalar(V)
    else:
        wp = np.empty_like(V, dtype=float)
        for i, VV in enumerate(V):
            wp[i] = _PetermannW_scalar(VV)
    return wp


def PetermannW_Approx(V):
    """
    Approximate the Petermann-2 radius for a step-index fiber.

    The approximation is valid for single mode fibers (1.5<V<2.5).  The result
    is the ratio of the Petermann-2 radius to the core radius.

    C. D. Hussey and F. Martinez, “Approximate analytical forms for
       the propagation characteristics of single-mode optical fibres”,
       Electron. Lett. 21, 1103 (1985).

    Args:
        V:      V-parameter of the fiber                          [--]

    Returns:
        approximate Petermann-2 radius normalized by core radius  [--]
    """
    return MFR(V) - 0.016 - 1.567 * V**-7


def _V_d2bV_by_V_scalar(V, ell):
    """
    Calculate V*d^2(bV)/dV^2 for mode ell of a step-index fiber.

    This private function only works for scalar values of V and ell. It
    finds V*d^2(bV)/dV^2 for mode ell of a step-index fiber using eqn 10.14

    If the mode is not guided then nan is returned.  Zero would be
    indistinguishable from a fiber that simply has no waveguide dispersion.

    Args:
        V:   V-parameter of the fiber     [--]
        ell: azimuthal mode number.

    Returns:
        V*d^2(bV)/dV^2, or nan if mode ell is not guided   [--]
    """
    b = LP_mode_value(V, ell, 1)
    if b is None:
        return np.nan

    U = V * np.sqrt(1 - b)
    W = V * np.sqrt(b)

    below = _K_ratio(ell, W)  # K_(ell-1)/K_ell
    above = 1 / _K_ratio(ell + 1, W)  # K_(ell+1)/K_ell
    kappa_ell = 1 / (below * above)
    summ = 3 * W**2 - 2 * kappa_ell * (W**2 - U**2)
    val = W * (W**2 + U**2 * kappa_ell) * (kappa_ell - 1)
    val *= below + above
    summ += val
    return 2 * U**2 * kappa_ell / V**2 / W**2 * summ


def V_d2bV_by_V(V, ell):
    """
    Calculate V*d^2(bV)/dV^2 for mode ell of a step-index fiber.

    This value is needed to determine the waveguide dispersion.  This
    routine is a convenience function that works when V is an array.

    Entries where mode ell is not guided come back as nan.

    Args:
        V:      V-parameter of the fiber     [--]
        ell: azimuthal mode number.

    Returns:
        V*d^2(bV)/dV^2, or nan where mode ell is not guided   [--]
    """
    if np.isscalar(V):
        return _V_d2bV_by_V_scalar(V, ell)

    v_by_v = np.empty_like(V, dtype=float)
    for i, VV in enumerate(V):
        v_by_v[i] = _V_d2bV_by_V_scalar(VV, ell)

    return v_by_v


def V_d2bV_by_V_Approx(V):
    """
    Approximate V*d^2(bV)/dV^2 for single mode fiber.

    This value is needed to determine the waveguide dispersion.  This
    approximation is for the fundamental mode in the fiber and is good
    to 1% when 1.35<V<2.08, degrading to 6% by V=2.4.
    Approximation by Marcuse (1979)

    Args:
        V:      V-parameter of the fiber     [--]

    Returns:
        V*d^2(bV)/dV^2                       [--]
    """
    return 0.080 + 0.549 * (2.834 - V) ** 2


def _FF_polar_x(kasin, V, ell, b):
    """
    Polar component of the far-field irradiance polarized in the x-direction.

    This implements equation 10.13 from Chen, Foundations for Guided-Wave Optics,
    Wiley-Interscience, 2007.  Use FF_irradiance_x() below to get the far-field
    irradiance.

    The polar angle is measured from the optical axis of the fiber.

    The product ka is dimensionless and is the product k * a = 2𝜋a/λ

    Args:
        ell: azimuthal mode number.
        kasin: wavenumber * fiber radius * sin(theta), where
              theta: polar angle to calculate the field (radians).
        V: normalized frequency parameter of the fiber.
        b: normalized propagation constant.

    Returns:
        The calculated polar field distribution
    """
    ell = np.abs(ell)  # negative ells are same as positive ones
    Vb = V * np.sqrt(1 - b)
    ell1 = ell + 1

    Flnumer = kasin * special.jv(ell1, kasin) - Vb * special.jv(ell1, Vb) * (
        special.jv(ell, kasin) / special.jv(ell, Vb)
    )
    Fldenom = (Vb**2 - kasin**2) * (V**2 * b + kasin**2)

    # Both factors vanish at kasin=Vb.  The far-field transform is continuous
    # there, so use the limit from differentiating numerator and denominator.
    numerator_slope = (
        special.jv(ell1, Vb)
        + Vb * special.jvp(ell1, Vb)
        - Vb * special.jv(ell1, Vb) * special.jvp(ell, Vb) / special.jv(ell, Vb)
    )
    limit = numerator_slope / (-2 * Vb * V**2)
    with np.errstate(divide="ignore", invalid="ignore"):
        result = Flnumer / Fldenom
    return np.where(np.isclose(kasin, Vb, rtol=1e-8, atol=0), limit, result)


def FF_irradiance_x(r, theta, phi, ell, lambda0, a, V, b):
    """
    Normalized far-field irradiance polarized in the x-direction.

    This calculation is based eqn 10.12 for the far-field from Chen,
    Foundations for Guided-Wave Optics, Wiley-Interscience, 2007.

    The magnitude of the field is squared and normalized by the square
    of the electric field magnitude.

    Args:
        r: radial distance from the fiber axis (microns).
        theta: polar angle in radians.
        phi: azimuthal angle in radians.
        ell: azimuthal mode number.
        lambda0: wavelength of light in the medium (microns).
        a: Radius of the fiber core (microns).
        V: normalized frequency parameter of the fiber.
        b: normalized propagation constant.

    Returns:
        The irradiance pattern as a function of r, theta, and phi.
    """
    k = 2 * np.pi / lambda0
    kasin = k * a * np.sin(theta)
    FF_ell = _FF_polar_x(kasin, V, ell, b)
    FF = FF_ell * (k * a * V) ** 2 * np.cos(ell * phi) / (k * r)
    return FF**2


def FF_polar_irradiance_x(r, theta, ell, lambda0, a, V, b):
    """
    Integral of x-polarized far-field irradiance over all azimuthal angles.

    The magnitude of the field is squared and normalized by the square
    of the electric field magnitude. The integral of cos^2(ell*phi) over
    phi from 0 to 2𝜋 is 2𝜋 when ell is zero and 𝜋 for nonzero integer
    ell, giving a slightly simpler result than the function above.

    Args:
        r: radial distance from the fiber axis (microns).
        theta: polar angle in radians.
        ell: azimuthal mode number.
        lambda0: Wavelength of light in the medium (microns).
        a: Radius of the fiber core (microns).
        V: Normalized frequency parameter of the fiber.
        b: Normalized propagation constant.

    Returns:
        Azimuthally integrated irradiance pattern.
    """
    k = 2 * np.pi / lambda0
    kasin = k * a * np.sin(theta)
    FF_ell = _FF_polar_x(kasin, V, ell, b)
    azimuthal_integral = np.where(np.asarray(ell) == 0, 2 * np.pi, np.pi)
    return azimuthal_integral * (FF_ell * (k * a * V) ** 2 / (k * r)) ** 2


def _FF_node_polar_angle(V, ell, em):
    """
    Calculate the smallest nonzero polar angle for scalar V, ell, and em.

    Calculate the smallest nonzero polar angle Θ_N for which the far-field
    field pattern has a node (zero), for LP mode (ell,em) in a circular
    step-index fiber.

    The polar angle-dependent factor in the far-field pattern is given by
    eq. (10.13) in Chen, and here by the function _FF_polar_x.
    This angle is a standard metric of the angular spread of an optical
    fiber's output radiation.

    This private function only works for scalar values of V, ell, and em.
    The use of the public function FF_node_polar_angle is demonstrated in
    9-Far-field-irradiance.ipynb.

    b is the normalized propagation constant. Each guided mode in an optical
    fiber has a specific value of b that depends on the fiber parameter V
    and the mode numbers ell and em.

    If no mode exists, a value of np.nan is returned.

    The LP_lm is specified by (ell,em) to avoid confusion between the
    number 1 and the letter l.

    For cylindrical fibers, em is a positive integer: thus there are modes
    LP_01, LP_02, but not LP_10. If em <= 0 or V <= 0, None is returned.

    Implementation details:
    With x = k*a*sin(Θ) and U = V*sqrt(1-b), the far field vanishes where
    g(x) = g(U) for g(x) = x*J_(ell+1)(x)/J_ell(x), except at x = U itself.
    Between consecutive zeros of J_ell the function g rises from -inf to inf,
    and from 0 to inf below the first zero, so each interval has one solution.
    When em=1 the solution below the first zero of J_ell is U, which leaves the
    node between the first and second zeros.  Otherwise U lies higher up and
    the node is below the first zero.

    Args:
        V:   generalized frequency V for optical fiber (real number)    [-]
        ell: azimuthal mode number ℓ     (nonnegative integer)          [-]
        em:  radial mode number m        (positive integer)             [-]

    Returns:
        k*a*sin(Θ_N) for the first far-field zero of mode (ℓ,m)        [-]

    Note:
        This is the dimensionless product k*a*sin(Θ_N), not the angle
        Θ_N itself.  Recover the angle with arcsin(result/(k*a)).
    """
    if ell < 0:
        ell *= -1  # negative ells are same as positive ones

    if em <= 0:
        return None  # modes start with 1, e.g., LP_01

    if V <= 0:
        return None  # V must be positive

    b = LP_mode_value(V, ell, em)
    if b is None:
        return np.nan
    # This occurs when the fiber does not support the (l,m) mode for the given V

    # set up bounds for the zero search, see the implementation details above
    jnz = special.jn_zeros(ell, 2)
    if em == 1:
        lo, hi = jnz
    else:
        # g(ell) < ell while g(U) > 2*ell, so the node is above ell.  Starting
        # there also avoids the zero at 0 that every mode with ell>0 has.
        lo, hi = max(ell, 1e-5), jnz[0]

    return scipy.optimize.brentq(_FF_polar_x, lo, hi, args=(V, ell, b))  # kasinThetaN
    # We do not suppress any errors from this subroutine, as we want to know if it's working


def FF_node_polar_angle(V, ell, em):
    """
    Calculate the smallest nonzero polar angle for V, ell, and em.

    Calculate the smallest nonzero polar angle Θ_N for which the far-field
    field pattern has a node (zero), for LP mode (ell,em) in a circular
    step-index fiber.
    The polar angle-dependent factor in the far-field pattern is given by
    eq. (10.13) in Chen, and here by the function _FF_polar_x.
    This angle is a standard metric of the angular spread of an optical
    fiber's output radiation. Note however that the higher the radial
    mode number m, the smaller the fraction of the irradiance is contained
    within the first node.
    The use of this function is demonstrated in
    9-Far-field-irradiance.ipynb.

    b is the normalized propagation constant. Each guided mode in an optical
    fiber has a specific value of b that depends on the fiber parameter V
    and the mode numbers ell and em.

    If no mode exists, a value of np.nan is returned.

    The LP_lm is specified by (ell,em) to avoid confusion between the
    number 1 and the letter l.

    For cylindrical fibers, em is a positive integer: thus there are modes
    LP_01, LP_02, but not LP_10. If em <= 0 or V <= 0, None is returned.

    This is a wrapper function that handles V, ell, or em being possible
    arrays. The private function `_FF_node_polar_angle` contains the
    details of the calculation itself.

    Args:
        V:   generalized frequency V for optical fiber (real number)    [-]
        ell: azimuthal mode number ℓ     (nonnegative integer)          [-]
        em:  radial mode number m        (positive integer)             [-]

    Returns:
        k*a*sin(Θ_N) for the first far-field zero of mode (ℓ,m)        [-]

    Note:
        This is the dimensionless product k*a*sin(Θ_N), not the angle
        Θ_N itself.  Recover the angle with arcsin(result/(k*a)).
    """
    if np.any(np.asarray(em) < 1):
        raise ValueError("The mode number 'em' must be one or greater.")

    if np.isscalar(V) + np.isscalar(ell) + np.isscalar(em) < 2:
        raise ValueError("only one of V, ell, and em can be an array")

    if not np.isscalar(V):
        kasin = np.zeros_like(V, dtype=float)
        for i, VV in enumerate(V):
            kasin[i] = FF_node_polar_angle(VV, ell, em)
        return kasin

    if not np.isscalar(ell):
        kasin = np.zeros_like(ell, dtype=float)
        for i, ll in enumerate(ell):
            kasin[i] = FF_node_polar_angle(V, ll, em)
        return kasin

    if not np.isscalar(em):
        kasin = np.zeros_like(em, dtype=float)
        for i, mm in enumerate(em):
            kasin[i] = FF_node_polar_angle(V, ell, mm)
        return kasin

    return _FF_node_polar_angle(V, ell, em)
