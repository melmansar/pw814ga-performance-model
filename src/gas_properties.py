"""Temperature and fuel/air ratio dependent gas properties.

Source: Mattingly, Elements of Gas Turbine Propulsion, Section 2-11,
Eqs. 2-68 to 2-72 and Table 2-4 (p. 106). Polynomials from
McKinney (USAF), valid 300 to 4000 R (about 167 to 2222 K).

Inputs: T in K, f = fuel/air ratio (0 for air). Outputs in SI.
"""

import math
from scipy.optimize import brentq

# Mattingly Table 2-4, p. 106. T in deg R, cp in Btu/(lbm R)
AIR = [2.5020051e-1, -5.1536879e-5, 6.5519486e-8, -6.7178376e-12,
       -1.5128259e-14, 7.6215767e-18, -1.4526770e-21, 1.0115540e-25]
PROD = [7.3816638e-2, 1.2258630e-3, -1.3771901e-6, 9.9686793e-10,
        -4.2051104e-13, 1.0212913e-16, -1.3335668e-20, 7.2678710e-25]
H_REF_AIR, H_REF_PROD = -1.7558886, 30.58153        # Btu/lbm
PHI_REF_AIR, PHI_REF_PROD = 0.0454323, 0.6483398    # Btu/(lbm R)


# --- one gas on its own, English units (T in deg R) ---

def _cp_one(A, T):

    """Eq. 2-68: cp = A0 + A1 T + ... + A7 T^7
    """

    return sum(A[i] * T**i for i in range(8))


def _h_one(A, T, h_ref):

    """Eq. 2-69: h = h_ref + A0 T + A1 T^2/2 + ... + A7 T^8/8
    """

    return h_ref + sum(A[i] * T**(i + 1) / (i + 1) for i in range(8))


def _phi_one(A, T, phi_ref):

    """Eq. 2-70: phi = phi_ref + A0 ln T + A1 T + A2 T^2/2 + ... + A7 T^7/7
    """

    return phi_ref + A[0] * math.log(T) + sum(A[i] * T**i / i for i in range(1, 8))


# --- mixture of air and combustion products, SI units (T in K) ---

def cp(T, f):

    """Specific heat [J/(kg K)], Eq. 2-72b.
    """

    T_R = 1.8 * T

    return (_cp_one(AIR, T_R) + f * _cp_one(PROD, T_R)) / (1 + f) * 4186.8


def h(T, f):

    """Enthalpy [J/kg], Eq. 2-72c.
    """

    T_R = 1.8 * T

    return (_h_one(AIR, T_R, H_REF_AIR) + f * _h_one(PROD, T_R, H_REF_PROD)) / (1 + f) * 2326.0


def phi(T, f):

    """Entropy function phi [J/(kg K)], Eq. 2-72d.
    """

    T_R = 1.8 * T

    return (_phi_one(AIR, T_R, PHI_REF_AIR) + f * _phi_one(PROD, T_R, PHI_REF_PROD)) / (1 + f) * 4186.8


def R_gas(f):

    """Gas constant [J/(kg K)], Eq. 2-72a.
    """

    return 1.9857117 / (28.97 - 0.946186 * f) * 4186.8

def T_from_h(h_target, f):

    """Temperature [K] whose enthalpy is h_target [J/kg]."""

    return brentq(lambda T: h(T, f) - h_target, 170, 2200)


def T_from_phi(phi_target, f):

    """Temperature [K] whose entropy function is phi_target [J/(kg K)]."""
    
    return brentq(lambda T: phi(T, f) - phi_target, 170, 2200)