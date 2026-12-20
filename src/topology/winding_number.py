r"""SSH winding number nu = (1/2pi) \oint d arg q(k), q(k)=t1+t2 e^{-ika}."""
import numpy as np


def winding_number(t1, t2, nk=200001):
    """Numerically integrate the phase winding of q(k) over the BZ.

    Returns a float that is 0 or +-1 for real positive hoppings. The analytic value
    with the paper's unit-cell convention is 1 if t2>t1 else 0; we return the signed
    integral and expose its absolute value for the topological classification.
    """
    k = np.linspace(-np.pi, np.pi, nk)
    q = t1 + t2 * np.exp(-1j * k)
    phi = np.unwrap(np.angle(q))
    # negate to match the paper's Eq. 10 convention (nu = +1 for t2>t1)
    return float(-(phi[-1] - phi[0]) / (2.0 * np.pi))


def analytic_winding(t1, t2):
    """Analytic winding for real positive t1,t2: 1 if |t2|>|t1| else 0."""
    return 1 if abs(t2) > abs(t1) else 0
