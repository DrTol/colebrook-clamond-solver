# -*- coding: utf-8 -*-
"""
Python/NumPy implementation of Didier Clamond's algorithm for the
Colebrook equation.

IMPORTANT ATTRIBUTION
---------------------
The numerical algorithm implemented here was developed and published by
Didier Clamond. This repository does not claim authorship of Clamond's
method. It provides a Python/NumPy implementation, input validation,
vectorized array handling, and engineering-oriented examples.

Primary method reference
------------------------
Clamond, D. (2009). Efficient Resolution of the Colebrook Equation.
Industrial & Engineering Chemistry Research, 48(7), 3665-3671.
https://doi.org/10.1021/ie801626g

Associated preprint:
https://arxiv.org/abs/0810.5564

Function
--------
f_clamond(R, K=0.0, iters=2)

Parameters
----------
R : Reynolds number, scalar or array.
    The Colebrook equation is intended for turbulent pipe flow; R >= 2300
    is therefore recommended for engineering use.
K : relative roughness epsilon / D, scalar or array.
iters : number of Clamond quartic refinement iterations.
    The default is 2, consistent with the high-accuracy implementation
    described by Clamond.

Returns
-------
Darcy-Weisbach friction factor f with the broadcasted shape of R and K.
A Python float is returned when both inputs are scalar.

Python implementation: Hakan Ibrahim Tol
Algorithm: Didier Clamond
"""

import numpy as np
import warnings

# Constants used by Clamond’s scheme
_LOG10 = np.log(10.0)                       # ln(10)
_C1 = _LOG10 / 18.574                       # 0.123968186335417556
_C2 = np.log(1.0 / 5.02) + np.log(_LOG10)   # ln(ln(10)/5.02) = -0.779397488455682028
_A  = 1.151292546497022842                  # 0.5*ln(10) used in final mapping

def f_clamond(R, K=0.0, iters: int = 2):
    """
    Compute the Darcy-Weisbach friction factor using Didier Clamond's published algorithm.

    Parameters
    ----------
    R : float or np.ndarray
        Reynolds number (R > 0; turbulent validity typically R >= 2300).
    K : float or np.ndarray, optional
        Relative roughness epsilon/D (K >= 0). Default is 0.0.
    iters : int, optional
        Number of quartic iterations (>= 0). Default 2 (per paper).

    Returns
    -------
    f : float or np.ndarray
        Darcy–Weisbach friction factor (same shape as broadcasted R and K).
    """
    scalar_input = np.isscalar(R) and np.isscalar(K)

    R = np.asarray(R, dtype=np.float64)
    K = np.asarray(K, dtype=np.float64)

    if np.any(R <= 0):
        raise ValueError("Reynolds number R must be positive.")
    if np.any(K < 0):
        raise ValueError("Relative roughness K must be non-negative.")
    if iters < 0:
        raise ValueError("iters must be >= 0.")

    # Practical validity note (Colebrook is turbulent): warn but proceed
    if np.any(R < 2300):
        warnings.warn("Colebrook equation is for turbulent flow (R >= 2300).", RuntimeWarning)

    # Vectorized initialization (X1, X2 same as paper)
    X1 = K * R * _C1                      # = K*R*ln(10)/18.574
    X2 = np.log(R) + _C2                  # = ln(R*ln(10)/5.02)

    # Initial guess F (named 'F' in Clamond's MATLAB/Fortran)
    F = X2 - 0.2

    # Ensure domain for log(X1 + F) remains valid during iterations
    # If not, raise a clear error (this should not happen for physical R,K with the standard initialization).
    def _check_log_domain(F_current):
        if np.any((X1 + F_current) <= 0.0):
            raise FloatingPointError(
                "Log domain error: X1 + F <= 0 in iteration. "
                "Check R, K values (R>3 is recommended in the paper) or reduce iters."
            )

    # Quartic iterations (usually 1–2 are enough for machine precision)
    for _ in range(iters):
        _check_log_domain(F)
        E = (np.log(X1 + F) + F - X2) / (1.0 + X1 + F)
        F = F - (1.0 + X1 + F + 0.5 * E) * E * (X1 + F) / (1.0 + X1 + F + E * (1.0 + E / 3.0))

    # Final mapping: f = ( (0.5*ln(10))/F )^2
    f = (_A / F) ** 2

    # Return scalar if input was scalar
    if scalar_input and f.shape == ():
        return float(f)
    return f
