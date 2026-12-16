# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Fixed-pole parallel filters.

The filter is a sum of second-order sections that share nothing but their
input, plus a short FIR path:

    H(z) = sum_k (b0_k + b1_k z^-1) / A_k(z) + sum_m f_m z^-m

With the poles fixed, H is linear in the numerators b and FIR taps f, so
fitting them to a measurement is a linear least-squares problem. See
B. Bank, "Perceptually Motivated Audio Equalization Using Fixed-Pole
Parallel Second-Order Filters," IEEE Signal Processing Letters 15, 2008.
"""

from dataclasses import dataclass

import numpy as np
import scipy.signal as sig


def denominators(poles):
    """A_k(z) = (1 - p z^-1)(1 - p* z^-1) for each upper-half-plane pole."""
    poles = np.asarray(poles)
    return np.column_stack(
        [np.ones(poles.size), -2.0 * poles.real, np.abs(poles) ** 2]
    )


def _delay(x, n):
    """x delayed by n samples, same length."""
    if n == 0:
        return x
    return np.concatenate([np.zeros(n), x[:-n]])


@dataclass
class ParallelFilter:
    a: np.ndarray  # (sections, 3) denominators
    b: np.ndarray  # (sections, 2) numerators
    fir: np.ndarray  # (taps,) direct path

    @classmethod
    def fit(cls, x, y, poles, fir_taps=1):
        """Numerators and FIR taps that best map input x to output y.

        x is cut or zero-padded to the length of y. The fit minimises the
        squared error of the filtered x against y over that length.
        """
        y = np.asarray(y, dtype=float)
        x = np.asarray(x, dtype=float)[: y.size]
        x = np.pad(x, (0, y.size - x.size))
        a = denominators(poles)
        columns = []
        for den in a:
            u = sig.lfilter([1.0], den, x)
            columns += [u, _delay(u, 1)]
        columns += [_delay(x, m) for m in range(fir_taps)]
        basis = np.column_stack(columns)
        coeffs, *_ = np.linalg.lstsq(basis, y, rcond=None)
        sections = len(a)
        return cls(
            a=a,
            b=coeffs[: 2 * sections].reshape(sections, 2),
            fir=coeffs[2 * sections :],
        )

    def __call__(self, x):
        """Filter x through every section and the FIR path, and sum."""
        x = np.asarray(x, dtype=float)
        y = sig.lfilter(self.fir, [1.0], x)
        for num, den in zip(self.b, self.a):
            y += sig.lfilter(num, den, x)
        return y

    def impulse_response(self, n):
        impulse = np.zeros(n)
        impulse[0] = 1.0
        return self(impulse)
