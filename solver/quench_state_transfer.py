"""State transfer for the explicitly specified free real Y subsector.

The circle has circumference 2*pi unless stated otherwise.  All probabilities
refer to an initial state and an out-Fock projector in this auxiliary bosonic
system.  They are not BRST/GSO projected string transmission probabilities.

Analytic occupation/product/zero-mode APIs use math/scipy.  mpmath is used only
for independent imaginary-order Bessel reference modes, not to obtain the
closed-form occupation or Euler product.
"""
from __future__ import annotations

import cmath
from math import ceil, exp, expm1, fsum, hypot, isfinite, log, log1p, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import hankel2, h2vp, loggamma


def _positive(name: str, value: float) -> float:
    value = float(value)
    if not isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return value


def coefficients(mode: float, rate: float, mu: float = 1.0) -> dict:
    """Exact u_in = A*u_out + B*conj(u_out), for k=abs(mode)>0.

    Both modes obey W_tau[u,conj(u)]=i.  Out phase is exp(-i*M/rate).
    The phase of mu matters to A/B but not to their absolute values.
    """
    k = _positive("absolute nonzero mode", abs(mode))
    rate, mu = _positive("rate", rate), _positive("mu", mu)
    nu = k / rate
    exponent = 2 * pi * nu
    q = exp(-exponent)
    denominator = -expm1(-exponent)
    occupation = q / denominator
    phase = float(loggamma(1 - 1j * nu).imag) + nu * log(mu / (2 * rate))
    A = cmath.exp(1j * (phase + pi / 4)) / sqrt(denominator)
    B = cmath.exp(1j * (phase - pi / 4)) * sqrt(occupation)
    return {
        "mode": k, "rate": rate, "mu": mu, "nu": nu,
        "A": A, "B": B, "q": q, "occupation": occupation,
        "real_vacuum_probability": sqrt(denominator),
        "pair_vacuum_probability": denominator,
    }


def exact_mode(mass: float, rate: float, mode: float, *,
               basis: str = "out", mu: float = 1.0, dps: int = 55) -> tuple:
    """Independent high-precision Bessel/Hankel reference, cast to complex.

    Derivative is with respect to tau, not to z=M/rate.  Additional guard
    digits protect imaginary-order Hankel cancellation.  n=0 has an out mode
    but no standard massless in oscillator.
    """
    import mpmath as mp

    mass, rate, mu = (_positive("mass", mass), _positive("rate", rate),
                      _positive("mu", mu))
    k = abs(float(mode))
    if not isfinite(k):
        raise ValueError("mode must be finite")
    if basis not in ("in", "out"):
        raise ValueError("basis must be 'in' or 'out'")
    if basis == "in" and k == 0:
        raise ValueError("zero mode has no massless oscillator in vacuum")
    guard = ceil(2 * pi * k / (rate * log(10)))
    with mp.workdps(dps + guard):
        g, m, kval, muv = map(mp.mpf, (rate, mass, k, mu))
        z, nu = m / g, kval / g
        if basis == "in":
            order = -1j * nu
            C = mp.gamma(1 - 1j * nu) * mp.exp(1j * nu * mp.log(muv / (2 * g)))
            C /= mp.sqrt(2 * kval)
            bessel = mp.besselj
        else:
            order = 1j * nu
            C = mp.sqrt(mp.pi) / (2 * mp.sqrt(g))
            C *= mp.exp(mp.pi * nu / 2 - 1j * mp.pi / 4)
            bessel = mp.hankel2
        value = C * bessel(order, z)
        derivative = C * g * z * (bessel(order - 1, z) - bessel(order + 1, z)) / 2
        return complex(value), complex(derivative)


def project_to_out(value: complex, derivative: complex,
                   out_value: complex, out_derivative: complex) -> tuple:
    """Wronskian projection; no evolution or fitted particle count."""
    A = -1j * (value * out_derivative.conjugate()
               - derivative * out_value.conjugate())
    B = 1j * (value * out_derivative - derivative * out_value)
    return A, B


def zero_mode_ground(mass_initial: float, rate: float) -> dict:
    """Finite-time instantaneous ground state of the zero oscillator.

    This is a different initial prescription from an asymptotic in vacuum.
    Its exact N0 = pi*z/8 * |H1^(2)(z)-i*H0^(2)(z)|^2, z=Mi/rate.
    """
    mass_initial = _positive("mass_initial", mass_initial)
    rate = _positive("rate", rate)
    z = mass_initial / rate
    C = sqrt(pi) / (2 * sqrt(rate)) * cmath.exp(-1j * pi / 4)
    u = C * hankel2(0, z)
    up = C * rate * z * h2vp(0, z)
    f = 1 / sqrt(2 * mass_initial)
    fp = -1j * mass_initial * f
    A, B = project_to_out(f, fp, u, up)
    occupation = pi * z / 8 * abs(hankel2(1, z) - 1j * hankel2(0, z)) ** 2
    return {
        "mass_initial": mass_initial, "rate": rate, "z": z,
        "A": A, "B": B, "occupation": occupation,
        "vacuum_probability": 1 / sqrt(1 + occupation),
        "small_z_probability": sqrt(2 * pi * z),
        "large_z_occupation": 1 / (16 * z * z),
        "wronskian_error": abs(u * up.conjugate() - up * u.conjugate() - 1j),
        "symplectic_error": abs(abs(A) ** 2 - abs(B) ** 2 - 1),
    }


def finite_ground(mode: float, mass_initial: float, rate: float) -> dict:
    """Common finite-time instantaneous initial ground, one real oscillator.

    For n!=0 this is not the massless-past in vacuum.  This API provides a
    separate prescription when every mode is initialized at the same time.
    """
    if mode == 0:
        return zero_mode_ground(mass_initial, rate)
    mass_initial, rate = (_positive("mass_initial", mass_initial),
                          _positive("rate", rate))
    omega = hypot(mode, mass_initial)
    f, fp = 1 / sqrt(2 * omega), -1j * sqrt(omega / 2)
    u, up = exact_mode(mass_initial, rate, mode)
    A, B = project_to_out(f, fp, u, up)
    return {"mode": abs(mode), "mass_initial": mass_initial, "rate": rate,
            "A": A, "B": B, "occupation": abs(B) ** 2,
            "vacuum_probability": 1 / sqrt(1 + abs(B) ** 2),
            "symplectic_error": abs(abs(A) ** 2 - abs(B) ** 2 - 1)}


def log_product_bounds(rate: float, terms: int) -> dict:
    """Analytic log Euler-product truncation enclosure, floating evaluation.

    This bounds the omitted infinite series, not floating-point roundoff.
    Empty partial sums (terms=0) are valid and bound the whole log product.
    """
    rate = _positive("rate", rate)
    if not isinstance(terms, (int, np.integer)) or terms < 0:
        raise ValueError("terms must be a nonnegative integer")
    a = 2 * pi / rate
    def log_factor(exponent):
        return (log(-expm1(-exponent)) if exponent < log(2)
                else log1p(-exp(-exponent)))

    partial = fsum(log_factor(a * n) for n in range(1, terms + 1))
    first = exp(-a * (terms + 1))
    one_minus_q = -expm1(-a)
    lower_tail = first / one_minus_q
    upper_tail = lower_tail / (-expm1(-a * (terms + 1)))
    return {"rate": rate, "terms": int(terms), "partial_log": partial,
            "tail_lower": lower_tail, "tail_upper": upper_tail,
            "log_tail_upper": (-a * (terms + 1) - log(one_minus_q)
                               - log(-expm1(-a * (terms + 1)))),
            "log_lower": partial - upper_tail,
            "log_upper": partial - lower_tail}


def vacuum_product(rate: float, tolerance: float = 1e-14,
                   *, modular: bool = True) -> dict:
    """Real field nonzero-mode all-out-vacuum probability on a 2*pi circle.

    P=product_(n>=1)(1-exp(-2*pi*n/rate)).  For rate>1 a Dedekind eta
    transformation computes the exponentially small correction at 1/rate.
    Probabilities can underflow; log_probability and bounds remain useful.
    """
    rate, tolerance = _positive("rate", rate), _positive("tolerance", tolerance)
    transformed = modular and rate > 1
    reduced = 1 / rate if transformed else rate
    a = 2 * pi / reduced
    # q^(N+1)/((1-q)*(1-q^(N+1))) <= tolerance.
    denominator = -expm1(-a)
    rhs = tolerance * denominator / (1 + tolerance * denominator)
    terms = max(0, int(ceil(-log(rhs) / a - 1)))
    enclosure = log_product_bounds(reduced, terms)
    shift = (0.5 * log(rate) + pi / (12 * rate) - pi * rate / 12
             if transformed else 0.0)
    lower = shift + enclosure["log_lower"]
    upper = shift + enclosure["log_upper"]
    middle = (lower + upper) / 2
    return {"rate": rate, "terms": terms, "modular": transformed,
            "evaluation_rate": reduced, "log_probability": middle,
            "probability": exp(middle), "log_lower": lower, "log_upper": upper,
            "omitted_tail_upper": enclosure["tail_upper"],
            "log_omitted_tail_upper": enclosure["log_tail_upper"],
            "large_rate_leading_log": (0.5 * log(rate) + pi / (12 * rate)
                                       - pi * rate / 12)}


def circle_vacuum(length: float, rate: float) -> dict:
    """Fixed worldsheet time normalization; k_n=2*pi*n/length.

    length is not a target-space radius.  The decay exponent per length tends
    to -rate/24; varying a worldsheet coordinate length without retaining its
    clock normalization would not be this same limit.
    """
    length, rate = _positive("length", length), _positive("rate", rate)
    effective = rate * length / (2 * pi)
    row = vacuum_product(effective)
    return {"length": length, "rate": rate, "effective_rate": effective,
            "log_probability": row["log_probability"],
            "probability": row["probability"],
            "log_probability_per_length": row["log_probability"] / length,
            "limiting_log_probability_per_length": -rate / 24}


def finite_circle_probability(mass_initial: float, rate: float, terms: int = 24) -> dict:
    """Every oscillator in its common-time instantaneous ground state.

    Unlike the hybrid zero-finite/nonzero-in preparation, this is one initial
    prescription for the entire field.  The omitted log probability has a
    uniform analytic O(1/terms) bound from the prior Volterra mode estimate.
    It is deliberately coarser than the exponential in-vacuum Euler tail.
    """
    from solver.worldsheet_quench_bounds import TAIL_CONSTANT

    mass_initial, rate = (_positive("mass_initial", mass_initial),
                          _positive("rate", rate))
    if not isinstance(terms, (int, np.integer)) or terms < 1:
        raise ValueError("terms must be a positive integer")
    zero = zero_mode_ground(mass_initial, rate)
    partial = -0.5 * log1p(zero["occupation"])
    partial -= fsum(log1p(finite_ground(n, mass_initial, rate)["occupation"])
                    for n in range(1, terms + 1))
    coefficient = TAIL_CONSTANT + .25
    tail = (coefficient * rate) ** 2 * exp(2 * TAIL_CONSTANT * rate / (terms + 1)) / terms
    return {"mass_initial": mass_initial, "rate": rate,
            "z_initial": mass_initial / rate, "terms": int(terms),
            "partial_log_probability": partial, "tail_log_upper": tail,
            "log_probability_lower": partial - tail, "log_probability_upper": partial,
            "probability_lower": exp(partial - tail), "probability_upper": exp(partial)}


def in_series(mass: float, rate: float, mode: float, mu: float = 1.0) -> tuple:
    """Convergent small-z in-mode series, independent of Bessel evaluation."""
    k = _positive("absolute nonzero mode", abs(mode))
    mass, rate, mu = (_positive("mass", mass), _positive("rate", rate),
                      _positive("mu", mu))
    z, nu = mass / rate, k / rate
    if z > 1:
        raise ValueError("this numerical initializer is restricted to z<=1")
    term = 1 + 0j
    terms, derivatives = [term], [-1j * k]
    for j in range(1, 100):
        term *= -(z * z / 4) / (j * (j - 1j * nu))
        terms.append(term)
        derivatives.append((-1j * k + 2 * j * rate) * term)
        if abs(term) < 2e-18:
            break
    else:
        raise ArithmeticError("in series failed to converge")
    prefactor = cmath.exp(-1j * k * log(mass / mu) / rate) / sqrt(2 * k)
    return prefactor * sum(terms), prefactor * sum(derivatives)


def ode_bogoliubov(mode: float, rate: float, *, z_initial: float = 1e-3,
                   z_final: float = 30.0, rtol: float = 2e-12,
                   initial_kind: str = "in") -> dict:
    """Independent Cauchy ODE versus Bessel Wronskian projection.

    Variable x=log(M/rate) avoids long physical-time intervals.  Neither the
    occupation formula nor its expected thermal shape enters the evolution.
    For in data a convergent power series initializes the past solution;
    for finite_ground data its instantaneous ground Cauchy data are used.
    """
    rate = _positive("rate", rate)
    z_initial, z_final = (_positive("z_initial", z_initial),
                          _positive("z_final", z_final))
    if z_final <= z_initial:
        raise ValueError("z_final must exceed z_initial")
    mass_initial = rate * z_initial
    if initial_kind == "in":
        value, derivative = in_series(mass_initial, rate, mode)
        expected = coefficients(mode, rate)
    elif initial_kind == "finite_ground":
        omega = hypot(mode, mass_initial)
        value, derivative = 1 / sqrt(2 * omega), -1j * sqrt(omega / 2)
        expected = finite_ground(mode, mass_initial, rate)
    else:
        raise ValueError("unknown initial_kind")

    def rhs(x, state):
        omega2 = mode * mode + rate * rate * exp(2 * x)
        return np.array([state[1] / rate, -omega2 * state[0] / rate])

    solution = solve_ivp(rhs, (log(z_initial), log(z_final)),
                         np.array([value, derivative], dtype=complex),
                         method="DOP853", rtol=rtol, atol=rtol / 30,
                         max_step=.08)
    if not solution.success:
        raise ArithmeticError(solution.message)
    value, derivative = solution.y[:, -1]
    out, outp = exact_mode(rate * z_final, rate, mode)
    A, B = project_to_out(value, derivative, out, outp)
    N = abs(B) ** 2
    return {"mode": abs(mode), "rate": rate, "z_initial": z_initial,
            "z_final": z_final, "initial_kind": initial_kind,
            "expected_occupation": expected["occupation"],
            "ode_occupation": N,
            "occupation_absolute_error": abs(N - expected["occupation"]),
            "A_absolute_error": abs(A - expected["A"]),
            "B_absolute_error": abs(B - expected["B"]),
            "wronskian_error": abs(value * derivative.conjugate()
                                    - derivative * value.conjugate() - 1j),
            "function_evaluations": solution.nfev}


def fermion_occupation(mode: float, rate: float) -> dict:
    """Free Majorana momentum pair on the same externally fixed background.

    Spin structures and GSO/BRST projection are not included.  In particular,
    zero modes require separate preparation, just as bosonic zero modes do.
    """
    k = _positive("absolute nonzero mode", abs(mode))
    rate = _positive("rate", rate)
    q = exp(-2 * pi * k / rate)
    return {"mode": k, "rate": rate, "occupation": q / (1 + q),
            "pair_vacuum_probability": 1 / (1 + q)}


def fermion_out_spinor(mass: float, rate: float, mode: float, dps: int = 55):
    """Normalized positive out spinor for H=M*sigma3+k*sigma1.

    Whittaker W is an independent exact solution of the first-order spinor
    equation.  The derivative reconstructs the lower component.
    """
    import mpmath as mp

    mass, rate = _positive("mass", mass), _positive("rate", rate)
    k = _positive("absolute nonzero mode", abs(mode))
    with mp.workdps(dps + ceil(2 * pi * k / (rate * log(10)))):
        z, nu = mp.mpf(mass) / rate, mp.mpf(k) / rate
        C = mp.exp(-1j * mp.pi / 4) / mp.sqrt(2)

        def upper(arg):
            return C * arg ** (-mp.mpf('0.5')) * mp.whitw(mp.mpf('0.5'), 1j * nu, 2j * arg)

        f = upper(z)
        g = (1j * z * mp.diff(upper, z) - z * f) / nu
        return np.array([complex(f), complex(g)])


def fermion_ode_check(mode: float, rate: float, *, z_initial: float = 1e-8,
                      z_final: float = 30.0, rtol: float = 2e-12) -> dict:
    """Independent two-level Cauchy evolution and exact Whittaker projection.

    The massless early positive spinor is used at finite z_initial.  Duhamel
    gives a state-norm initial error <= int M dt = z_initial and consequently
    a probability error <=2*z_initial.  This systematic error is reported
    separately from numerical integration error; it is not hidden in a fit.
    """
    k = _positive("absolute nonzero mode", abs(mode))
    rate = _positive("rate", rate)
    z_initial, z_final = (_positive("z_initial", z_initial),
                          _positive("z_final", z_final))
    if z_final <= z_initial:
        raise ValueError("z_final must exceed z_initial")
    nu = k / rate

    def rhs(x, state):
        z = exp(x)
        return -1j * np.array([z * state[0] + nu * state[1],
                               nu * state[0] - z * state[1]])

    initial = np.array([1, 1], dtype=complex) / sqrt(2)
    solution = solve_ivp(rhs, (log(z_initial), log(z_final)), initial,
                         method="DOP853", rtol=rtol, atol=rtol / 30,
                         max_step=.08)
    if not solution.success:
        raise ArithmeticError(solution.message)
    state = solution.y[:, -1]
    out = fermion_out_spinor(rate * z_final, rate, mode)
    negative_out = np.array([-out[1].conjugate(), out[0].conjugate()])
    actual = abs(np.vdot(negative_out, state)) ** 2
    expected = fermion_occupation(mode, rate)["occupation"]
    return {"mode": k, "rate": rate, "z_initial": z_initial,
            "z_final": z_final, "expected_occupation": expected,
            "ode_occupation": actual, "occupation_absolute_error": abs(actual - expected),
            "finite_initial_probability_error_bound": 2 * z_initial,
            "norm_error": abs(float(np.vdot(state, state).real) - 1),
            "out_norm_error": abs(float(np.vdot(out, out).real) - 1),
            "function_evaluations": solution.nfev}


def auxiliary_multiplet_product(rate: float) -> dict:
    """Integer nonzero modes, one real boson and one Majorana pair per n.

    Auxiliary unprojected product initial vacuum only; no fermionic zero
    state, NS alternative, current algebra, GSO, or BRST constraint is added.
    """
    rate = _positive("rate", rate)
    L = vacuum_product(rate)["log_probability"]
    half = vacuum_product(rate / 2)["log_probability"]
    return {"rate": rate, "boson_log_probability": L,
            "fermion_log_probability": L - half,
            "combined_log_probability": 2 * L - half,
            "combined_probability": exp(2 * L - half)}
