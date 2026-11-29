"""Directed-rounding enclosures of the circular escape thresholds (python-flint)."""

import json
from pathlib import Path

from flint import acb, arb, ctx


OUT = Path(__file__).resolve().parents[1] / "results" / "kepler_tidal_escape"


def mass_enclosure(profile, bins):
    # In s=r0/r the integrand is 2 sqrt(s) sqrt(m(s)-s).
    # The first factor increases and the second decreases. Endpoint products
    # therefore enclose the entire bin, including both singular derivatives.
    if profile not in {"isochrone", "plummer"} or bins < 1:
        raise ValueError("Use a supported spherical mass profile and a positive number of bins")
    b = 1 / arb(3).sqrt()
    iso_mu = 2 * arb(3).sqrt()
    plummer_mu = 2 * arb(2).sqrt()

    def second(i):
        if i == bins:
            return arb(0)
        s = arb(i) / bins
        if profile == "isochrone":
            u = (1 + (b * s) ** 2).sqrt()
            mass = iso_mu / (u * (u + b * s) ** 2)
        else:
            u = (1 + s * s).sqrt()
            mass = plummer_mu / u ** 3
        return (mass - s).sqrt()

    lo, hi = arb(0), arb(0)
    sqrt_left, second_left = arb(0), second(0)
    for i in range(1, bins + 1):
        sqrt_right, second_right = (arb(i) / bins).sqrt(), second(i)
        lo += sqrt_left * second_right
        hi += sqrt_right * second_left
        sqrt_left, second_left = sqrt_right, second_right
    return 2 * lo / bins, 2 * hi / bins


def verify_decimal_bracket(lo, hi, left, right):
    if not (arb(left) < lo and hi < arb(right)):
        raise ArithmeticError(f"Could not enclose the integral between {left} and {right}")
    return {"lower": left, "upper": right}


def main():
    ctx.prec = 144
    bins = 32768
    result = {"precision_bits": ctx.prec, "monotone_bins": bins}
    for name, limits in [("isochrone", ("1.3095", "1.3100")),
                         ("plummer", ("1.3485", "1.3490"))]:
        lo, hi = mass_enclosure(name, bins)
        result[name] = verify_decimal_bracket(lo, hi, *limits)
    m = acb(1) / 4
    isochrone = 6 * (m.elliptic_k() - m.elliptic_e())
    if not isochrone.imag.is_zero():
        raise ArithmeticError("Elliptic integral unexpectedly nonreal")
    result["isochrone_closed_form"] = verify_decimal_bracket(
        isochrone.real, isochrone.real, "1.30972887283900", "1.30972887283903")
    kepler = arb.pi() / 4
    result["kepler"] = verify_decimal_bracket(kepler, kepler, "0.78539816339744", "0.78539816339746")
    (OUT / "enclosures.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
