"""Power check -- run BEFORE trusting any positive result (§6.3).

The question this answers
-------------------------
"Is the held-out set even large enough to demonstrate the effect we are claiming?"

An underpowered study does not merely fail to find a true effect. It produces an
*inflated* estimate when it does reach significance, because only the luckiest samples
clear the bar (the type-M, magnitude, error). So a small held-out set that returns an
encouraging rho is the case most likely to mislead -- which is why this runs first and
says so loudly.

Method
------
Fisher z-transformation. For a correlation rho, z = atanh(rho) is approximately normal
with standard error 1/sqrt(n-3) for Pearson. Spearman's rho is slightly less efficient;
the standard Bonett-Wright correction inflates the standard error by ~1.06, which is
what is used here since §6.3 specifies a *rank* correlation.

Units are **held-out groups** -- compounds, or projects for the headline -- never rows.
A compound contributing 3,000 transcript rows is still one observation of whether the
model ranks that compound correctly.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Literal

#: §6.3's target effect: a rank correlation of about this size, CI excluding zero.
TARGET_RHO = 0.45

#: Spearman inefficiency factor (Bonett & Wright 2000).
SPEARMAN_SE_FACTOR = 1.06


class PowerError(ValueError):
    pass


def _phi(x: float) -> float:
    """Standard normal CDF."""
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _phi_inverse(p: float) -> float:
    """Standard normal quantile (Acklam's rational approximation, |error| < 1.2e-9)."""
    if not 0.0 < p < 1.0:
        raise PowerError(f"probability must be in (0, 1), got {p}")
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    plow, phigh = 0.02425, 1 - 0.02425
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
               ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    if p > phigh:
        q = math.sqrt(-2 * math.log(1 - p))
        return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
                ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    q = p - 0.5
    r = q * q
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / \
           (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1)


def _standard_error(n: int, kind: Literal["spearman", "pearson"]) -> float:
    if n <= 3:
        raise PowerError(f"need more than 3 groups to estimate a correlation, got {n}")
    base = 1.0 / math.sqrt(n - 3)
    return base * SPEARMAN_SE_FACTOR if kind == "spearman" else base


def power_for_correlation(
    n_groups: int,
    rho: float = TARGET_RHO,
    *,
    alpha: float = 0.05,
    kind: Literal["spearman", "pearson"] = "spearman",
) -> float:
    """Probability of detecting a true correlation `rho` with `n_groups` observations."""
    if not -1.0 < rho < 1.0:
        raise PowerError(f"rho must be in (-1, 1), got {rho}")
    if rho == 0.0:
        return alpha
    se = _standard_error(n_groups, kind)
    z_alpha = _phi_inverse(1.0 - alpha / 2.0)
    z_rho = math.atanh(abs(rho))
    # Two-sided: the far tail contributes negligibly but is included for correctness.
    return _phi(z_rho / se - z_alpha) + _phi(-z_rho / se - z_alpha)


def required_groups(
    rho: float = TARGET_RHO,
    *,
    power: float = 0.80,
    alpha: float = 0.05,
    kind: Literal["spearman", "pearson"] = "spearman",
) -> int:
    """Smallest number of held-out groups reaching `power` against effect `rho`."""
    if not 0.0 < power < 1.0:
        raise PowerError(f"power must be in (0, 1), got {power}")
    if rho == 0.0:
        raise PowerError("cannot power a study for a zero effect")
    z_alpha = _phi_inverse(1.0 - alpha / 2.0)
    z_beta = _phi_inverse(power)
    factor = SPEARMAN_SE_FACTOR if kind == "spearman" else 1.0
    n = 3.0 + (factor * (z_alpha + z_beta) / math.atanh(abs(rho))) ** 2
    candidate = max(4, math.ceil(n))
    # The closed form is an approximation; step up until the achieved power really
    # clears the target rather than trusting the algebra.
    while power_for_correlation(candidate, rho, alpha=alpha, kind=kind) < power:
        candidate += 1
    return candidate


def detectable_rho(
    n_groups: int,
    *,
    power: float = 0.80,
    alpha: float = 0.05,
    kind: Literal["spearman", "pearson"] = "spearman",
) -> float:
    """The smallest correlation `n_groups` can detect at the given power.

    The honest way round to ask the question when the sample size is already fixed by
    how much data the client has.
    """
    low, high = 1e-6, 0.999999
    for _ in range(200):
        mid = (low + high) / 2.0
        if power_for_correlation(n_groups, mid, alpha=alpha, kind=kind) < power:
            low = mid
        else:
            high = mid
    return high


@dataclass(frozen=True)
class PowerAssessment:
    n_groups: int
    group_unit: str
    target_rho: float
    alpha: float
    power: float
    required_for_80: int
    minimum_detectable_rho: float
    verdict: Literal["adequate", "marginal", "underpowered"]
    message: str

    @property
    def is_adequate(self) -> bool:
        return self.verdict == "adequate"

    def to_dict(self) -> dict[str, Any]:
        return {
            "n_groups": self.n_groups,
            "group_unit": self.group_unit,
            "target_rho": self.target_rho,
            "alpha": self.alpha,
            "achieved_power": self.power,
            "required_groups_for_80pct_power": self.required_for_80,
            "minimum_detectable_rho": self.minimum_detectable_rho,
            "verdict": self.verdict,
            "message": self.message,
        }


def assess(
    n_groups: int,
    *,
    group_unit: str = "compound",
    target_rho: float = TARGET_RHO,
    alpha: float = 0.05,
    kind: Literal["spearman", "pearson"] = "spearman",
) -> PowerAssessment:
    """Judge whether a held-out set can demonstrate the target effect.

    Verdicts: >=0.80 adequate, >=0.50 marginal, below that underpowered. The messages
    are blunt on purpose -- this exists to stop an encouraging point estimate from a
    tiny held-out set being believed.
    """
    if n_groups <= 3:
        return PowerAssessment(
            n_groups=n_groups,
            group_unit=group_unit,
            target_rho=target_rho,
            alpha=alpha,
            power=0.0,
            required_for_80=required_groups(target_rho, alpha=alpha, kind=kind),
            minimum_detectable_rho=1.0,
            verdict="underpowered",
            message=(
                f"{n_groups} held-out {group_unit}(s) cannot support a correlation "
                "estimate at all. Any reported rho is noise."
            ),
        )

    achieved = power_for_correlation(n_groups, target_rho, alpha=alpha, kind=kind)
    needed = required_groups(target_rho, alpha=alpha, kind=kind)
    floor = detectable_rho(n_groups, alpha=alpha, kind=kind)

    if achieved >= 0.80:
        verdict: Literal["adequate", "marginal", "underpowered"] = "adequate"
        message = (
            f"{n_groups} held-out {group_unit}s give {achieved:.0%} power to detect "
            f"rho={target_rho}. Adequate."
        )
    elif achieved >= 0.50:
        verdict = "marginal"
        message = (
            f"MARGINAL: {n_groups} held-out {group_unit}s give only {achieved:.0%} "
            f"power to detect rho={target_rho}; {needed} are needed for 80%. A null "
            "result would be uninformative, and a positive one is likely to overstate "
            f"the effect. The smallest rho detectable at 80% power here is {floor:.2f}."
        )
    else:
        verdict = "underpowered"
        message = (
            f"UNDERPOWERED: {n_groups} held-out {group_unit}s give {achieved:.0%} power "
            f"to detect rho={target_rho}; {needed} are needed for 80%. Do not report a "
            "point estimate from this set as evidence of performance. The smallest rho "
            f"detectable at 80% power here is {floor:.2f}."
        )

    return PowerAssessment(
        n_groups=n_groups,
        group_unit=group_unit,
        target_rho=target_rho,
        alpha=alpha,
        power=achieved,
        required_for_80=needed,
        minimum_detectable_rho=floor,
        verdict=verdict,
        message=message,
    )
