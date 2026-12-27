"""Fractional component-to-control matching for directional enrichment."""

import math
from array import array
from collections import Counter, defaultdict
from dataclasses import dataclass

from scipy.integrate import quad
from scipy.special import betainc, betaln

PREFIXES = ("balanced_", "balanced_strict_", "balanced_chrom_")
COUNTS = (
    "cases",
    "case_hits",
    "controls",
    "control_hits",
    "strata",
    "mixed_strata",
    "mixed_cases",
    "mixed_controls",
    "components",
)
WEIGHTS = ("M", "case_hit_weight", "control_hit_weight", "W", "L")
TOTALS = (*COUNTS, *WEIGHTS)
SPECIES = ("status", "available", *TOTALS, "case_rate", "control_rate", "difference", "log_e", "log_p", "p")
LOG_TWO = math.log(2)


def _log1pmx(x):
    """log(1+x) - x near a stationary point, where linear terms cancel."""
    if abs(x) < 0.001:
        return x * x * (-0.5 + x * (1 / 3 + x * (-0.25 + x * (0.2 - x / 6))))
    return math.log1p(x) - x


def _area(width, log_density):
    # t/(1-t) resolves a narrow peak even on a very long scaled interval.
    def density(t):
        return math.exp(log_density(t / (1 - t))) / (1 - t) ** 2

    return quad(density, 0, width / (1 + width), epsabs=1e-13, epsrel=1e-13)[0]


def _scaled_integral(w, losses):
    """Integrate outwards from the mode in units of the peak width."""
    if w <= losses:
        # At the boundary, either the linear or quadratic term sets the width.
        scale = max(1.0, losses - w, math.sqrt(w))

        def boundary(u):
            x = u / scale
            return w * math.log1p(-x * x) + (losses - w) * math.log1p(-x)

        return math.log(_area(scale, boundary)) - math.log(scale)

    # At the interior mode, 1-mode = 2r/(1+r). Scale distances by
    # (1-mode)/sqrt(L) without subtracting nearly equal numbers.
    r = losses / w
    mode = ((w - losses) / w) / (1 + r)
    if r < 0.5:
        peak = w * math.log1p(mode) + losses * math.log(2 * r / (1 + r))
    else:
        peak = losses * math.log1p(-mode * mode) + (w - losses) * math.log1p(mode)
    root = math.sqrt(losses)

    def interior(u):
        x = u / root
        return w * _log1pmx(r * x) + losses * _log1pmx(-x)

    area = _area(root, interior) + _area((w - losses) / (2 * root), lambda u: interior(-u))
    return peak + math.log(area) + math.log(2 * r / (1 + r) / root)


def log_mixture(w, losses):
    """Natural log of the uniform mixture of (1+lambda)^w (1-lambda)^l."""
    if not (math.isfinite(w) and math.isfinite(losses) and w >= 0 and losses >= 0):
        raise ValueError("discordance weights must be finite and nonnegative")
    if not w:
        return -math.log1p(losses) if losses else 0.0
    if not losses:
        if w < 1:
            return math.log1p(2 * math.expm1(w * LOG_TWO)) - math.log1p(w)
        power = (w + 1) * LOG_TWO
        return power + math.log1p(-math.exp(-power)) - math.log1p(w)
    # x = (1-lambda)/2 gives the lower incomplete beta. In a small tail
    # or near balance at large counts its log cancels the power of two.
    # Switch before betaln at large arguments costs several digits.
    if losses >= 512:
        return _scaled_integral(w, losses)
    tail = float(betainc(losses + 1, w + 1, 0.5))
    if tail < 1e-100:
        return _scaled_integral(w, losses)
    return math.fsum(((w + losses + 1) * LOG_TWO, float(betaln(losses + 1, w + 1)), math.log(tail)))


@dataclass(slots=True)
class Counts:
    n: int = 0
    hits: int = 0
    strict: int = 0

    def add(self, n, hits, strict):
        self.n += n
        self.hits += hits
        self.strict += strict


class Balance:
    """One species and branch. The empty component pools all controls in a stratum."""

    def __init__(self):
        self.cases = Counts()
        self.controls = Counts()
        self.chrom = defaultdict(lambda: defaultdict(Counts))

    def add(self, row, chrom_key):
        (self.cases if row.component else self.controls).add(1, row.hit, row.strict_hit)
        self.chrom[chrom_key][row.component].add(1, row.hit, row.strict_hit)

    def results(self, empty_status):
        (chrom,) = self._summarize(self.chrom, ("hits",), empty_status)
        # Only retain the finest grouped counts panel-wide. Collapse the
        # chromosome pairs for one species and branch at a time.
        base = defaultdict(lambda: defaultdict(Counts))
        for key, groups in self.chrom.items():
            pooled = base[key[:2]]
            for component, count in groups.items():
                pooled[component].add(count.n, count.hits, count.strict)
        standard, strict = self._summarize(base, ("hits", "strict"), empty_status)
        return dict(zip(PREFIXES, (standard, strict, chrom), strict=True))

    def _summarize(self, strata, scores, empty_status):
        sizes = Counter()
        mixed = []
        for key in sorted(strata):
            groups = strata[key]
            if "" in groups and len(groups) > 1:
                mixed.append(groups)
                for component, count in groups.items():
                    if component:
                        sizes[component] += count.n

        if mixed:
            status = "tested"
        elif not strata:
            status = empty_status
        elif not self.cases.n:
            status = "no_cases"
        elif not self.controls.n:
            status = "no_controls"
        else:
            status = "no_mixed_stratum"

        # First fix the design, shared by ordinary and strict scores. Sum
        # products of grouped margins, never enumerate case-control edges.
        terms = {score: {k: array("d") for k in WEIGHTS} for score in scores}
        for groups in mixed:
            controls = groups[""]
            cases = [(groups[c], sizes[c]) for c in sorted(groups) if c]
            a = math.fsum(count.n / k for count, k in cases)
            m = controls.n
            # A*m/max(A,m) times the two normalized within-class margins.
            mass = min(a, m)
            for score in scores:
                hits = math.fsum(getattr(count, score) / k for count, k in cases)
                misses = math.fsum((count.n - getattr(count, score)) / k for count, k in cases)
                h = getattr(controls, score)
                case_weight = mass * (hits / a)
                columns = terms[score]
                columns["M"].append(mass)
                columns["case_hit_weight"].append(case_weight)
                columns["control_hit_weight"].append(mass * (h / m))
                columns["W"].append(case_weight * ((m - h) / m))
                columns["L"].append(mass * (misses / a) * (h / m))

        for score in scores:
            result = dict(
                status=status,
                available=int(bool(mixed)),
                cases=self.cases.n,
                case_hits=getattr(self.cases, score),
                controls=self.controls.n,
                control_hits=getattr(self.controls, score),
                strata=len(strata),
                mixed_strata=len(mixed),
                mixed_cases=sum(sizes.values()),
                mixed_controls=sum(groups[""].n for groups in mixed),
                components=len(sizes),
            )
            weights = {name: math.fsum(values) for name, values in terms[score].items()}
            result.update(weights)
            mass = weights["M"]
            if mass:
                wins, losses = weights["W"], weights["L"]
                log_e = log_mixture(wins, losses)
                log_p = min(0.0, -log_e)
                result.update(
                    case_rate=weights["case_hit_weight"] / mass,
                    control_rate=weights["control_hit_weight"] / mass,
                    difference=(wins - losses) / mass,
                    log_e=log_e,
                    log_p=log_p,
                    p=math.exp(log_p),
                )
            else:
                result.update(case_rate=None, control_rate=None, difference=None, log_e=None, log_p=None, p=None)
            yield result
