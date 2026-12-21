"""Descriptive cluster bootstrap shared by the calendar, shadow and pair audits."""
import numpy as np

DRAWS = 10000
SEED = 20261221


def resample_totals(blocks):
    """Resample entire rows (e.g. nights), keeping numerator and exposure together."""
    rng = np.random.default_rng(SEED)
    n = len(blocks)
    weights = rng.multinomial(n, np.full(n, 1 / n), size=DRAWS)
    return weights @ np.asarray(blocks, dtype=float)


def divide(numerator, denominator):
    """Exclude undefined rates, including 0/0. Keep defined zero rates."""
    return np.divide(numerator, denominator, out=np.full(np.shape(numerator), np.nan),
                     where=denominator > 0)


def interval(estimates):
    defined = estimates[np.isfinite(estimates)]
    if not len(defined):
        return None, None, len(estimates)
    low, high = np.quantile(defined, [0.025, 0.975])
    return low, high, len(estimates) - len(defined)
