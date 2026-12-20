"""Fit a detector contrast with the calibration budget present during training."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.stats import beta

from gbm_count_witness import score
from gbm_joint_witness import OFF, sample
from synchrotron_response import envelopes, maximum


def train_robust(colors, library, epsilon):
    # Variables are weights w, nominal cap c, and u >= |w-c|. For every
    # normalized generator v, v.(w-c+epsilon*u) <= 0 is the gain-robust cap.
    count = len(colors)
    identity = np.eye(count)
    ones = np.ones((count, 1))
    upper = np.block([[identity, -ones, -identity], [-identity, ones, -identity]])
    limits = np.column_stack([library, -np.ones(len(library)), epsilon * library])
    constraints = np.vstack([upper, limits])
    solution = linprog(np.r_[-colors, 1, np.zeros(count)], A_ub=constraints,
                       b_ub=np.zeros(len(constraints)), bounds=(0, 1), method='highs')
    if not solution.success:
        raise ValueError(solution.message)
    return solution.x[:count]



def betting_lower(counts, training_counts, weights, risk):
    # Conditional on total counts, each observed event is a bounded draw.
    # Set the stake from an independent training sample and the conditional N.
    n = counts.sum()
    mean = np.average(weights, weights=training_counts)
    variance = np.average((weights - mean)**2, weights=training_counts)
    threshold = -np.log(risk)
    stake = min(0.95, np.sqrt(2 * threshold / (n * max(variance, 1e-8))))

    def excess(candidate):
        return counts @ np.log1p(stake * (weights - candidate)) - threshold

    return brentq(excess, 0., 1.) if excess(0.) > 0 else 0.


def variance_check(on, off, train_on, train_off, ratio, weights, cap):
    # A separate exploratory sensitivity at a conservative one-sided 99% level.
    risk = 0.01 / 4
    low = betting_lower(on, train_on, weights, risk)
    high = 1 - betting_lower(off, train_off, 1 - weights, risk)
    n, m = on.sum(), off.sum()
    limits = [beta.ppf(risk, m, n + 1), beta.ppf(1 - risk, m + 1, n)]
    fractions = [ratio * p / (1 - p) for p in limits]
    bound = min((low - v * high) / (1 - v) for v in fractions) if max(fractions) < 1 else 0.
    return dict(score_lower=bound, outside_lower=max(0., (bound - cap) / (1 - cap)),
                confidence=0.99)


def run(root):
    epoch = (0, 12.54)
    on, off, ratio, _, response = sample(root, epoch, 'train', OFF)
    train_on, train_off = on, off
    counts = on - ratio * off
    library, _, _, tail = envelopes(*response)
    weights = train_robust(counts / counts.sum(), np.vstack([library, tail]), 0.10)
    on, off, ratio, _, response = sample(root, epoch, 'validate', OFF)
    _, low, high, tail = envelopes(*response, steps=2600, sub=12)
    cap = maximum(weights, low, high, tail, 0.10)
    # Correct over the original and the additional contrast on this same control.
    return dict(weights=weights.tolist(), calibration_budget=0.10,
                exploratory_variance_check=variance_check(on, off, train_on, train_off, ratio, weights, cap),
                adjusted=score(on, off, ratio, weights, cap, error_rate=0.025),
                individual=score(on, off, ratio, weights, cap))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = run(args.inputs)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(result['adjusted'])
