"""Compatibility adapter delegating ridge logistic models to `adaptive_kinship.baselines`."""
from __future__ import annotations

import numpy as np

from ..adapters.discovery import baselines as _model
from .short_ld import ERROR_RATE

fit_ridge_logistic_irls = _model.fit_logistic_ridge_irls
fit_ridge_logistic_prior = _model.fit_logistic_ridge_prior


def sigmoid(x: np.ndarray) -> np.ndarray:
    """Apply the logistic function after clipping the linear predictor to [-30, 30]."""
    return _model.sigmoid(x, clip=30.0)


def predict_ridge_logistic(
    X: np.ndarray,
    intercept: float,
    coef: np.ndarray,
    *,
    error: float = ERROR_RATE,
) -> np.ndarray:
    """Predict error-bounded Bernoulli probabilities in [error, 1 - error]."""
    return _model.predict_logistic_ridge_prior(X, intercept, coef, error=error)
