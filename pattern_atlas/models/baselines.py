"""Compatibility names for the numerical models supplied by the Discovery toolkit."""
from ..adapters.discovery import baselines as _model

DEFAULT_PCA_COMPONENTS = _model.DEFAULT_PCA_COMPONENTS
PCAModel = _model.PCAModel
LogisticModel = _model.LogisticModel
fit_loco_pca = _model.fit_loco_pca
fit_loco_pca_suite = _model.fit_loco_pca_suite
project_pca_ridge = _model.project_pca_ridge
project_pca_ridge_masked = _model.project_pca_ridge_masked
tech_design_matrix = _model.tech_design_matrix
expected_binary_brier = _model.expected_binary_brier
sigmoid = _model.sigmoid
fit_logistic_ridge = _model.fit_logistic_ridge
fit_logistic_ridge_irls = _model.fit_logistic_ridge_irls
fit_logistic_ridge_prior = _model.fit_logistic_ridge_prior
predict_logistic_ridge_prior = _model.predict_logistic_ridge_prior
auc_score = _model.auc_score
build_pc_strata = _model.build_pc_strata
permute_within_strata = _model.permute_within_strata
