"""Compatibility names for the numerical models supplied by the Discovery toolkit."""
from ..adapters.discovery import baselines as _model

DEFAULT_PCA_COMPONENTS = _model.DEFAULT_PCA_COMPONENTS
PCAModel = _model.PCAModel
LogisticModel = _model.LogisticModel
fit_loco_pca = _model.fit_loco_pca
fit_loco_pca_suite = _model.fit_loco_pca_suite
project_pca_ridge = _model.project_pca_ridge
tech_design_matrix = _model.tech_design_matrix
expected_binary_brier = _model.expected_binary_brier
fit_logistic_ridge = _model.fit_logistic_ridge
auc_score = _model.auc_score
build_pc_strata = _model.build_pc_strata
permute_within_strata = _model.permute_within_strata
