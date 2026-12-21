"""Exact small-case laboratory for Luby-Rackoff Feistel / qPRP (arXiv:2612.31358)."""

from .core import (
    feistel,
    feistel_inverse,
    all_round_functions,
    transcript_distribution,
    random_perm_distribution,
    tv_distance,
    nonadaptive_advantage,
    adaptive_two_query_advantage,
    permutation_distribution_b1,
    derivative_values,
    derivative_collision_probability,
    derivative_collision_analytic,
    simon_sample_distribution,
    simon_expected_probabilities,
    random_function_simon_expected,
    random_perm_derivative_collision,
    random_perm_simon_expected,
    paper_bound_qprp,
    paper_bound_qsprp,
    min_half_bits_for_bound,
    collision_probability,
)

__all__ = [
    "feistel", "feistel_inverse", "all_round_functions",
    "transcript_distribution", "random_perm_distribution",
    "tv_distance", "nonadaptive_advantage",
    "adaptive_two_query_advantage", "permutation_distribution_b1",
    "derivative_values", "derivative_collision_probability",
    "derivative_collision_analytic", "simon_sample_distribution",
    "simon_expected_probabilities", "random_function_simon_expected",
    "random_perm_derivative_collision", "random_perm_simon_expected",
    "paper_bound_qprp", "paper_bound_qsprp",
    "min_half_bits_for_bound", "collision_probability",
]
