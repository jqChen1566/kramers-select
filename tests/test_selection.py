from kramers_select.criteria import select_combined, select_with_shell_coverage


def _records():
    return [
        {"i": 0, "j": 1, "s_pair": 1.0, "delta_I": 1.0, "soc_i": 0.0, "soc_j": 0.0,
         "j_weight": 0.5, "score": 1.0, "dominant_shell": "La:f"},
        {"i": 2, "j": 3, "s_pair": 0.8, "delta_I": 0.8, "soc_i": 0.1, "soc_j": 0.1,
         "j_weight": 0.6, "score": 0.8, "dominant_shell": "La:d"},
        {"i": 4, "j": 5, "s_pair": 0.6, "delta_I": 0.6, "soc_i": 0.0, "soc_j": 0.0,
         "j_weight": 0.4, "score": 0.6, "dominant_shell": "F:p"},
        {"i": 6, "j": 7, "s_pair": 0.9, "delta_I": 0.9, "soc_i": 0.2, "soc_j": 0.2,
         "j_weight": 0.7, "score": 0.9, "dominant_shell": "La:d"},
    ]


def test_shell_coverage_forces_all_targets():
    selected, coverage = select_with_shell_coverage(_records(), ["La:d", "La:s", "F:p"], 3)
    assert coverage["F:p"] == (4, 5)
    assert coverage["La:d"] == (6, 7)
    assert coverage["La:s"] is None
    keys = {tuple(sorted((record["i"], record["j"]))) for record in selected}
    assert keys == {(0, 1), (4, 5), (6, 7)}


def test_combined_selection_covers_and_ranks():
    chosen, coverage, scores = select_combined(_records(), ["La:f", "La:d", "F:p"], 3)
    assert [(record["i"], record["j"]) for record in chosen] == [(0, 1), (6, 7), (4, 5)]
    assert coverage["La:f"] == (0, 1)
    assert coverage["La:d"] == (6, 7)
    assert coverage["F:p"] == (4, 5)
    assert len(scores) == 4


def test_score_threshold_blocks_low_scores():
    chosen, coverage, scores = select_combined(
        _records(), ["La:f", "La:d", "F:p"], 3, score_threshold=0.6
    )
    assert coverage["F:p"] is None
    selected = [(record["i"], record["j"]) for record in chosen]
    assert (4, 5) not in selected
    assert len(selected) == len(set(selected))
    assert len(scores) == 4
