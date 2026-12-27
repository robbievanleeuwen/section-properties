"""Tests for the dimension checks of the nastran sections library."""

from __future__ import annotations

import pytest

from sectionproperties.pre.library import nastran_dbox


def test_dbox_center_wall():
    """Tests that a center wall that reaches the right wall raises an error."""
    dims = {
        "dim_1": 8.0,
        "dim_2": 3.0,
        "dim_4": 0.5,
        "dim_5": 0.625,
        "dim_6": 0.75,
        "dim_7": 0.375,
        "dim_8": 0.25,
        "dim_9": 0.5,
        "dim_10": 0.375,
    }

    geom = nastran_dbox(dim_3=6.5, **dims)
    left = (6.5 - 0.5 - 0.3125) * (3 - 0.375 - 0.25)
    right = (8 - 0.75 - 6.5 - 0.3125) * (3 - 0.5 - 0.375)
    assert geom.calculate_area() == pytest.approx(8 * 3 - left - right)

    for dim_3 in (6.9375, 7.0, 7.2):
        with pytest.raises(ValueError, match="Invalid geometry specified"):
            nastran_dbox(dim_3=dim_3, **dims)
