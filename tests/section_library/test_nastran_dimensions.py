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


@pytest.mark.parametrize(
    ("dim_3", "dim_4", "area_void"),
    [(7.1, 0.5, 6.5 * 2.375), (0.8, 0.7, 6.3 * 2.125)],
)
def test_dbox_decimal_contact(dim_3, dim_4, area_void):
    """Tests walls that touch, on the right and on the left, despite round-off."""
    dims = {
        "dim_1": 8.0,
        "dim_2": 3.0,
        "dim_4": dim_4,
        "dim_5": 0.2,
        "dim_6": 0.8,
        "dim_7": 0.375,
        "dim_8": 0.25,
        "dim_9": 0.5,
        "dim_10": 0.375,
    }

    with pytest.raises(ValueError, match="Invalid geometry specified"):
        nastran_dbox(dim_3=dim_3, **dims)

    # a small gap leaves both voids
    gap = 0.001
    right = dim_3 > 4
    geom = nastran_dbox(dim_3=dim_3 - gap if right else dim_3 + gap, **dims)
    height, height_gap = (2.375, 2.125) if right else (2.125, 2.375)
    voids = area_void - gap * height + gap * height_gap
    assert geom.geom.is_valid
    assert len(geom.geom.interiors) == 2
    assert geom.calculate_area() == pytest.approx(8 * 3 - voids)


def test_dbox_large_contact():
    """Tests walls that touch at x = 6215.7, where round-off is larger."""
    dims = {f"dim_{i}": 30.0 for i in range(7, 11)}

    with pytest.raises(ValueError, match="Invalid geometry specified"):
        nastran_dbox(
            dim_1=6276.6,
            dim_2=3000.0,
            dim_3=6200.7,
            dim_4=50.0,
            dim_5=30.0,
            dim_6=60.9,
            **dims,
        )
