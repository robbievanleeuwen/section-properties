"""Tests for the dimension checks of the nastran sections library."""

from __future__ import annotations

import pytest

from sectionproperties.pre.library import (
    nastran_box1,
    nastran_dbox,
    nastran_fcross,
    nastran_gbox,
    nastran_i,
)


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


def test_box1_gbox_decimal_contact():
    """Tests flanges that touch in the BOX1 and GBOX sections, despite round-off."""
    dims = {"dim_1": 8.0, "dim_3": 0.7, "dim_4": 0.1, "dim_5": 0.5}

    for func, dim_6, width in ((nastran_box1, 0.5, 7), (nastran_gbox, 2.0, 2)):
        with pytest.raises(ValueError, match="Invalid geometry specified"):
            func(dim_2=0.8, dim_6=dim_6, **dims)

        # a small gap leaves the void
        geom = func(dim_2=0.801, dim_6=dim_6, **dims)
        assert geom.geom.is_valid
        (void,) = geom.geom.interiors
        assert void.bounds[2] - void.bounds[0] == pytest.approx(width)
        assert void.bounds[3] - void.bounds[1] == pytest.approx(0.001)


def test_i_fcross_decimal_contact():
    """Tests edges that touch in the I and FCROSS sections, despite round-off."""
    dims_i = {"dim_2": 3.0, "dim_3": 2.0, "dim_4": 0.3, "dim_5": 0.7, "dim_6": 0.1}
    dims_f = {"dim_3": 0.5, "dim_4": 0.6, "dim_5": 3.0, "dim_7": 0.7}

    with pytest.raises(ValueError, match="Invalid geometry specified"):
        nastran_i(dim_1=0.8, **dims_i)
    with pytest.raises(ValueError, match="Invalid geometry specified"):
        nastran_fcross(dim_1=0.8, dim_2=9.0, dim_6=0.1, dim_8=0.5, **dims_f)

    # a small gap leaves the web of the I section
    geom = nastran_i(dim_1=0.801, **dims_i)
    assert geom.geom.is_valid
    area = 3 * 0.7 + 2 * 0.1 + 0.001 * 0.3
    assert geom.calculate_area() == pytest.approx(area)


def test_box1_large_contact():
    """Tests flanges that touch at 3947.2 + 154.4 = 4101.6."""
    dims = {"dim_1": 8000.0, "dim_3": 3947.2, "dim_4": 154.4, "dim_5": 50.0}

    with pytest.raises(ValueError, match="Invalid geometry specified"):
        nastran_box1(dim_2=4101.6, dim_6=50.0, **dims)


@pytest.mark.parametrize(
    ("dim_1", "dim_5", "dim_7"),
    [
        (6.0, 5.0, 5.0),  # overlap at the corners
        (10.0, 5.0, 9.0),  # overlap, with different depth and width
        (6.0, 4.0, 5.0),  # touch along an edge
        (6.0, 5.0, 4.0),
        (6.0, 4.0, 4.0),  # touch at a point
    ],
)
def test_fcross_flanges_meet(dim_1, dim_5, dim_7):
    """Tests that adjacent flanges that overlap or touch raise an error."""
    dims = {"dim_1": dim_1, "dim_2": 6.0, "dim_3": 0.5, "dim_4": 0.5}

    with pytest.raises(ValueError, match=r"^Invalid geometry specified\.$"):
        nastran_fcross(dim_5=dim_5, dim_6=1.0, dim_7=dim_7, dim_8=1.0, **dims)


def test_fcross_flanges_meet_round_off():
    """Tests flanges that touch where 0.5 * (0.8 - 0.6) is not exactly 0.1."""
    dims = {"dim_1": 0.8, "dim_2": 0.8, "dim_3": 0.1, "dim_4": 0.1}

    with pytest.raises(ValueError, match=r"^Invalid geometry specified\.$"):
        nastran_fcross(dim_5=0.6, dim_6=0.1, dim_7=0.6, dim_8=0.1, **dims)


@pytest.mark.parametrize(("dim_5", "dim_7"), [(5.0, 3.9), (3.9, 5.0), (3.999, 5.0)])
def test_fcross_flanges_apart(dim_5, dim_7):
    """Tests that flanges that are apart in one direction are still accepted."""
    geom = nastran_fcross(
        dim_1=6.0,
        dim_2=6.0,
        dim_3=0.5,
        dim_4=0.5,
        dim_5=dim_5,
        dim_6=1.0,
        dim_7=dim_7,
        dim_8=1.0,
    )

    # four flanges, and two webs that cross
    area = 2 * dim_5 + 2 * dim_7 + 2 * 4 * 0.5 - 0.5 * 0.5
    assert geom.geom.is_valid
    assert geom.calculate_area() == pytest.approx(area)
