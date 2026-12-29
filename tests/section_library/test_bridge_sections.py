"""Tests for the bridge sections library."""

from __future__ import annotations

import pytest
from shapely import LineString, MultiLineString

import sectionproperties.pre.library.bridge_sections as bs

# Nominal Super T cross-section areas (mm^2), AS 5100.5:2017, Appendix D, Table
# D3(B)
super_t_areas = {
    1: 436_000,
    2: 472_100,
    3: 514_000,
    4: 555_800,
    5: 691_900,
}


@pytest.mark.parametrize("girder_type", [1, 2, 3, 4, 5])
def test_super_t_girder_area(girder_type: int):
    """Tests the cross-sectional area of the Super T girders.

    The nominal areas are compared to the tabulated values in AS 5100.5,
    Appendix D, Table D3(B).
    """
    geom = bs.super_t_girder_section(girder_type=girder_type)
    area = geom.calculate_area()

    assert area == pytest.approx(super_t_areas[girder_type], rel=5e-3)


@pytest.mark.parametrize(
    ("girder_type", "t_w"), [(1, 100), (2, 100), (3, 100), (4, 100), (5, 120)]
)
def test_super_t_girder_web_thickness(girder_type: int, t_w: float):
    """Tests the web thickness of the Super T girders.

    The webs should have a constant thickness of t_w, measured perpendicular
    to the inclined web faces.
    """
    geom = bs.super_t_girder_section(girder_type=girder_type)
    _, _, _ = bs.get_super_t_girder_dims(girder_type)
    d_fillet = 75
    web_slope = 10.556
    web_hyp = (1 + web_slope**2) ** 0.5

    # sample the section just below the fillet and near the web bottom; both
    # cuts sit inside the straight web region for every girder type
    for y in (-(d_fillet + 50), -300):
        chord = LineString([(0, y), (1_000, y)]).intersection(geom.geom)
        if isinstance(chord, MultiLineString):
            half_thickness = max(seg.length for seg in chord.geoms)
        else:
            half_thickness = chord.length
        thickness = half_thickness * web_slope / web_hyp

        assert thickness == pytest.approx(t_w, rel=0, abs=1e-6)
