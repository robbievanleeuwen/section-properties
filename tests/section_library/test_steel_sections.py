"""Tests for the steel sections library."""

from __future__ import annotations

import warnings

import pytest

import sectionproperties.pre.library.steel_sections as ss
from sectionproperties.analysis import Section
from sectionproperties.pre.library import circular_section


def test_angle_section_toe_thickness():
    """Tests the angle section when the toe thickness equals the thickness."""
    geom = ss.angle_section(d=20, b=20, t=3, r_r=3.5, r_t=3, n_r=16)
    geom.create_mesh(mesh_sizes=1.0)
    sec = Section(geom)

    # check for no additional warnings
    with pytest.warns() as record:  # noqa: PT031
        warnings.warn("user", UserWarning, stacklevel=1)
        sec.calculate_geometric_properties()
        sec.calculate_warping_properties()

    assert len(record) == 1


def test_hollow_section_wall_thickness():
    """Tests that hollow sections with overlapping walls raise an error."""
    match = "walls of the hollow section are too thick"

    with pytest.raises(ValueError, match=match):
        ss.circular_hollow_section(d=48, t=30, n=64)

    with pytest.raises(ValueError, match=match):
        ss.elliptical_hollow_section(d_x=50, d_y=25, t=13, n=64)

    with pytest.raises(ValueError, match=match):
        ss.rectangular_hollow_section(d=100, b=50, t=26, r_out=0, n_r=1)

    with pytest.raises(ValueError, match=match):
        ss.rectangular_hollow_section(d=100, b=50, t=6, t_w=26, r_out=0, n_r=1)

    with pytest.raises(ValueError, match=match):
        ss.polygon_hollow_section(d=100, t=47, n_sides=8)

    # flanges, and webs at the bottom and at the top
    with pytest.raises(ValueError, match=match):
        ss.box_girder_section(d=1200, b_t=1200, b_b=400, t_ft=700, t_fb=600, t_w=50)

    with pytest.raises(ValueError, match=match):
        ss.box_girder_section(d=1200, b_t=1200, b_b=400, t_ft=100, t_fb=80, t_w=250)

    with pytest.raises(ValueError, match=match):
        ss.box_girder_section(d=1200, b_t=400, b_b=1200, t_ft=100, t_fb=80, t_w=250)


def test_hollow_section_solid():
    """Tests that walls of exactly half the section give the solid section."""
    chs = ss.circular_hollow_section(d=48, t=24, n=64)
    solid = circular_section(d=48, n=64)
    assert chs.calculate_area() == pytest.approx(solid.calculate_area())

    rhs = ss.rectangular_hollow_section(d=100, b=50, t=25, r_out=0, n_r=1)
    assert rhs.calculate_area() == pytest.approx(100 * 50)


@pytest.mark.parametrize("r_out", [0, 1, 2, 4])
@pytest.mark.parametrize("lip", [0, 1, 2])
def test_cee_zed_no_lip(lip, r_out):
    """Tests that a lip not longer than the thickness is no lip, for any radius."""
    d, b, t, n_r = 100, 40, 2, 8
    cee = ss.cee_section(d=d, b=b, l=lip, t=t, r_out=r_out, n_r=n_r)
    zed = ss.zed_section(d=d, b_l=b, b_r=b, l=lip, t=t, r_out=r_out, n_r=n_r)

    # same section as without a lip
    cee_0 = ss.cee_section(d=d, b=b, l=0, t=t, r_out=r_out, n_r=n_r)
    zed_0 = ss.zed_section(d=d, b_l=b, b_r=b, l=0, t=t, r_out=r_out, n_r=n_r)
    assert cee.geom.equals(cee_0.geom)
    assert zed.geom.equals(zed_0.geom)

    # web and two flanges
    if r_out == 0:
        area = d * t + 2 * (b - t) * t
        assert cee.calculate_area() == pytest.approx(area)
        assert zed.calculate_area() == pytest.approx(area)


def test_cee_zed_short_lip():
    """Tests that a lip just longer than the thickness is still drawn."""
    area = 100 * 2 + 2 * 38 * 2 + 2 * 1 * 2
    cee = ss.cee_section(d=100, b=40, l=3, t=2, r_out=0, n_r=1)
    zed = ss.zed_section(d=100, b_l=40, b_r=40, l=3, t=2, r_out=0, n_r=1)

    assert cee.calculate_area() == pytest.approx(area)
    assert zed.calculate_area() == pytest.approx(area)
