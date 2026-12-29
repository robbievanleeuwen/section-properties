"""Tests for the steel sections library."""

from __future__ import annotations

import warnings

import numpy as np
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


@pytest.mark.parametrize("error", [-1e-14, -3e-16, 0, 3e-16, 1e-14])
def test_hollow_section_solid_round_off(error):
    """Tests that round-off in half the section still gives the solid section."""
    f = 1 + error
    sections = [
        (
            ss.circular_hollow_section(d=48, t=24 * f, n=64),
            64 * 288 * np.sin(np.pi / 32),
        ),
        (
            ss.elliptical_hollow_section(d_x=50, d_y=25, t=12.5 * f, n=64),
            64 * 156.25 * np.sin(np.pi / 32),
        ),
        (ss.rectangular_hollow_section(d=100, b=50, t=25 * f, r_out=0, n_r=1), 5000),
        (
            ss.polygon_hollow_section(d=100, t=50 * np.cos(np.pi / 8) * f, n_sides=8),
            8 * 1250 * np.sin(np.pi / 4),
        ),
        (
            ss.box_girder_section(d=30, b_t=164, b_b=84, t_ft=15 * f, t_fb=15, t_w=6),
            30 * (164 + 84) / 2,
        ),
    ]

    for geom, area in sections:
        assert geom.geom.is_valid
        assert len(geom.geom.interiors) == 0
        assert geom.calculate_area() == pytest.approx(area)


@pytest.mark.parametrize(("n_sides", "r_in"), [(8, 20), (3, 5)])
def test_polygon_hollow_section_solid_radius(n_sides, r_in):
    """Tests that the corners stay rounded if the walls just meet."""
    n_r = 6
    t = 50 * np.cos(np.pi / n_sides)
    geom = ss.polygon_hollow_section(d=100, t=t, n_sides=n_sides, r_in=r_in, n_r=n_r)

    # the outer radii merge to a circle, drawn with n_r - 1 segments for each corner
    n = n_sides * (n_r - 1)
    assert geom.geom.is_valid
    assert len(geom.geom.interiors) == 0
    assert len(geom.points) == len(set(geom.points)) == n
    assert geom.calculate_area() == pytest.approx(
        0.5 * n * t**2 * np.sin(2 * np.pi / n)
    )


def test_box_girder_flanges_meet():
    """Tests flanges that just meet, where 0.1 + 0.2 is not exactly 0.3."""
    geom = ss.box_girder_section(d=0.3, b_t=5, b_b=3, t_ft=0.1, t_fb=0.2, t_w=0.1)
    assert geom.geom.is_valid
    assert len(geom.geom.interiors) == 0
    assert geom.calculate_area() == pytest.approx(0.3 * 4)


@pytest.mark.parametrize(("b_t", "b_b"), [(164, 84), (84, 164)])
def test_box_girder_webs_meet(b_t, b_b):
    """Tests inclined webs that just meet, which leave a triangular void."""
    dims = {"d": 30, "b_t": b_t, "b_b": b_b, "t_ft": 6, "t_fb": 6}
    geom = ss.box_girder_section(t_w=30, **dims)
    (void,) = geom.geom.interiors
    x_min, y_min, x_max, y_max = void.bounds

    assert geom.geom.is_valid
    assert len(set(void.coords)) == 3
    assert x_max - x_min == pytest.approx(48)
    assert y_max - y_min == pytest.approx(18)
    assert geom.calculate_area() == pytest.approx(30 * (164 + 84) / 2 - 48 * 18 / 2)

    # the mesh keeps the void
    geom.create_mesh(mesh_sizes=50)
    sec = Section(geom)
    sec.calculate_geometric_properties()
    assert sec.get_area() == pytest.approx(3288)

    # webs that are just too thick
    with pytest.raises(ValueError, match="walls of the hollow section are too thick"):
        ss.box_girder_section(t_w=30.000001, **dims)


@pytest.mark.parametrize(
    ("d", "b_t", "b_b", "t_f", "t_w"),
    [(2100, 11480, 5880, 420, 2100), (3009, 20461.2, 12437.2, 902.7, 4453.32)],
)
def test_box_girder_webs_meet_large(d, b_t, b_b, t_f, t_w):
    """Tests webs that just meet in large sections, where round-off is larger."""
    geom = ss.box_girder_section(d=d, b_t=b_t, b_b=b_b, t_ft=t_f, t_fb=t_f, t_w=t_w)
    (void,) = geom.geom.interiors

    # the webs slope at 3 vertical to 4 horizontal
    h = d - 2 * t_f
    assert geom.geom.is_valid
    assert len(set(void.coords)) == 3
    assert geom.calculate_area() == pytest.approx(d * (b_t + b_b) / 2 - h * h * 4 / 3)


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
