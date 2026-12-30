"""Tests for the nastran sections library."""

from __future__ import annotations

import pytest
from shapely import Point, box, get_coordinates

import sectionproperties.pre.library.nastran_sections as ns
from sectionproperties.analysis import Section
from sectionproperties.pre import CompoundGeometry, Geometry
from sectionproperties.pre.library import rectangular_section

# recovery points C, D, E and F of Figures 9-106 to 9-109 (PBEAML figures for L section)
# of the MSC Nastran 2024.1 Quick Reference Guide, in the coordinates of the geometry.
# FCROSS and GBOX are not in the guide.
sections = [
    ("rod", (3, 16), [(0, 3), (3, 0), (0, -3), (-3, 0)]),
    ("tube", (3, 2.5, 16), [(0, 3), (3, 0), (0, -3), (-3, 0)]),
    ("tube2", (3, 0.5, 16), [(0, 3), (3, 0), (0, -3), (-3, 0)]),
    ("i", (5, 2, 3, 0.25, 0.375, 0.5), [(2.5, 5), (2, 0), (0, 0), (-0.5, 5)]),
    ("chan", (2, 4, 0.25, 0.5), [(2, 4), (2, 0), (0, 0), (0, 4)]),
    ("tee", (3, 4, 0.375, 0.25), [(1.5, 4), (3, 4), (1.5, 0), (0, 4)]),
    ("box", (4, 3, 0.375, 0.5), [(2, 1.5), (2, -1.5), (-2, -1.5), (-2, 1.5)]),
    ("bar", (2, 3), [(1, 1.5), (1, -1.5), (-1, -1.5), (-1, 1.5)]),
    ("cross", (1.5, 0.5, 3, 0.25), [(1, 3), (2, 1.5), (1, 0), (0, 1.5)]),
    ("h", (2, 1, 3, 0.25), [(3, 3), (3, 0), (0, 0), (0, 3)]),
    (
        "tee1",
        (3, 3.5, 0.375, 0.25),
        [(0.375, 1.5), (0.375, 0), (-3.5, 1.5), (0.375, 3)],
    ),
    ("i1", (1, 0.75, 4, 5), [(1.75, 5), (1.75, 0), (0, 0), (0, 5)]),
    ("chan1", (0.75, 1, 3, 4), [(1.75, 4), (1.75, 0), (0, 0), (0, 4)]),
    ("zed", (1.125, 0.5, 3.5, 4), [(1.625, 4), (2.75, 0), (1.125, 0), (0, 4)]),
    ("chan2", (0.375, 0.5, 2, 4), [(4, 2), (4, 0), (0, 0), (0, 2)]),
    ("tee2", (3, 4, 0.375, 0.5), [(1.75, 4), (3, 0), (0, 0), (1.25, 4)]),
    ("box1", (4, 3, 0.375, 0.5, 0.25, 0.75), [(4, 3), (4, 0), (0, 0), (0, 3)]),
    ("hexa", (0.5, 2, 1.5), [(1, 1.5), (1, 0), (2, 0.75), (0, 0.75)]),
    ("hat", (1.25, 0.25, 1.5, 0.5), [(2, 1.25), (2.5, 0), (0, 0), (0.5, 1.25)]),
    ("hat1", (4, 2, 1.5, 0.1875, 0.375), [(-2, 0), (2, 0), (-0.75, 2), (0.75, 2)]),
    (
        "dbox",
        (8, 3, 3, 0.5, 0.625, 0.75, 0.375, 0.25, 0.5, 0.375),
        [(0, 0), (8, 0), (8, 3), (0, 3)],
    ),
    ("l", (3, 6, 0.375, 0.625), [(0.625, 6), (3, 0), (0, 0), (0, 6)]),
    (
        "fcross",
        (9, 6, 0.75, 0.625, 2.1, 0.375, 4.5, 0.564),
        [(0, 4.5), (3, 0), (0, -4.5), (-3, 0)],
    ),
    ("gbox", (6, 2.5, 0.375, 0.25, 0.625, 1), [(6, 2.5), (6, 0), (0, 0), (0, 2.5)]),
]


def assert_points(points, expected):
    """Checks that a list of points matches the expected points."""
    assert len(points) == len(expected)

    for point, expected_point in zip(points, expected, strict=True):
        assert point == pytest.approx(expected_point, abs=1e-9)


@pytest.mark.parametrize(("name", "dims", "expected"), sections)
def test_recovery_points(name, dims, expected):
    """Tests the recovery points, which all lie on the edge of the section."""
    geom = getattr(ns, f"nastran_{name}")(*dims)

    assert_points(geom.recovery_points, expected)

    for point in geom.recovery_points:
        assert geom.geom.boundary.distance(Point(point)) < 1e-9


def test_box1_walls():
    """Tests that dim_5 is the right wall and dim_6 the left wall."""
    geom = ns.nastran_box1(4, 3, 0.375, 0.5, 0.25, 0.75)

    assert geom.geom.interiors[0].bounds == pytest.approx((0.75, 0.5, 3.75, 2.625))


@pytest.mark.parametrize(("name", "dims", "points"), sections)
def test_recovery_points_transform(name, dims, points):
    """Tests that the recovery points move with the section."""
    geom = getattr(ns, f"nastran_{name}")(*dims)

    assert_points(
        geom.shift_section(1, 2).recovery_points, [(x + 1, y + 2) for x, y in points]
    )
    assert_points(
        geom.rotate_section(90, (0, 0)).recovery_points, [(-y, x) for x, y in points]
    )
    assert_points(
        geom.mirror_section("x", (1, 2)).recovery_points,
        [(x, 4 - y) for x, y in points],
    )
    assert_points(
        geom.mirror_section("y", (1, 2)).recovery_points,
        [(2 - x, y) for x, y in points],
    )

    # the original geometry is unchanged
    assert_points(geom.recovery_points, points)


@pytest.mark.parametrize("rot_point", ["center", "centroid", (1, 2)])
def test_recovery_points_rotation_point(rot_point):
    """Tests that the recovery points use the same rotation point as the section."""
    geom = ns.nastran_tee(3, 4, 0.375, 0.25).rotate_section(0.5, rot_point, True)

    assert len(geom.recovery_points) == 4

    for point in geom.recovery_points:
        assert geom.geom.boundary.distance(Point(point)) < 1e-9


def test_recovery_points_center():
    """Tests transformations about the center of the section, and alignments."""
    geom = ns.nastran_tee(3, 4, 0.375, 0.25)

    assert_points(
        geom.rotate_section(180).recovery_points, [(1.5, 0), (0, 0), (1.5, 4), (3, 0)]
    )
    assert_points(
        geom.mirror_section("x").recovery_points, [(1.5, 0), (3, 0), (1.5, 4), (0, 0)]
    )
    assert_points(
        geom.align_to((10, 0), on="right").recovery_points,
        [(11.5, 4), (13, 4), (11.5, 0), (10, 4)],
    )

    cx, cy = geom.calculate_centroid()
    assert_points(
        geom.align_center().recovery_points,
        [(x - cx, y - cy) for x, y in geom.recovery_points],
    )


def test_recovery_points_compound_center():
    """Tests transformations of a compound geometry about its center."""
    geom = ns.nastran_hat1(4, 2, 1.5, 0.1875, 0.375)
    assert isinstance(geom, CompoundGeometry)

    assert_points(
        geom.rotate_section(180).recovery_points,
        [(2, 2), (-2, 2), (0.75, 0), (-0.75, 0)],
    )
    assert_points(
        geom.mirror_section("y").recovery_points,
        [(2, 0), (-2, 0), (0.75, 2), (-0.75, 2)],
    )

    # the plate (second region) moves to the top, with points C and D
    mirrored = geom.mirror_section("x")
    assert mirrored.geoms[1].geom.bounds == pytest.approx((-2, 1.625, 2, 2))
    assert_points(mirrored.recovery_points, [(-2, 2), (2, 2), (-0.75, 0), (0.75, 0)])

    # the mirror point can also be a list
    assert_points(
        geom.mirror_section("y", [0, 0]).recovery_points,
        [(2, 0), (-2, 0), (0.75, 2), (-0.75, 2)],
    )


@pytest.mark.parametrize(
    ("geom", "area"),
    [
        (ns.nastran_chan(2, 4, 0.25, 0.5).rotate_section(33), 2.75),
        (ns.nastran_h(2.2, 1.1, 3.3, 0.25), 4.18),
    ],
)
def test_recovery_points_stress(geom, area):
    """Tests that the stress is found at the corners, also if they are rounded."""
    sec = Section(geom.create_mesh(mesh_sizes=0.15))
    sec.calculate_geometric_properties()

    for stress in sec.get_stress_at_points(pts=geom.recovery_points, n=1):
        assert stress is not None
        assert stress[0] == pytest.approx(1 / area)


@pytest.mark.parametrize(("name", "dims"), [section[:2] for section in sections])
def test_recovery_points_on_vertices(name, dims):
    """Tests that recovery points at a vertex are exactly on that vertex."""
    geom = getattr(ns, f"nastran_{name}")(*dims)

    for new_geom in [
        geom,
        geom.shift_section(0.1, 0.7),
        geom.mirror_section("x", "centroid"),
        geom.rotate_section(33).shift_section(12345.678, 0.3),
    ]:
        vertices = get_coordinates(new_geom.geom)

        for point in new_geom.recovery_points:
            distance = abs(vertices - point).max(axis=1).min()
            assert distance == 0 or distance > 1e-3


def test_recovery_points_unchanged():
    """Tests that points set by the user near a vertex are not moved to it."""
    points = [(0.04, 0.04), (-0.04, -0.04)]
    geom = Geometry(box(0, 0, 1, 1), tol=1)
    geom.recovery_points = points
    assert geom.recovery_points == points
    assert_points(
        geom.shift_section(1, 2).recovery_points, [(1.04, 2.04), (0.96, 1.96)]
    )

    sec = Section(geom.create_mesh(mesh_sizes=0.05))
    sec.calculate_geometric_properties()
    inside, outside = sec.get_stress_at_points(pts=geom.recovery_points, mxx=1)
    assert inside is not None
    assert inside[0] == pytest.approx(-5.52)
    assert outside is None


def test_recovery_points_compound_tol():
    """Tests that the points of a compound follow vertices with a lower precision."""
    geom = Geometry(box(0, 0, 1, 1), tol=3) + Geometry(box(1, 0, 2, 1), tol=3)
    geom.recovery_points = [(2, 0), (2, 1), (0.5, 0.5)]

    shifted = geom.shift_section(x_offset=1 / 3)
    assert shifted.recovery_points[:2] == [(2.333, 0), (2.333, 1)]
    assert shifted.recovery_points[2] == pytest.approx((5 / 6, 0.5))

    sec = Section(shifted.create_mesh(mesh_sizes=0.05))
    sec.calculate_geometric_properties()

    for stress in sec.get_stress_at_points(pts=shifted.recovery_points, n=1):
        assert stress is not None
        assert stress[0] == pytest.approx(0.5)


def test_recovery_points_other_geometry():
    """Tests recovery points set by the user, and geometries without them."""
    geom = rectangular_section(d=2, b=1)
    assert geom.shift_section(1, 1).recovery_points == []
    assert (geom + geom.shift_section(1)).recovery_points == []

    geom.recovery_points = [Point(0, 0), Point(1, 2)]
    assert_points(geom.shift_section(1, 1).recovery_points, [(1, 1), (2, 3)])
    assert_points(
        geom.assign_control_point((0.5, 0.5)).shift_section(1, 1).recovery_points,
        [(1, 1), (2, 3)],
    )
