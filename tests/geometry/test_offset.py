"""Test cases for the offset perimeter method."""

from __future__ import annotations

import numpy as np
import pytest
import pytest_check as check
from shapely import MultiLineString, MultiPolygon, Polygon, affinity, box
from shapely.ops import unary_union

import sectionproperties.pre.library.primitive_sections as sections
import sectionproperties.pre.library.steel_sections as steel_sections
from sectionproperties.analysis.section import Section
from sectionproperties.pre import Material
from sectionproperties.pre.geometry import (
    CompoundGeometry,
    Geometry,
    check_geometry_overlaps,
)

r_tol = 1e-3


def test_rectangular_offset():
    """Tests simple rectangular offsets."""
    # exterior negative offset
    rect = sections.rectangular_section(d=500, b=300)
    rect = rect.offset_perimeter(amount=-10, where="exterior")
    rect.create_mesh(mesh_sizes=[0])
    section = Section(geometry=rect)
    section.calculate_geometric_properties()
    area = 480 * 280
    check.almost_equal(section.get_area(), area, rel=r_tol)

    # exterior positive offset
    rect = sections.rectangular_section(d=500, b=300)
    rect = rect.offset_perimeter(amount=10, where="exterior")
    rect.create_mesh(mesh_sizes=[0])
    section = Section(geometry=rect)
    section.calculate_geometric_properties()
    area = 520 * 320 - (20 * 20 - np.pi * 10 * 10)
    check.almost_equal(section.get_area(), area, rel=r_tol)


def test_box_offset():
    """Tests offsets for RHS sections."""
    # exterior negative offset
    box = steel_sections.rectangular_hollow_section(d=200, b=100, t=10, r_out=0, n_r=1)
    box = box.offset_perimeter(amount=-5, where="exterior")
    box.create_mesh(mesh_sizes=[0])
    section = Section(geometry=box)
    section.calculate_geometric_properties()
    area = 190 * 90 - 180 * 80
    check.almost_equal(section.get_area(), area, rel=r_tol)

    # exterior positve offset
    box = steel_sections.rectangular_hollow_section(d=200, b=100, t=10, r_out=0, n_r=1)
    box = box.offset_perimeter(amount=5, where="exterior")
    box.create_mesh(mesh_sizes=[0])
    section = Section(geometry=box)
    section.calculate_geometric_properties()
    area = 210 * 110 - (10 * 10 - np.pi * 5 * 5) - 180 * 80
    check.almost_equal(section.get_area(), area, rel=r_tol)

    # interior negative offset
    box = steel_sections.rectangular_hollow_section(d=200, b=100, t=10, r_out=0, n_r=1)
    box = box.offset_perimeter(amount=-5, where="interior")
    box.create_mesh(mesh_sizes=[0])
    section = Section(geometry=box)
    section.calculate_geometric_properties()
    area = 200 * 100 - 170 * 70
    check.almost_equal(section.get_area(), area, rel=r_tol)

    # interior positive offset
    box = steel_sections.rectangular_hollow_section(d=200, b=100, t=10, r_out=0, n_r=1)
    box = box.offset_perimeter(amount=5, where="interior")
    box.create_mesh(mesh_sizes=[0])
    section = Section(geometry=box)
    section.calculate_geometric_properties()
    area = 200 * 100 - 190 * 90 + (10 * 10 - np.pi * 5 * 5)
    check.almost_equal(section.get_area(), area, rel=r_tol)

    # all negative offset
    box = steel_sections.rectangular_hollow_section(d=200, b=100, t=10, r_out=0, n_r=1)
    box = box.offset_perimeter(amount=-2.5, where="all")
    box.create_mesh(mesh_sizes=[50])
    section = Section(geometry=box)
    section.calculate_geometric_properties()
    area = 195 * 95 - 185 * 85 + (5 * 5 - np.pi * 2.5 * 2.5)
    check.almost_equal(section.get_area(), area, rel=r_tol)

    # all positive offset
    box = steel_sections.rectangular_hollow_section(d=200, b=100, t=10, r_out=0, n_r=1)
    box = box.offset_perimeter(amount=5, where="all")
    box.create_mesh(mesh_sizes=[0])
    section = Section(geometry=box)
    section.calculate_geometric_properties()
    area = 210 * 110 - (10 * 10 - np.pi * 5 * 5) - 170 * 70
    check.almost_equal(section.get_area(), area, rel=r_tol)


def test_compound_rectangular_offset():
    """Tests offsets for compound rectangular sections."""
    rect1 = sections.rectangular_section(d=50, b=50)
    rect2 = sections.rectangular_section(d=50, b=50).align_to(rect1, "right")
    geom = rect1 + rect2

    # shrink
    geom_neg = geom.offset_perimeter(amount=-5, where="exterior")
    geom_neg.create_mesh(mesh_sizes=[0])
    section = Section(geometry=geom_neg)
    section.calculate_geometric_properties()
    area = 90 * 40
    check.almost_equal(section.get_area(), area, rel=r_tol)

    # balloon case (two rectangles)
    geom = rect1 + rect2
    geom = geom.offset_perimeter(amount=5, where="exterior")

    # ensure there are no overlaps
    assert not check_geometry_overlaps([g.geom for g in geom.geoms])

    # calculate area
    geom.create_mesh(mesh_sizes=[0])
    section = Section(geometry=geom)
    section.calculate_geometric_properties()
    area = 100 * 50 + 2 * (5 * 100 + 5 * 50) + np.pi * 5**2
    check.almost_equal(section.get_area(), area, rel=r_tol)

    # balloon case (three rectangles)
    geom = rect1 + rect2 + rect1.align_to(rect2, "right")
    geom = geom.offset_perimeter(amount=5, where="exterior")

    # ensure there are no overlaps
    assert not check_geometry_overlaps([g.geom for g in geom.geoms])

    # calculate area
    geom.create_mesh(mesh_sizes=[0])
    section = Section(geometry=geom)
    section.calculate_geometric_properties()
    area = 150 * 50 + 2 * (5 * 150 + 5 * 50) + np.pi * 5**2
    check.almost_equal(section.get_area(), area, rel=r_tol)


def test_compound_rectangular_isection_offset_corrode():
    """Tests offsets for a complex compound section."""
    d = 300
    b = 150
    tf = 10
    tw = 8
    r = 12
    b_p = 250
    t_p = 16
    ub = steel_sections.i_section(d=d, b=b, t_f=tf, t_w=tw, r=r, n_r=16)
    plate = (
        sections.rectangular_section(b=b_p, d=t_p)
        .align_center(align_to=ub)
        .align_to(other=ub, on="top")
    )
    geom_test = ub + plate
    geom_test = geom_test.offset_perimeter(amount=-2, where="exterior")
    geom_test.create_mesh(mesh_sizes=[0])
    section_test = Section(geometry=geom_test)
    section_test.calculate_geometric_properties()

    ub_corroded = steel_sections.mono_i_section(
        d=298,
        b_t=146,
        b_b=146,
        t_ft=8,
        t_fb=6,
        t_w=4,
        r=14,
        n_r=16,
    )
    plate_corroded1 = (
        sections.rectangular_section(b=146, d=2)
        .align_center(align_to=ub_corroded)
        .align_to(other=ub_corroded, on="top")
    )
    plate_corroded2 = (
        sections.rectangular_section(b=246, d=12)
        .align_center(align_to=ub_corroded)
        .align_to(other=plate_corroded1, on="top")
    )
    rad_l = (
        draw_radius(2, 8)
        .align_to(other=plate_corroded1, on="left")
        .align_to(other=plate_corroded2, on="bottom")
    )
    rad_r = (
        draw_radius(2, 8)
        .mirror_section("y", (2, 0))
        .align_to(other=plate_corroded1, on="right")
        .align_to(other=plate_corroded2, on="bottom")
    )
    geom_corroded = ub_corroded + plate_corroded1 + plate_corroded2 + rad_l + rad_r
    geom_corroded.create_mesh(mesh_sizes=[0])
    section_corroded = Section(geometry=geom_corroded)
    section_corroded.calculate_geometric_properties()

    check.almost_equal(section_test.get_area(), section_corroded.get_area(), rel=r_tol)


def test_compound_stiffened_isection():
    """Tests full erosion of a geometry.

    Tests that plates 1 and 2 can be eroded to nothing and a valid Section can
    still be generated without errors.
    """
    uc = steel_sections.i_section(d=400, b=400, t_f=25, t_w=25, r=30, n_r=8)
    plate1 = (
        sections.rectangular_section(b=500, d=10)
        .align_center(align_to=uc)
        .align_to(other=uc, on="top")
    )
    plate2 = (
        sections.rectangular_section(b=500, d=10)
        .align_center(align_to=uc)
        .align_to(other=uc, on="bottom")
    )
    geom = uc + plate1 + plate2

    new_geom = geom.offset_perimeter(-9)
    new_geom.create_mesh(mesh_sizes=[0])
    Section(geometry=new_geom)

    new_geom = geom.offset_perimeter(-10)
    new_geom.create_mesh(mesh_sizes=[0])
    Section(geometry=new_geom)

    new_geom = geom.offset_perimeter(-11)
    new_geom.create_mesh(mesh_sizes=[0])
    Section(geometry=new_geom)


def draw_radius(r: float, n: int) -> Geometry:
    """Draws a radius.

    Args:
        r: Radius
        n: Number of points

    Returns:
        Geometry object describing the radius
    """
    points = []

    # calculate radius of points
    for i in range(n):
        # determine angle
        t = i * 1.0 / max(1, n - 1) * np.pi * 0.5

        x = r * np.cos(t)
        y = r * np.sin(t)
        points.append([x, y])

    points.append([r, r])

    return Geometry(Polygon(points))


@pytest.mark.parametrize("reverse", [False, True])
def test_compound_split_frame_offset(reverse: bool):
    """Check both interfaces and the meshed area of a split hollow section."""
    opening = box(5, 5, 15, 15)
    frame = box(0, 0, 20, 20) - opening
    left_poly = frame & box(0, 0, 10, 20)
    right_poly = frame & box(10, 0, 20, 20)
    assert isinstance(left_poly, Polygon)
    assert isinstance(right_poly, Polygon)
    left = Geometry(left_poly)
    right = Geometry(right_poly, material=Material("right", 2, 0, 1, 1, "r"))
    geom = right + left if reverse else left + right
    result = geom.offset_perimeter(amount=1, where="exterior")

    halves = [g.geom for g in result.geoms]
    assert [g.material for g in result.geoms] == [g.material for g in geom.geoms]
    assert not check_geometry_overlaps(halves)
    assert (halves[0] & halves[1]).equals(
        MultiLineString([[(10, -1), (10, 5)], [(10, 15), (10, 21)]])
    )
    outline = unary_union(halves)
    assert isinstance(outline, Polygon)
    assert len(outline.interiors) == 1
    assert Polygon(outline.interiors[0]).equals(opening)

    area = 300 + 80 + np.pi
    check.almost_equal(result.calculate_area(), area, rel=r_tol)
    for half, original in zip(halves, geom.geoms, strict=True):
        assert half.covers(original.geom)
        check.almost_equal(half.area, area / 2, rel=r_tol)

    result.create_mesh(mesh_sizes=[0])
    section = Section(geometry=result)
    section.calculate_geometric_properties()
    check.almost_equal(section.get_area(), area, rel=r_tol)


def test_compound_offset_multiple_openings():
    """An offset wider than the walls must leave both openings intact."""
    outer = box(0, 0, 20, 20)
    lower = Geometry(box(5, 3, 15, 7))
    upper = Geometry(box(5, 13, 15, 17))
    openings = lower.geom | upper.geom
    left = Geometry(box(0, 0, 10, 20)) - lower - upper
    material = Material("right", 2, 0, 1, 1, "r")
    right = Geometry(box(10, 0, 20, 20), material) - lower - upper
    result = (left + right).offset_perimeter(amount=6, where="exterior")
    polys = [g.geom for g in result.geoms]
    assert not check_geometry_overlaps(polys)
    assert (outer - unary_union(polys)).equals(openings)
    assert [g.material for g in result.geoms] == [left.material, material]
    check.almost_equal(result.calculate_area(), 320 + 80 * 6 + np.pi * 36, rel=r_tol)


def test_compound_offset_four_sides():
    """Each region contributes one edge of the opening."""
    material = Material("bottom", 2, 0, 1, 1, "r")
    geom = (
        Geometry(box(0, 0, 20, 5), material)
        + Geometry(box(0, 15, 20, 20))
        + Geometry(box(0, 5, 5, 15))
        + Geometry(box(15, 5, 20, 15))
    )
    result = geom.offset_perimeter(amount=1, where="exterior")
    polys = [g.geom for g in result.geoms]
    assert not check_geometry_overlaps(polys)
    assert (box(0, 0, 20, 20) - unary_union(polys)).equals(box(5, 5, 15, 15))
    assert [g.material for g in result.geoms] == [g.material for g in geom.geoms]
    check.almost_equal(result.calculate_area(), 300 + 80 + np.pi, rel=r_tol)


@pytest.mark.parametrize(
    ("outer", "cut", "message"),
    [
        (box(0, 0, 20, 20) - box(10, 18, 20, 20), box(0, 0, 10, 20), "overlap"),
        (box(0, 0, 20, 20), Polygon([(0, 0), (20, 0), (20, 20)]), "gap"),
    ],
)
@pytest.mark.parametrize(("scale", "amount"), [(1, 1), (25, 0.001)])
def test_compound_offset_shared_corner(
    outer: Polygon, cut: Polygon, message: str, scale: float, amount: float
):
    """Reject overlaps or gaps when interfaces end at outside corners."""
    frame = Geometry(outer) - Geometry(box(5, 5, 15, 15))
    geom = (frame & Geometry(cut)) + (frame - Geometry(cut))
    regions = [
        Geometry(affinity.scale(g.geom, scale, scale, origin=(0, 0)))
        for g in geom.geoms
    ]
    with pytest.raises(RuntimeError, match=message):
        CompoundGeometry(regions).offset_perimeter(amount=amount, where="exterior")


@pytest.mark.parametrize("angle", [17.3, 33.33])
def test_compound_offset_rotated_plate(angle: float):
    """Keep the entire outside strip at rotated flange-to-plate joints."""
    beam = steel_sections.i_section(d=300, b=150, t_f=10, t_w=8, r=12, n_r=8)
    plate = Geometry(box(-50, 300, 200, 316))
    expected = (beam.geom | plate.geom).buffer(1).area

    def transform(region: Geometry) -> Geometry:
        if angle == 17.3:
            return Geometry(affinity.rotate(region.geom, angle, origin=(3.1, 2.7)))
        rotated = affinity.rotate(region.geom, angle, origin=(0, 0))
        return Geometry(affinity.translate(rotated, 12345.678, -9876.543))

    result = (transform(beam) + transform(plate)).offset_perimeter(amount=1)
    assert unary_union([g.geom for g in result.geoms]).area == pytest.approx(expected)


@pytest.mark.parametrize("plate", [box(4, 20, 16, 25), box(-4, 20, 24, 25)])
def test_compound_offset_hollow_plate(plate: Polygon):
    """Check the outline with a narrower or wider plate above the opening."""
    opening = box(5, 5, 15, 15)
    outer = box(0, 0, 20, 20)
    frame = Geometry(outer) - Geometry(opening)
    result = (frame + Geometry(plate)).offset_perimeter(amount=1)
    expected = (outer | plate).buffer(1).area - opening.area
    assert unary_union([g.geom for g in result.geoms]).area == pytest.approx(expected)


def test_compound_offset_bar_collision():
    """Allow a bar to grow inside the opening until it overlaps the frame."""
    opening = Geometry(box(5, 5, 15, 15))
    left = Geometry(box(0, 0, 10, 20)) - opening
    right = Geometry(box(10, 0, 20, 20)) - opening
    bar = Geometry(box(8, 8, 12, 12))
    frame = Geometry(box(0, 0, 20, 20)) - opening
    expected = (frame + bar).offset_perimeter(amount=1)
    split = left + right + bar
    result = split.offset_perimeter(amount=1)
    polys = [g.geom for g in result.geoms]
    assert result.calculate_area() == pytest.approx(expected.calculate_area())
    assert (unary_union(polys[:2]) & opening.geom).area == 0
    assert not check_geometry_overlaps(polys)

    with pytest.raises(RuntimeError, match="overlap"):
        split.offset_perimeter(amount=4)


@pytest.mark.parametrize("reverse", [False, True])
def test_compound_offset_whole_opening(reverse: bool):
    """The first region contains a whole opening and has one exposed line."""
    outer = box(0, 0, 40, 20)
    openings = box(3, 3, 18, 17) | box(21, 3, 37, 17)
    regions: list[Geometry] = []
    for start, end in [(0, 19), (19, 24), (24, 40)]:
        part = box(start, 0, end, 20) - openings
        assert isinstance(part, Polygon)
        regions.append(Geometry(part))
    if reverse:
        regions.reverse()
    result = CompoundGeometry(regions).offset_perimeter(amount=5)
    polys = [g.geom for g in result.geoms]
    assert not check_geometry_overlaps(polys)
    assert (outer - unary_union(polys)).equals(openings)
    check.almost_equal(result.calculate_area(), 366 + 120 * 5 + np.pi * 25, rel=r_tol)


@pytest.mark.parametrize("reverse", [False, True])
def test_compound_offset_vertex_contact(reverse: bool):
    """A region touching the outside only at a vertex must not grow."""
    outer = box(0, 0, 20, 30)
    openings = box(5, 5, 15, 13) | box(5, 17, 15, 25)
    inner = Polygon([(0, 9), (3, 5), (5, 5), (5, 13), (3, 13)])
    left = (box(0, 0, 10, 30) - openings) - inner
    right = box(10, 0, 20, 30) - openings
    assert isinstance(left, MultiPolygon)
    assert isinstance(right, Polygon)
    regions = [Geometry(p) for p in (*left.geoms, right, inner)]
    if reverse:
        regions.reverse()
    result = CompoundGeometry(regions).offset_perimeter(amount=1)
    polys = [g.geom for g in result.geoms]
    assert polys[0 if reverse else -1].equals(inner)
    assert not check_geometry_overlaps(polys)
    assert (outer - unary_union(polys)).equals(openings)
    check.almost_equal(result.calculate_area(), 440 + 100 + np.pi, rel=r_tol)


@pytest.mark.parametrize(("scale", "shift"), [(1, 0), (10, 1e7)])
def test_compound_offset_rotated_frame(scale: float, shift: float):
    """Rounding at flat caps should allow large offsets of a split frame."""
    frame = box(0, 0, 20, 20) - box(5, 5, 15, 15)
    regions: list[Geometry] = []
    for x in (0, 10):
        half = frame & box(x, 0, x + 10, 20)
        assert isinstance(half, Polygon)
        scaled = affinity.scale(half, scale, scale, origin=(0, 0))
        rotated = affinity.rotate(scaled, 17.3, origin=(0, 0))
        regions.append(Geometry(affinity.translate(rotated, shift, -shift)))
    result = CompoundGeometry(regions).offset_perimeter(amount=50 * scale)
    expected = (box(0, 0, 20, 20).buffer(50).area - 100) * scale**2
    assert result.calculate_area() == pytest.approx(expected)
