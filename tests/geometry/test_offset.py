"""Test cases for the offset perimeter method."""

from __future__ import annotations

import numpy as np
import pytest
import pytest_check as check
from shapely import Polygon
from shapely.ops import unary_union

import sectionproperties.pre.library.primitive_sections as sections
import sectionproperties.pre.library.steel_sections as steel_sections
from sectionproperties.analysis.section import Section
from sectionproperties.pre.geometry import (
    CompoundGeometry,
    Geometry,
    check_geometry_overlaps,
)
from sectionproperties.pre.pre import Material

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


def test_compound_offset_where_and_resolution():
    """Tests CompoundGeometry.offset_perimeter for all where values and resolution."""
    mat_box = Material("box", 200e3, 0.3, 1.0, 1.0, color="steelblue")
    mat_plate = Material("plate", 70e3, 0.3, 1.0, 1.0, color="orange")

    box = sections.rectangular_section(
        d=20, b=20, material=mat_box
    ) - sections.rectangular_section(d=10, b=10).shift_section(5, 5)
    plate = sections.rectangular_section(d=5, b=20, material=mat_plate).shift_section(
        0, 20
    )
    geom = box + plate
    single = Geometry(geom=unary_union([g.geom for g in geom.geoms]))

    # Exact matches against equivalent single Geometry across all combinations
    for amount in (1, -1):
        for where in ("exterior", "interior", "all"):
            res = geom.offset_perimeter(amount=amount, where=where)
            expected = single.offset_perimeter(amount=amount, where=where)
            assert not check_geometry_overlaps([g.geom for g in res.geoms])
            check.almost_equal(
                res.calculate_area(), expected.calculate_area(), rel=r_tol
            )
            assert [g.material for g in res.geoms] == [mat_box, mat_plate]

            res.create_mesh(mesh_sizes=[0])
            sec = Section(geometry=res)
            sec.calculate_geometric_properties()
            check.almost_equal(sec.get_area(), expected.calculate_area(), rel=r_tol)

    # Analytical check for hole growth (interior, +1): 500 - (100 + 40 + pi)
    res_int_pos = geom.offset_perimeter(amount=1, where="interior")
    check.almost_equal(res_int_pos.calculate_area(), 500 - (140 + np.pi), rel=r_tol)

    # Analytical check for hole shrinking (interior, -1): 500 - 8*8 = 436
    res_int_neg = geom.offset_perimeter(amount=-1, where="interior")
    check.almost_equal(res_int_neg.calculate_area(), 436.0, rel=r_tol)

    # Complete hole closure (interior, -5 on a 10x10 hole)
    res_closed = geom.offset_perimeter(amount=-5, where="interior")
    assert not check_geometry_overlaps([g.geom for g in res_closed.geoms])
    assert len(res_closed.holes) == 0
    check.almost_equal(res_closed.calculate_area(), 500.0, rel=r_tol)

    # Resolution is forwarded for positive exterior and all offsets
    for resolution in (2, 12, 24):
        for where in ("exterior", "all"):
            res = geom.offset_perimeter(amount=1, where=where, resolution=resolution)
            expected = single.offset_perimeter(
                amount=1, where=where, resolution=resolution
            )
            check.almost_equal(
                res.calculate_area(), expected.calculate_area(), rel=1e-6
            )


def test_compound_offset_multiple_holes_single_owner():
    """Tests shrinking multiple holes owned by the same region."""
    plate_with_two_holes = (
        sections.rectangular_section(d=20, b=40)
        - sections.rectangular_section(d=10, b=10).shift_section(5, 5)
        - sections.rectangular_section(d=10, b=10).shift_section(25, 5)
    )
    cap = sections.rectangular_section(d=5, b=40).shift_section(0, 20)
    geom = plate_with_two_holes + cap

    res = geom.offset_perimeter(amount=-1, where="interior")
    assert not check_geometry_overlaps([g.geom for g in res.geoms])
    check.almost_equal(res.calculate_area(), 1000 - 2 * 64, rel=r_tol)


def test_compound_offset_multi_region_hole():
    """Tests hole offset behaviour when a hole is bounded by multiple regions."""
    mat_a = Material("a", 200e3, 0.3, 1.0, 1.0, color="steelblue")
    mat_b = Material("b", 70e3, 0.3, 1.0, 1.0, color="orange")

    bottom = sections.rectangular_section(d=5, b=20, material=mat_a)
    top = sections.rectangular_section(d=5, b=20, material=mat_b).shift_section(0, 15)
    left = sections.rectangular_section(d=10, b=5, material=mat_a).shift_section(0, 5)
    right = sections.rectangular_section(d=10, b=5, material=mat_b).shift_section(15, 5)
    geom = bottom + top + left + right
    single = Geometry(geom=unary_union([g.geom for g in geom.geoms]))

    # Expanding a shared hole (material removal) is unambiguous and works
    res = geom.offset_perimeter(amount=1, where="interior")
    expected = single.offset_perimeter(amount=1, where="interior")
    assert not check_geometry_overlaps([g.geom for g in res.geoms])
    check.almost_equal(res.calculate_area(), expected.calculate_area(), rel=r_tol)
    assert [g.material for g in res.geoms] == [mat_a, mat_b, mat_a, mat_b]

    # Shrinking a shared hole is ambiguous and raises ValueError
    with pytest.raises(ValueError, match="multiple regions"):
        geom.offset_perimeter(amount=-1, where="interior")

    with pytest.raises(ValueError, match="multiple regions"):
        geom.offset_perimeter(amount=1, where="all")


def test_compound_offset_validation():
    """Tests validation errors for CompoundGeometry.offset_perimeter."""
    rect1 = sections.rectangular_section(d=20, b=20)
    rect2 = sections.rectangular_section(d=20, b=20).shift_section(20, 0)
    solid = rect1 + rect2

    for amount in (-1, 0, 1):
        with pytest.raises(ValueError, match="'where' must be"):
            solid.offset_perimeter(amount=amount, where="invalid")

    for amount in (-1, 1):
        with pytest.raises(ValueError, match="no holes"):
            solid.offset_perimeter(amount=amount, where="interior")


def test_compound_offset_nested_region_in_hole():
    """Tests that shrinking a hole containing another region raises ValueError."""
    box = sections.rectangular_section(d=20, b=20) - sections.rectangular_section(
        d=10, b=10
    ).shift_section(5, 5)
    bar = sections.rectangular_section(d=4, b=4).shift_section(8, 8)

    for geom in (box + bar, bar + box):
        with pytest.raises(ValueError, match="containing another region"):
            geom.offset_perimeter(amount=2, where="all")

        with pytest.raises(ValueError, match="containing another region"):
            geom.offset_perimeter(amount=-1, where="interior")


def test_compound_offset_single_remaining_region():
    """Tests positive offsets when erosion leaves only one region in a compound."""
    mat_main = Material("main", 200e3, 0.3, 1.0, 1.0, color="steelblue")
    mat_plate = Material("plate", 70e3, 0.3, 1.0, 1.0, color="orange")

    # Solid compound eroded down to a single region
    base = sections.rectangular_section(d=20, b=20, material=mat_main)
    plate = sections.rectangular_section(d=2, b=20, material=mat_plate).shift_section(
        0, 20
    )
    eroded_solid = (base + plate).offset_perimeter(amount=-3, where="exterior")
    assert len(eroded_solid.geoms) == 1

    for where in ("exterior", "all"):
        res = eroded_solid.offset_perimeter(amount=1, where=where)
        expected = eroded_solid.geoms[0].offset_perimeter(amount=1, where=where)
        assert len(res.geoms) == 1
        assert res.geoms[0].material == mat_main
        check.almost_equal(res.calculate_area(), expected.calculate_area(), rel=r_tol)

        res.create_mesh(mesh_sizes=[0])
        sec = Section(geometry=res)
        sec.calculate_geometric_properties()
        check.almost_equal(sec.get_area(), expected.calculate_area(), rel=r_tol)

    # Hollow compound eroded down to a single region
    box = sections.rectangular_section(
        d=20, b=20, material=mat_main
    ) - sections.rectangular_section(d=10, b=10).shift_section(5, 5)
    cap = sections.rectangular_section(d=4, b=20, material=mat_plate).shift_section(
        0, 20
    )
    eroded_box = (box + cap).offset_perimeter(amount=-4, where="exterior")
    assert len(eroded_box.geoms) == 1

    for amount in (1, 2):
        for where in ("exterior", "all"):
            res = eroded_box.offset_perimeter(amount=amount, where=where)
            expected = eroded_box.geoms[0].offset_perimeter(amount=amount, where=where)
            assert isinstance(res, CompoundGeometry)
            assert len(res.geoms) == 1
            assert res.geoms[0].material == mat_main
            check.almost_equal(
                res.calculate_area(), expected.calculate_area(), rel=r_tol
            )

            res.create_mesh(mesh_sizes=[0])
            sec = Section(geometry=res)
            sec.calculate_geometric_properties()
            check.almost_equal(sec.get_area(), expected.calculate_area(), rel=r_tol)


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
