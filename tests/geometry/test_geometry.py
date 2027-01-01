"""Tests for various geometry methods and classes."""

from __future__ import annotations

import json
import platform
import sys
from pathlib import Path

import pytest
import pytest_check as check
from shapely import (
    GeometryCollection,
    LineString,
    MultiPolygon,
    Point,
    Polygon,
    box,
    wkt,
)

import sectionproperties.pre.geometry as sp_geom
import sectionproperties.pre.library.nastran_sections as nastran_sections
import sectionproperties.pre.library.primitive_sections as primitive_sections
import sectionproperties.pre.library.steel_sections as steel_sections
from sectionproperties.analysis.section import Section
from sectionproperties.pre import CompoundGeometry, Geometry
from sectionproperties.pre.pre import Material


@pytest.fixture
def big_square() -> Geometry:
    """Generates a 300 x 250 rectangular geometry object.

    Returns:
        Geometry
    """
    return primitive_sections.rectangular_section(d=300, b=250)


@pytest.fixture
def small_square() -> Geometry:
    """Generates a 100 x 75 rectangular geometry object.

    Returns:
        Geometry
    """
    return primitive_sections.rectangular_section(d=100, b=75)


@pytest.fixture
def unit_square() -> Geometry:
    """Generates a unit square geometry object.

    Returns:
        Geometry
    """
    return Geometry(Polygon([(0, 0), (1, 0), (1, 1), (0, 1)]))


@pytest.fixture
def unit_square_compound() -> CompoundGeometry:
    """Generates a unit square geometry object.

    Returns:
        Geometry
    """
    left = Geometry(Polygon([(0, 0), (0.5, 0), (0.5, 1), (0, 1)]))
    right = Geometry(Polygon([(0.5, 0), (1, 0), (1, 1), (0.5, 1)]))

    return left + right


@pytest.fixture
def small_hole(small_square: Geometry) -> Geometry:
    """Generates a 100 x 75 rectangular geometry object.

    Args:
        small_square: Small square fixture

    Returns:
        Geometry
    """
    small_sq = small_square

    return primitive_sections.rectangular_section(d=40, b=30).align_center(
        align_to=small_sq,
    )


@pytest.fixture
def small_square_with_hole(small_square: Geometry, small_hole: Geometry) -> Geometry:
    """Generates a 100 x 75 rectangular geometry object with 40 x 30 hole.

    Args:
        small_square: Small square fixture
        small_hole: Small hole fixture

    Returns:
        Geometry
    """
    small_sq = small_square
    small_hl = small_hole

    return small_sq - small_hl


@pytest.fixture
def i_section_geom() -> Geometry:
    """Generates a 200 deep i-section geometry object.

    Returns:
        Geometry
    """
    return steel_sections.i_section(d=200, b=100, t_f=20, t_w=10, r=12, n_r=12)


@pytest.fixture
def composite_geom(
    big_square: Geometry,
    small_square_with_hole: Geometry,
    i_section_geom: Geometry,
) -> Geometry:
    """Generates a composite geometry object.

    Args:
        big_square: Big square fixture
        small_square_with_hole: Small square with hole fixture
        i_section_geom: I-section fixture

    Returns:
        Geometry
    """
    big_sq = big_square
    small_sq_w_hole = small_square_with_hole
    i_sec = i_section_geom

    composite = (
        big_sq
        + small_sq_w_hole.align_to(other=big_sq, on="top", inner=True).align_to(
            other=big_sq,
            on="top",
        )
        + i_sec.align_to(other=big_sq, on="bottom", inner=True).align_to(
            other=big_sq,
            on="right",
        )
    )

    return composite


@pytest.fixture
def nested_geometry(small_square: Geometry, small_hole: Geometry) -> Geometry:
    """Generates a nested geometry object.

    Args:
        small_square: Small square fixture
        small_hole: Small hole fixture

    Returns:
        Geometry
    """
    small_sq = small_square
    small_hl = small_hole

    return (small_sq - small_hl) + small_hl


@pytest.fixture
def steel_material() -> Material:
    """Generates a steel material.

    Returns:
        Material
    """
    return Material(
        name="steel",
        elastic_modulus=200e3,
        poissons_ratio=0.3,
        density=7.85e-6,
        yield_strength=400,
        color="grey",
    )


def test_material_persistence(
    big_square: Geometry,
    small_square: Geometry,
    steel_material: Material,
):
    """Tests material persistence.

    Test ensures that the material attribute gets transformed through all of the
    Geometry transformation methods, each which returns a new Geometry object. The
    material assignment should persist through all of the transformations.
    """
    big_sq = big_square
    small_sq = small_square
    steel = steel_material

    big_sq.material = steel
    new_geom = (
        big_sq.align_to(other=small_sq, on="left", inner=False)
        .align_center()
        .rotate_section(angle=23)
        .mirror_section(axis="y")
        .offset_perimeter(amount=1)
    )
    assert new_geom.material == steel


def test_for_incidental_holes(composite_geom: Geometry, nested_geometry: Geometry):
    """Tests for incidental hole creation.

    One hole in the geometry was explicitly created through subtraction. Another hole in
    the geometry was created accidentally by sticking a I Section up against a
    rectangle. There should be two holes created after .compile_geometry()
    """
    composite = composite_geom
    nested_geom = nested_geometry

    assert len(composite.holes) == 2
    assert len(nested_geom.holes) == 0


def test__sub__(steel_material: Material, big_square: Geometry, small_hole: Geometry):
    """Tests the geometry subtraction method."""
    steel = steel_material
    big_sq = big_square
    small_hl = small_hole

    small_hl.material = steel
    top_left = (
        small_hl.align_to(other=big_sq, on="left")
        .align_to(other=big_sq, on="top")
        .shift_section(x_offset=20, y_offset=-20)
    )
    top_right = top_left.shift_section(x_offset=200)

    compound = big_sq - top_left
    compound = compound + top_left
    compound = compound - top_right
    compound = compound + top_right
    compound = compound - small_hl

    assert len(compound.control_points) == 3
    assert len(compound.holes) == 1


def test_geometry_from_points():
    """Tests the Geometry.from_points() method.

    Geometry.from_points() tests a shape with exactly one exterior and an arbitrary
    number of interiors being built from the legacy points, facets, holes,
    control_points interface of sectionproperties.
    """
    exterior = [(-6, 10), (6, 10), (6, -10), (-6, -10)]
    interior1 = [(-4, 8), (4, 8), (4, 4), (-4, 4)]
    interior2 = [(-4, -8), (4, -8), (4, -4), (-4, -4)]
    points = exterior + interior1 + interior2
    facets = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (8, 9),
        (9, 10),
        (10, 11),
        (11, 7),
    ]
    control_points = [(0.0, 0.0)]
    holes = [(0, 6), (0, -6)]
    material = Material(
        name="mat1",
        elastic_modulus=2,
        poissons_ratio=0.3,
        density=1e-6,
        yield_strength=5,
        color="grey",
    )
    new_geom = sp_geom.Geometry.from_points(
        points=points,
        facets=facets,
        control_points=control_points,
        holes=holes,
        material=material,
    )
    poly = "POLYGON ((6 10, 6 -10, -6 -10, -6 10, 6 10), (-4 4, 4 4, 4 8, -4 8, -4 4), "
    poly += "(4 -8, 4 -4, -4 -4, -4 -8, 4 -8))"
    wkt_test_geom = wkt.loads(data=poly)
    assert (new_geom.geom - wkt_test_geom) == Polygon()
    assert (new_geom.material) == material


def test_compound_geometry_from_points():
    """Tests the CompoundGeometry.from_points() method.

    CompoundGeometry.from_points() tests a shape with an arbitrary number of exteriors
    and an arbitrary number of interiors being built from the legacy points, facets
     holes, control_points interface of sectionproperties.
    """
    a = 1
    b = 2
    t = 0.1

    # build the lists of points, facets, holes and control points
    points = [
        (-t / 2, -2 * a),
        (t / 2, -2 * a),
        (t / 2, -t / 2),
        (a, -t / 2),
        (a, t / 2),
        (-t / 2, t / 2),
        (-b / 2, -2 * a),
        (b / 2, -2 * a),
        (b / 2, -2 * a - t),
        (-b / 2, -2 * a - t),
    ]
    facets = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 0),
        (6, 7),
        (7, 8),
        (8, 9),
        (9, 6),
    ]
    control_points = [(0, 0), (0, -2 * a - t / 2)]
    mat1 = Material(
        name="mat1",
        elastic_modulus=2,
        poissons_ratio=0.3,
        density=1e-6,
        yield_strength=5,
        color="grey",
    )
    mat2 = Material(
        name="mat2",
        elastic_modulus=5,
        poissons_ratio=0.2,
        density=2e-6,
        yield_strength=10,
        color="blue",
    )
    materials = [mat1, mat2]
    new_geom = sp_geom.CompoundGeometry.from_points(
        points=points,
        facets=facets,
        control_points=control_points,
        materials=materials,
    )
    poly = "MULTIPOLYGON (((-0.05 -2, 0.05 -2, 0.05 -0.05, 1 -0.05, 1 0.05, -0.05 0.05,"
    poly += " -0.05 -2)), ((-1 -2, 1 -2, 1 -2.1, -1 -2.1, -1 -2)))"
    wkt_test_geom = wkt.loads(data=poly)
    assert (new_geom.geom - wkt_test_geom) == Polygon()

    # test materials
    for idx, geom in enumerate(new_geom.geoms):
        assert geom.material == materials[idx]


def test_multi_nested_compound_geometry_from_points():
    """Testing a multi-nested section.

    This section contains three nested materials in concentric square rings with a hole
    going through the center of the whole section. This test confirms that the section
    can be successfully built using .from_points, that the control_points and hole nodes
    persist in the right locations, and that the plastic section calculation raises a
    warning because the nested regions overlap.
    """
    points = [
        (-50.0, 50.0),
        (50.0, 50.0),
        (50.0, -50.0),
        (-50.0, -50.0),
        (37.5, -37.5),
        (37.5, 37.5),
        (-37.5, 37.5),
        (-37.5, -37.5),
        (25.0, -25.0),
        (25.0, 25.0),
        (-25.0, 25.0),
        (-25.0, -25.0),
        (12.5, -12.5),
        (12.5, 12.5),
        (-12.5, 12.5),
        (-12.5, -12.5),
    ]
    facets = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (8, 9),
        (9, 10),
        (10, 11),
        (11, 8),
        (12, 13),
        (13, 14),
        (14, 15),
        (15, 12),
    ]
    control_points = [(-43.75, 0.0), (-31.25, 0.0), (-18.75, 0.0)]
    holes = [(0.0, 0.0)]
    mat1 = Material(
        name="mat1",
        elastic_modulus=2,
        poissons_ratio=0.3,
        density=1e-6,
        yield_strength=5,
        color="grey",
    )
    mat2 = Material(
        name="mat2",
        elastic_modulus=5,
        poissons_ratio=0.2,
        density=2e-6,
        yield_strength=10,
        color="blue",
    )
    mat3 = Material(
        name="mat3",
        elastic_modulus=1,
        poissons_ratio=0.25,
        density=1.5e-6,
        yield_strength=3,
        color="green",
    )
    materials = [mat1, mat2, mat3]
    nested_compound = sp_geom.CompoundGeometry.from_points(
        points=points,
        facets=facets,
        control_points=control_points,
        holes=holes,
        materials=materials,
    )
    poly = "MULTIPOLYGON (((50 50, 50 -50, -50 -50, -50 50, 50 50), (12.5 12.5, -12.5 "
    poly += "12.5, -12.5 -12.5, 12.5 -12.5, 12.5 12.5)), ((-37.5 -37.5, -37.5 37.5, "
    poly += "37.5 37.5, 37.5 -37.5, -37.5 -37.5), (12.5 12.5, -12.5 12.5, -12.5 -12.5, "
    poly += "12.5 -12.5, 12.5 12.5)), ((-25 -25, -25 25, 25 25, 25 -25, -25 -25), "
    poly += "(12.5 12.5, -12.5 12.5, -12.5 -12.5, 12.5 -12.5, 12.5 12.5)))"
    wkt_test_geom = wkt.loads(data=poly)
    assert (nested_compound.geom - wkt_test_geom) == Polygon()

    assert nested_compound.control_points == [
        (-43.75, 0.0),
        (-31.25, 0.0),
        (-18.75, 0.0),
    ]
    assert nested_compound.holes == [(0, 0)]

    # test materials
    for idx, geom in enumerate(nested_compound.geoms):
        assert geom.material == materials[idx]

    # Section contains overlapping geometries which will result in potentially incorrect
    # plastic properties calculation (depends on user intent and geometry).
    # Test to ensure a warning is raised about this to notify the user.
    nested_compound.create_mesh([25, 30, 35])
    nested_compound_sec = Section(nested_compound)
    nested_compound_sec.calculate_geometric_properties()
    with pytest.warns(UserWarning, match="overlapping regions"):
        nested_compound_sec.calculate_plastic_properties()


def test_geometry_from_dxf():
    """Tests loading geometry from a .dxf file."""
    section_holes_dxf = Path(__file__).parent.absolute() / "section_holes.dxf"
    # print(section_holes_dxf)
    poly = "POLYGON ((-0.338658834889 -0.395177702895, -0.338658834889 29.092318216393,"
    poly += " 31.962257588776 29.092318216393, 31.962257588776 -0.395177702895, "
    poly += "-0.338658834889 -0.395177702895), (16.684315862478 2.382629883704, "
    poly += "29.683030851053 2.382629883704, 29.683030851053 24.355800152063, "
    poly += "16.684315862478 24.355800152063, 16.684315862478 2.382629883704), "
    poly += "(1.548825807288 3.344178663681, 14.547540795863 3.344178663681, "
    poly += "14.547540795863 27.382898163101, 1.548825807288 27.382898163101, "
    poly += "1.548825807288 3.344178663681))"
    assert sp_geom.Geometry.from_dxf(section_holes_dxf).geom.wkt == poly


def _write_dxf(path: Path, regions: list[list[tuple[float, float]]]) -> Path:
    """Write a DXF file with one closed polyline per region.

    :param path: where to write the file
    :param regions: the vertices of each region, in order

    :return: the path written
    """
    lines = [
        "0",
        "SECTION",
        "2",
        "HEADER",
        "9",
        "$ACADVER",
        "1",
        "AC1015",
        "0",
        "ENDSEC",
        "0",
        "SECTION",
        "2",
        "ENTITIES",
    ]
    for vertices in regions:
        lines += [
            "0",
            "LWPOLYLINE",
            "100",
            "AcDbEntity",
            "8",
            "0",
            "100",
            "AcDbPolyline",
            "90",
            str(len(vertices)),
            "70",
            "1",
        ]
        for x, y in vertices:
            lines += ["10", repr(float(x)), "20", repr(float(y))]
    lines += ["0", "ENDSEC", "0", "EOF", ""]
    path.write_text("\n".join(lines))
    return path


_SQUARE = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]
_HOLE = [(2.0, 2.0), (4.0, 2.0), (4.0, 4.0), (2.0, 4.0)]
_SECOND_SQUARE = [(20.0, 0.0), (30.0, 0.0), (30.0, 10.0), (20.0, 10.0)]


@pytest.mark.parametrize(
    "load_dxf",
    [sp_geom.Geometry.from_dxf, sp_geom.CompoundGeometry.from_dxf],
)
def test_geometry_from_dxf_multiple_regions(tmp_path, load_dxf):
    """Both entry points load a multi-region DXF as one CompoundGeometry."""
    dxf = _write_dxf(tmp_path / "two_regions.dxf", [_SQUARE, _HOLE, _SECOND_SQUARE])

    geometry = load_dxf(dxf)

    assert isinstance(geometry, sp_geom.CompoundGeometry)
    assert len(geometry.geoms) == 2
    assert [geom.calculate_area() for geom in geometry.geoms] == [96.0, 100.0]
    # the hole stays where it was drawn, in the region that contains it
    assert geometry.geoms[0].holes == [(3.0, 3.0)]
    assert geometry.geoms[1].holes == []


@pytest.mark.parametrize(
    "load_dxf",
    [sp_geom.Geometry.from_dxf, sp_geom.CompoundGeometry.from_dxf],
)
def test_geometry_from_dxf_single_region_returns_geometry(tmp_path, load_dxf):
    """A single-region DXF still returns a Geometry, so a material applies."""
    dxf = _write_dxf(tmp_path / "one_region.dxf", [_SQUARE, _HOLE])

    geometry = load_dxf(dxf)

    assert isinstance(geometry, sp_geom.Geometry)
    assert not isinstance(geometry, sp_geom.CompoundGeometry)
    assert geometry.calculate_area() == 96.0

    # a material set on the result has to reach the analysis
    geometry.material = Material(
        name="test",
        elastic_modulus=2,
        poissons_ratio=0.3,
        yield_strength=1,
        density=1e-6,
        color="grey",
    )
    geometry.create_mesh([1.0])
    section = Section(geometry)
    section.calculate_geometric_properties()
    assert section.get_ea() == pytest.approx(96.0 * 2)


_IBEAM = [
    (0.0, 0.0),
    (200.0, 0.0),
    (200.0, 20.0),
    (105.0, 20.0),
    (105.0, 280.0),
    (200.0, 280.0),
    (200.0, 300.0),
    (0.0, 300.0),
    (0.0, 280.0),
    (95.0, 280.0),
    (95.0, 20.0),
    (0.0, 20.0),
]


def _end_block(x_min: float) -> list[tuple[float, float]]:
    """A 40 x 20 block sitting on the end of the bottom flange."""
    return [
        (x_min, 0.0),
        (x_min + 40.0, 0.0),
        (x_min + 40.0, 20.0),
        (x_min, 20.0),
    ]


@pytest.mark.parametrize(
    "load_dxf",
    [sp_geom.Geometry.from_dxf, sp_geom.CompoundGeometry.from_dxf],
)
@pytest.mark.parametrize(
    "x_min",
    [199.0, 200.0, 201.0],
    ids=["overlapping", "touching", "separate"],
)
def test_geometry_from_dxf_retaining_wall_sections(tmp_path, load_dxf, x_min):
    """A beam with a block at each flange end loads as three regions.

    The blocks either overlap the beam by 1 mm, touch it, or sit 1 mm away.
    """
    top_block = [(x, y + 280.0) for x, y in _end_block(x_min)]
    dxf = _write_dxf(
        tmp_path / "retaining_wall.dxf",
        [_IBEAM, _end_block(x_min), top_block],
    )

    geometry = load_dxf(dxf)

    assert isinstance(geometry, sp_geom.CompoundGeometry)
    assert len(geometry.geoms) == 3
    assert [geom.calculate_area() for geom in geometry.geoms] == [10600.0, 800.0, 800.0]
    assert all(geom.holes == [] for geom in geometry.geoms)


@pytest.mark.parametrize(
    "load_dxf",
    [sp_geom.Geometry.from_dxf, sp_geom.CompoundGeometry.from_dxf],
)
def test_geometry_from_dxf_touching_regions(tmp_path, load_dxf):
    """Two regions that share an edge stay two regions."""
    right = [(10.0, 0.0), (20.0, 0.0), (20.0, 10.0), (10.0, 10.0)]
    dxf = _write_dxf(tmp_path / "touching.dxf", [_SQUARE, right])

    geometry = load_dxf(dxf)

    assert isinstance(geometry, sp_geom.CompoundGeometry)
    assert len(geometry.geoms) == 2
    assert sum(geom.calculate_area() for geom in geometry.geoms) == pytest.approx(200.0)


@pytest.mark.skipif(sys.version_info >= (3, 14), reason="Rhino not support for 3.14")
def test_geometry_from_3dm_file_simple():
    """Tests loading geometry from a simple .3dm file."""
    section = Path(__file__).parent.absolute() / "3in x 2in.3dm"
    exp = Polygon([(0, 0), (0, 3), (2, 3), (2, 0), (0, 0)])
    test = sp_geom.Geometry.from_3dm(filepath=section)
    assert (test.geom - exp).is_empty


@pytest.mark.skipif(sys.version_info >= (3, 14), reason="Rhino not support for 3.14")
def test_geometry_from_3dm_file_complex():
    """Tests loading geometry from a complex .3dm file."""
    section_3dm = Path(__file__).parent.absolute() / "complex_shape.3dm"
    section_wkt = Path(__file__).parent.absolute() / "complex_shape.txt"
    with open(section_wkt) as file:
        wkt_str = file.readlines()
    exp = wkt.loads(wkt_str[0])
    test = sp_geom.Geometry.from_3dm(filepath=section_3dm)
    assert (test.geom - exp).is_empty


@pytest.mark.skipif(sys.version_info >= (3, 14), reason="Rhino not support for 3.14")
def test_geometry_from_3dm_file_compound():
    """Tests loading compound geometry from a .3dm file."""
    section_3dm = Path(__file__).parent.absolute() / "compound_shape.3dm"
    section_wkt = Path(__file__).parent.absolute() / "compound_shape.txt"
    with open(section_wkt) as file:
        wkt_str = file.readlines()
    exp = [wkt.loads(wkt_str[0]), wkt.loads(wkt_str[1])]
    test = sp_geom.CompoundGeometry.from_3dm(filepath=section_3dm)
    assert (MultiPolygon([ii.geom for ii in test.geoms]) - MultiPolygon(exp)).is_empty


@pytest.mark.skipif(sys.version_info >= (3, 14), reason="Rhino not support for 3.14")
def test_geometry_from_3dm_encode():
    """Tests loading compound geometry from a .json file."""
    section_3dm = Path(__file__).parent.absolute() / "rhino_data.json"
    with open(section_3dm) as file:
        brep_encoded = json.load(file)
    exp = Polygon([(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)])
    test = sp_geom.Geometry.from_rhino_encoding(r3dm_brep=brep_encoded)
    assert (test.geom - exp).is_empty


def test_shift_points():
    """Tests the shift_points() method."""
    assymetrical_chan = nastran_sections.nastran_chan(
        dim_1=75,
        dim_2=200,
        dim_3=8,
        dim_4=16,
    ).shift_points(point_idxs=1, dy=-10)
    assert (
        assymetrical_chan.geom.wkt
        == "POLYGON ((0 200, 75 200, 75 184, 8 184, 8 16, 75 16, 75 -10, 0 0, 0 200))"
    )


def test_mirror_section():
    """Tests the mirror_section() method."""
    assymetrical_chan = nastran_sections.nastran_chan(
        dim_1=75,
        dim_2=200,
        dim_3=8,
        dim_4=16,
    ).shift_points(point_idxs=1, dy=-10)
    assert (
        assymetrical_chan.mirror_section(axis="x").geom.wkt
        == "POLYGON ((0 -10, 75 -10, 75 6, 8 6, 8 174, 75 174, 75 200, 0 190, 0 -10))"
    )
    assert (
        assymetrical_chan.mirror_section(axis="y").geom.wkt
        == "POLYGON ((75 200, 0 200, 0 184, 67 184, 67 16, 0 16, 0 -10, 75 0, 75 200))"
    )
    p = "POLYGON ((100 200, 25 200, 25 184, 92 184, 92 16, 25 16, 25 -10, 100 0, "
    p += "100 200))"

    assert (
        assymetrical_chan.mirror_section(axis="y", mirror_point=(50, 50)).geom.wkt == p
    )
    p = "POLYGON ((0 -100, 75 -100, 75 -84, 8 -84, 8 84, 75 84, 75 110, 0 100, 0 -100))"
    assert (
        assymetrical_chan.mirror_section(axis="x", mirror_point=(50, 50)).geom.wkt == p
    )


def test_filter_non_polygons():
    """Tests the filter_non_polygons() method."""
    point1 = (0, 0)
    point2 = (1, 1)
    point3 = (1, 0)
    line = LineString([point1, point2])
    poly = Polygon([point1, point2, point3])
    multi_poly = MultiPolygon([poly, poly])
    collection = GeometryCollection([poly, Point(point1), line])
    assert sp_geom.filter_non_polygons(input_geom=poly) == poly
    assert sp_geom.filter_non_polygons(input_geom=multi_poly) == multi_poly
    assert sp_geom.filter_non_polygons(input_geom=Point(point1)) == Polygon()
    assert sp_geom.filter_non_polygons(input_geom=line) == Polygon()
    assert sp_geom.filter_non_polygons(input_geom=collection) == poly


def test_round_polygon_vertices():
    """Tests the round_polygon_vertices() method."""
    big_box = box(0, 0, 200, 200)
    bottom_box = box(10.00001, 10.000001, 50.100, 50.2)
    upper_box = box(120.000011, 120.000032, 169.999987, 170.0001)
    test_shape = big_box - bottom_box - upper_box
    poly = "POLYGON ((0 200, 200 200, 200 0, 0 0, 0 200), (10 50, 10 10, 50 10, 50 50, "
    poly += "10 50), (170 170, 120 170, 120 120, 170 120, 170 170))"
    assert test_shape.wkt != poly
    test_shape_rounded = sp_geom.round_polygon_vertices(poly=test_shape, tol=0)
    assert test_shape_rounded.wkt == poly


def test_check_geometry_overlaps():
    """Tests the geometry overlap checker."""
    big_sq = primitive_sections.rectangular_section(d=300, b=250)
    small_sq = primitive_sections.rectangular_section(d=100, b=75)
    small_hole = primitive_sections.rectangular_section(d=40, b=30).align_center(
        align_to=small_sq,
    )

    rect = primitive_sections.rectangular_section(d=50, b=50)
    circ = primitive_sections.circular_section(d=50, n=32).shift_section(
        x_offset=125,
        y_offset=25,
    )

    assert sp_geom.check_geometry_overlaps(lop=[small_sq.geom, small_hole.geom])
    assert sp_geom.check_geometry_overlaps(lop=[small_sq.geom, small_sq.geom])
    assert not sp_geom.check_geometry_overlaps(
        lop=[big_sq.geom, small_sq.shift_section(x_offset=270).geom],
    )
    assert sp_geom.check_geometry_overlaps(
        lop=[big_sq.geom, small_sq.shift_section(x_offset=200, y_offset=150).geom],
    )

    assert not sp_geom.check_geometry_overlaps(lop=[rect.geom, circ.geom])


def test_check_geometry_disjoint():
    """Tests the geometry disjoint checker."""
    rect = primitive_sections.rectangular_section(d=50, b=50)
    circ = primitive_sections.circular_section(d=50, n=32).shift_section(
        x_offset=125,
        y_offset=25,
    )

    rect2 = primitive_sections.rectangular_section(d=50, b=50).shift_section(
        x_offset=50,
    )
    assert not sp_geom.check_geometry_disjoint(lop=[rect.geom, rect2.geom])

    rect3 = primitive_sections.rectangular_section(d=25, b=25).shift_section(
        y_offset=50,
    )
    assert not sp_geom.check_geometry_disjoint(lop=[rect.geom, rect2.geom, rect3.geom])

    assert sp_geom.check_geometry_disjoint(lop=[rect.geom, circ.geom])

    rect2 = primitive_sections.rectangular_section(d=50, b=50).shift_section(
        x_offset=50,
    )
    assert not sp_geom.check_geometry_disjoint(lop=[rect.geom, rect2.geom])


def test_warping_disjoint_warning():
    """Tests that the warning occurs when analysing (warping) a disjoint geometry."""
    rect = primitive_sections.rectangular_section(d=50, b=50)
    circ = primitive_sections.circular_section(d=50, n=32).shift_section(
        x_offset=125,
        y_offset=25,
    )
    geom = (rect + circ).create_mesh(mesh_sizes=[0])

    sec = Section(geometry=geom)
    sec.calculate_geometric_properties()
    with pytest.warns(UserWarning, match="disjoint regions"):
        sec.calculate_warping_properties()


def test_align_center():
    """Tests the align_center() method."""
    rect = primitive_sections.rectangular_section(d=200, b=70)
    circ = primitive_sections.circular_section(d=200, n=30)
    rect = rect.rotate_section(angle=-45, rot_point=(0, 0))
    rect_point = rect.points[1]
    circ = circ.align_center(align_to=rect_point)
    circ_x, circ_y = circ.calculate_centroid()
    assert pytest.approx(circ_x) == 49.497474683057995
    assert pytest.approx(circ_y) == -49.49747468305799

    circ = circ.align_center()
    circ_x, circ_y = circ.calculate_centroid()
    assert pytest.approx(circ_x) == 0
    assert pytest.approx(circ_y) == 0

    circ = circ.align_center(align_to=rect)
    circ_x, circ_y = circ.calculate_centroid()
    assert pytest.approx(circ_x) == 95.45941546018399
    assert pytest.approx(circ_y) == 45.961940777125974


def test_geom_obj_value_error():
    """Tests the ValueErrors when creating a Geometry object."""
    # create some points lists
    pts = [(0, 0), (1, 0), (1, 1), (0, 1)]
    pts_2 = [(0, 1), (1, 1), (1, 2), (0, 2)]
    multi_poly = MultiPolygon([Polygon(pts), Polygon(pts_2)])

    with pytest.raises(ValueError, match="Use CompoundGeometry"):
        Geometry(geom=multi_poly)

    with pytest.raises(ValueError, match="Argument is not a valid shapely"):
        Geometry(geom=pts)


def test_repr_svg(unit_square, unit_square_compound, capfd: pytest.CaptureFixture[str]):
    """Tests the rep_svg() method."""
    geom = unit_square
    geom._repr_svg_()

    out, _ = capfd.readouterr()
    assert "sectionproperties.pre.geometry.Geometry" in out
    assert "Material: default" in out

    geom = unit_square_compound
    geom._repr_svg_()

    out, _ = capfd.readouterr()
    assert "sectionproperties.pre.geometry.CompoundGeometry" in out
    assert "Materials incl.: ['default']" in out


def test_assign_control_point(unit_square):
    """Tests the assign_control_point() method."""
    geom = unit_square
    geom = geom.assign_control_point((0.25, 0.25))

    assert geom.control_points == [(0.25, 0.25)]


def test_from_points_value_error():
    """Tests the from_points() ValueError."""
    pts = [(0, 0), (1, 0), (1, 1), (0, 1)]
    fcts = [(0, 1), (1, 2), (2, 3), (3, 0)]
    ctrl_pts = [(0.24, 0.24), (0.56, 0.76)]

    with pytest.raises(ValueError, match="Control points for Geometry instances "):
        Geometry.from_points(pts, fcts, ctrl_pts)


def test_create_mesh_value_error(unit_square):
    """Tests the create_mesh() ValueError."""
    geom = unit_square

    with pytest.raises(ValueError, match="for a Geometry must be either"):
        geom.create_mesh([1, 2])


def test_align_to_point(unit_square):
    """Tests the align_to() method with a point."""
    geom = unit_square
    geom = geom.align_to(other=(5, 0), on="right")

    assert geom.points == [(5, 0), (6, 0), (6, 1), (5, 1)]


def test_align_centre_value_error(unit_square):
    """Tests the align_centre() ValueError."""
    geom = unit_square

    with pytest.raises(ValueError, match="align_to must be either a Geometry object"):
        geom.align_center(align_to=[1])


def test_rotate_control_point():
    """Tests the align_centre() ValueError."""
    geom = Geometry(
        Polygon([(0, 0), (1, 0), (1, 1), (0, 1)]),
        control_points=(0.25, 0.25),
    )
    geom = geom.rotate_section(angle=180, rot_point=(0, 0))

    check.almost_equal(geom.control_points[0][0], -0.25)
    check.almost_equal(geom.control_points[0][1], -0.25)

    geom = Geometry(
        Polygon([(0, 0), (1, 0), (1, 1), (0, 1)]),
        control_points=(0.25, 0.25),
    )
    geom = geom.rotate_section(angle=180, rot_point="center")

    check.almost_equal(geom.control_points[0][0], 0.75)
    check.almost_equal(geom.control_points[0][1], 0.75)


@pytest.mark.parametrize(
    ("origin", "x", "y"), [("center", 5, 2.5), ("centroid", 3, 1.5)]
)
def test_transform_assigned_control_point(origin, x, y):
    """The triangle's bounding box center and centroid are distinct."""
    geom = Geometry(Polygon([(0, 0), (6, 0), (0, 3)]), control_points=(1, 0.5))

    assert geom.rotate_section(180, origin).control_points[0] == pytest.approx((x, y))
    assert geom.mirror_section("x", origin).control_points[0] == pytest.approx((1, y))
    assert geom.mirror_section("y", origin).control_points[0] == pytest.approx((x, 0.5))


def test_split_section(unit_square):
    """Tests the split_section() method."""
    point_i = (0.5, 0.5)
    point_j = (1, 0.5)
    vector = (0.5, 1)

    top_geoms, bot_geoms = unit_square.split_section(point_i, point_j)

    assert top_geoms[0].geom.equals(Polygon([(0, 0.5), (1, 0.5), (1, 1), (0, 1)]))
    assert bot_geoms[0].geom.equals(Polygon([(0, 0), (1, 0), (1, 0.5), (0, 0.5)]))

    top_geoms, bot_geoms = unit_square.split_section(point_i, vector)

    assert top_geoms[0].geom.equals(Polygon([(0.5, 0), (1, 0), (1, 1), (0.5, 1)]))
    assert bot_geoms[0].geom.equals(Polygon([(0, 0), (0.5, 0), (0.5, 1), (0, 1)]))

    with pytest.raises(ValueError, match="Either a second point"):
        unit_square.split_section(point_i)


@pytest.mark.skipif(platform.system() != "Linux", reason="Only test plotting on Linux")
def test_plot_geometry(small_square_with_hole):
    """Tests plot geometry executes without errors."""
    geom = small_square_with_hole
    geom.plot_geometry(render=False)
    assert True


def test_recovery_points(unit_square):
    """Tests the recovery points."""
    geom = unit_square
    nastran = nastran_sections.nastran_bar(1, 1)

    assert len(geom.recovery_points) == 0
    assert nastran.recovery_points == [
        (0.5, 0.5),
        (0.5, -0.5),
        (-0.5, -0.5),
        (-0.5, 0.5),
    ]


def test_union(unit_square):
    """Tests the union operator."""
    geom_1 = unit_square
    geom_2 = unit_square.shift_section(0.5, 0.5)
    geom = geom_1 | geom_2

    assert geom.geom.equals(
        Polygon(
            [
                (0, 0),
                (1, 0),
                (1, 0.5),
                (1.5, 0.5),
                (1.5, 1.5),
                (0.5, 1.5),
                (0.5, 1),
                (0, 1),
            ],
        ),
    )


def test_xor(unit_square):
    """Tests the xor operator."""
    geom_1 = unit_square
    geom_2 = unit_square.shift_section(0.5, 0.5)
    geom = geom_1 ^ geom_2

    # check area is as expected
    geom.create_mesh(0)
    sec = Section(geom)
    sec.calculate_geometric_properties()
    check.almost_equal(sec.get_area(), 1.5)


def test_compound_from_points_errors():
    """Tests the error raised by CompoundGeometry.from_points()."""
    pts = [(0, 0), (0.5, 0), (0.5, 1), (0, 1), (0.5, 0), (1, 0), (1, 1), (0.5, 1)]
    fcts = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4)]
    mat1 = Material("a", 1, 0, 2, 1, "k")
    mat2 = Material("b", 2, 0.3, 5, 2, "r")

    with pytest.raises(ValueError, match="Materials cannot be assigned"):
        CompoundGeometry.from_points(
            points=pts,
            facets=fcts,
            control_points=None,
            materials=[mat1, mat2],
        )

    with pytest.raises(ValueError, match="the number of materials in the list"):
        CompoundGeometry.from_points(
            points=pts,
            facets=fcts,
            control_points=[(0.25, 0.25), (0.75, 0.75)],
            materials=[mat1],
        )

    with pytest.raises(ValueError, match="The number of exterior regions"):
        CompoundGeometry.from_points(
            points=pts,
            facets=fcts,
            control_points=[(0.25, 0.25)],
        )


def test_compound_mesh_as_float(unit_square_compound):
    """Tests mesh size given as a float."""
    geom1 = unit_square_compound
    geom2 = unit_square_compound
    geom1.create_mesh(0.1)
    geom2.create_mesh([0.1, 0.1])

    assert len(geom1.mesh["vertices"]) == len(geom2.mesh["vertices"])


def test_compound_rotate(unit_square_compound):
    """Tests the rotate_section method for CompoundGeometry."""
    geom = unit_square_compound
    geom_rot = geom.rotate_section(180)

    assert geom.geoms[0].geom.equals(geom_rot.geoms[1].geom)

    geom = unit_square_compound
    geom_rot = geom.rotate_section(180, (0, 0))

    assert geom_rot.geoms[0].geom.equals(
        Polygon([(0, 0), (-0.5, 0), (-0.5, -1), (0, -1)]),
    )


def test_mirror_list_origin():
    """Preserve list origins for reflections."""
    geom = Geometry(box(0, 0, 4, 1))
    assert geom.mirror_section("y", [0, 0]).geom.equals(box(-4, 0, 0, 1))


def test_compound_mirror(unit_square_compound):
    """Tests the mirror method for CompoundGeometry."""
    geom = unit_square_compound
    geom_mir = geom.mirror_section("y", (0, 0))

    assert geom_mir.geoms[0].geom.equals(
        Polygon([(0, 0), (-0.5, 0), (-0.5, 1), (0, 1)]),
    )


@pytest.mark.parametrize(
    ("origin", "point"), [("center", (2, 1.5)), ("centroid", (1.5, 1))]
)
def test_compound_transform_origin(origin, point):
    """Both regions of the L section must move about the same point."""
    plate = Geometry(box(0, 0, 4, 1), control_points=(3, 0.25))
    section = plate + Geometry(box(0, 1, 1, 3))

    for actual, expected in [
        (section.rotate_section(180, origin), section.rotate_section(180, point)),
        (section.mirror_section("x", origin), section.mirror_section("x", point)),
        (section.mirror_section("y", origin), section.mirror_section("y", point)),
    ]:
        for region, target in zip(actual.geoms, expected.geoms, strict=True):
            assert region.geom.equals(target.geom)
        assert actual.geoms[0].control_points == expected.geoms[0].control_points


def test_compound_align_center(unit_square_compound):
    """Tests the align_center method for CompoundGeometry."""
    pts = [(1, 1), (2, 1), (2, 2), (1, 2)]
    geom_orig = Geometry(Polygon(pts))
    geom = unit_square_compound
    geom_shift = geom.align_center(geom_orig)

    assert geom_shift.geoms[0].geom.equals(
        Polygon([(1, 1), (1.5, 1), (1.5, 2), (1, 2)]),
    )

    geom = unit_square_compound
    geom_shift = geom.align_center((1.5, 1.5))
    assert geom_shift.geoms[0].geom.equals(
        Polygon([(1, 1), (1.5, 1), (1.5, 2), (1, 2)]),
    )

    with pytest.raises(ValueError, match="align_to must be either a Geometry object"):
        geom_shift = geom.align_center(1.5)


@pytest.mark.parametrize(
    ("width", "height", "area"),
    [(10, 10, 1700), (20, 22.5, 2050)],
)
def test_compound_insert(width, height, area):
    """Check the material locations even when the bar and gap have equal areas."""
    frame_mat = Material("frame", 20, 0.2, 1, 1, "b")
    bar_mat = Material("bar", 3, 0.2, 1, 1, "r")
    opening = box(-15, -15, 15, 15)
    frame = Geometry(box(-25, -25, 25, 25) - opening, material=frame_mat)
    bar = Geometry(box(-width / 2, -height / 2, width / 2, height / 2), bar_mat)

    for geom in (frame + bar, bar + frame):
        (seed,) = geom.holes
        assert (opening - bar.geom).contains(Point(seed))
        sec = Section(geom.create_mesh(mesh_sizes=[20]))
        sec.calculate_geometric_properties()
        assert sec.get_area() == pytest.approx(area)
        for region in (frame, bar):
            triangles = [
                Polygon(el.coords[:, :3].T)
                for el in sec.elements
                if el.material == region.material
            ]
            assert sum(p.area for p in triangles) == pytest.approx(region.geom.area)
            assert all(region.geom.covers(p) for p in triangles)


@pytest.mark.parametrize("diameters", [(100, 60), (100, 60, 30)])
def test_compound_nested_tubes(diameters):
    """Each annulus and the innermost bore must be empty in either order."""
    tubes = [steel_sections.circular_hollow_section(d, 5, 32) for d in diameters]
    voids = [Polygon(t.geom.interiors[0]) for t in tubes]
    for i, inner in enumerate(tubes[1:]):
        voids[i] = voids[i] - Polygon(inner.geom.exterior)

    for regions in (tubes, tubes[::-1]):
        geom = CompoundGeometry(regions)
        assert len(geom.holes) == len(voids)
        for void in voids:
            assert sum(void.contains(Point(p)) for p in geom.holes) == 1

        sec = Section(geom.create_mesh(mesh_sizes=[20]))
        sec.calculate_geometric_properties()
        assert sec.get_area() == pytest.approx(sum(t.geom.area for t in tubes))


def test_compound_divided_opening():
    """A divider creates two voids, each with its own solid island."""
    opening = box(1, 1, 9, 9)
    frame = Geometry(box(0, 0, 10, 10) - opening)
    divider = Geometry(box(4, 1, 6, 9))
    left = Geometry(box(2, 4, 3, 6))
    right = Geometry(box(7, 4, 8, 6))
    geom = frame + divider + left + right
    assert len(geom.holes) == 2
    sec = Section(geom.create_mesh(mesh_sizes=[1]))
    sec.calculate_geometric_properties()
    assert sec.get_area() == pytest.approx(36 + 16 + 2 + 2)


@pytest.mark.parametrize("scale", [1.0, 1000.0])
def test_narrow_clearance(scale):
    """Changing length units must preserve the gap around a close-fitting insert."""
    frame = Geometry(
        Polygon(
            box(0, 0, 50 * scale, 50 * scale).exterior,
            [box(10 * scale, 10 * scale, 40 * scale, 40 * scale).exterior],
        )
    )
    lo, hi = 10.001 * scale, 39.999 * scale
    insert = Geometry(box(lo, lo, hi, hi))
    for geom in (frame + insert, insert + frame):
        assert len(geom.holes) == 1
        gap = Polygon(frame.geom.interiors[0]) - insert.geom
        assert gap.contains(Point(geom.holes[0]))
        geom.create_mesh(mesh_sizes=[0], coarse=True)
        sec = Section(geom)
        sec.calculate_geometric_properties()
        assert sec.get_area() == pytest.approx(2499.880004 * scale**2, rel=1e-10)
