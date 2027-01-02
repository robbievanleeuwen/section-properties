"""Tests for cross-section stress calculation."""

from __future__ import annotations

import math

import numpy as np
import pytest

import sectionproperties.pre.library.primitive_sections as primitive_sections
from sectionproperties.analysis.section import Section
from sectionproperties.pre import Material
from sectionproperties.pre.library import channel_section

# define geometry
rect = primitive_sections.rectangular_section(b=50, d=100)
rect.create_mesh(mesh_sizes=0)  # coarse mesh
sec = Section(geometry=rect)


# test stress runtime errors
def test_stress_runtime_errors():
    """Tests for raising RuntimeErrors."""
    # check runtime error with no analysis performed
    with pytest.raises(RuntimeError):
        sec.calculate_stress()

    sec.calculate_geometric_properties()

    # check runtime errors with shear/torsion applied, no warping analysis
    with pytest.raises(RuntimeError):
        sec.calculate_stress(vx=1)

    with pytest.raises(RuntimeError):
        sec.get_stress_at_points(pts=[(10, 10)], vx=1)

    with pytest.raises(RuntimeError):
        sec.calculate_stress(vy=1)

    with pytest.raises(RuntimeError):
        sec.get_stress_at_points(pts=[(10, 10)], vy=1)

    with pytest.raises(RuntimeError):
        sec.calculate_stress(mzz=1)

    with pytest.raises(RuntimeError):
        sec.get_stress_at_points(pts=[(10, 10)], mzz=1)

    # check no runtime errors with no shear/torsion applied
    sec.calculate_stress(n=1)
    sec.calculate_stress(mxx=1)
    sec.calculate_stress(myy=1)
    sec.calculate_stress(m11=1)
    sec.calculate_stress(m22=1)

    sec.calculate_warping_properties()

    # check no runtime errors after warping analysis
    sec.calculate_stress(n=1)
    sec.calculate_stress(mxx=1)
    sec.calculate_stress(myy=1)
    sec.calculate_stress(m11=1)
    sec.calculate_stress(m22=1)
    sec.calculate_stress(vx=1)
    sec.calculate_stress(vy=1)
    sec.calculate_stress(mzz=1)
    sec.get_stress_at_points(pts=[(10, 10)], mzz=1)


def test_rectangle():
    """Tests bending stresses for a rectangle."""
    mxx = 7
    sy = 50.0 * 100.0**2 / 6.0
    sig_max = mxx / sy
    sig_0, sig_1, sig_2 = sec.get_stress_at_points(
        pts=[(25, 50), (25, 75), (25, 100)], mxx=mxx
    )
    assert sig_0 == pytest.approx((0, 0, 0))
    assert sig_1 == pytest.approx((sig_max / 2.0, 0, 0))
    assert sig_2 == pytest.approx((sig_max, 0, 0))


def test_rotated_rectangle():
    """Tests bending stresses for a rotated rectangle."""
    b = 50
    d = 100
    angle = math.atan(100 / 50)
    cx = b / 2 * math.cos(angle) - d / 2 * math.sin(angle)
    cy = b / 2 * math.sin(angle) + d / 2 * math.cos(angle)
    sy = b * d / 6.0 * cy
    mxx = 7
    sig_max = mxx / sy
    rot_rect = (
        primitive_sections.rectangular_section(b=b, d=d)
        .shift_section(x_offset=-b / 2, y_offset=-d / 2)
        .rotate_section(angle=angle, use_radians=True)
    )
    rot_rect.create_mesh(mesh_sizes=0)  # coarse mesh
    rot_sec = Section(geometry=rot_rect)
    rot_sec.calculate_geometric_properties()
    rot_sec.calculate_warping_properties()
    _, sig_1 = rot_sec.get_stress_at_points(pts=[(cx, 0), (cx, cy)], mxx=mxx)
    assert sig_1 == pytest.approx((sig_max, 0, 0))


def composite_section() -> Section:
    """Builds an analysed section of two materials."""
    steel = Material("Steel", 200e3, 0.3, 500, 7.85e-6, "grey")
    timber = Material("Timber", 8e3, 0.35, 20, 6.5e-7, "burlywood")
    bottom = primitive_sections.rectangular_section(d=50, b=100, material=steel)
    top = primitive_sections.rectangular_section(
        d=100, b=100, material=timber
    ).shift_section(y_offset=50)
    geom = bottom + top
    geom.create_mesh(mesh_sizes=[50.0, 50.0])
    section = Section(geometry=geom)
    section.calculate_geometric_properties()
    section.calculate_warping_properties()

    return section


def stress_arrays(post) -> list[dict[str, np.ndarray]]:
    """Returns a copy of every stress array of a stress analysis, per material."""
    return [
        {
            key: value.copy()
            for key, value in group.items()
            if isinstance(value, np.ndarray)
        }
        for group in post.get_stress()
    ]


def test_second_stress_analysis_keeps_the_first():
    """The results of a stress analysis do not change when another one is run."""
    section = composite_section()

    first = section.calculate_stress(n=1e3, mxx=1e6, vy=2e3, mzz=3e6)
    expected = stress_arrays(first)

    second = section.calculate_stress(n=-5e3, myy=4e6, vx=1e3)

    for group, group_expected in zip(stress_arrays(first), expected, strict=True):
        for key, value in group_expected.items():
            assert np.array_equal(group[key], value)

    assert not np.array_equal(stress_arrays(second)[0]["sig_zz"], expected[0]["sig_zz"])


def test_stress_post_shares_elements_with_section():
    """A stress analysis holds its own results and the elements of the section."""
    section = composite_section()
    post = section.calculate_stress(n=1e3)

    for group, section_group in zip(
        post.material_groups, section.material_groups, strict=True
    ):
        assert group is not section_group
        assert group.stress_result is not section_group.stress_result
        assert len(group.elements) == len(section_group.elements)
        assert all(
            el is section_el
            for el, section_el in zip(
                group.elements, section_group.elements, strict=True
            )
        )


@pytest.mark.parametrize("composite", [False, True])
def test_stress_far_from_origin(composite: bool):
    """A section far from the origin has the stresses of the same mesh at the origin."""
    offset = 1e5
    loads = {"n": 1e3, "vx": 2e3, "vy": 3e3, "mxx": 1e6, "myy": 2e6, "mzz": 3e6}

    if composite:
        geom = composite_section().geometry
    else:
        geom = channel_section(d=200, b=75, t_f=12, t_w=6, r=12, n_r=8)
        geom.create_mesh(mesh_sizes=[20.0])

    # the same mesh, translated, so that only the position differs
    far_geom = geom.shift_section(x_offset=offset, y_offset=offset)
    far_geom.mesh = {**geom.mesh, "vertices": geom.mesh["vertices"] + offset}

    results = []

    for geometry in (geom, far_geom):
        section = Section(geometry=geometry)
        section.calculate_geometric_properties()
        section.calculate_warping_properties()
        results.append(stress_arrays(section.calculate_stress(**loads)))

    near, far = results

    for group_near, group_far in zip(near, far, strict=True):
        for key, expected in group_near.items():
            peak = float(np.max(np.abs(expected)))
            assert group_far[key] == pytest.approx(expected, rel=0, abs=1e-5 * peak)
