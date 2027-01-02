"""Tests for the ``Section`` object itself."""

import copy

from sectionproperties.analysis import Section
from sectionproperties.pre import Material
from sectionproperties.pre.library import rectangular_section

STEEL = Material(
    name="Steel",
    elastic_modulus=200e3,
    poissons_ratio=0.3,
    yield_strength=500,
    density=7.85e-6,
    color="grey",
)
TIMBER = Material(
    name="Timber",
    elastic_modulus=8e3,
    poissons_ratio=0.35,
    yield_strength=20,
    density=6.5e-7,
    color="burlywood",
)


def build_section() -> Section:
    """Builds a section of two materials in three regions."""
    bottom = rectangular_section(d=50, b=100, material=STEEL)
    middle = rectangular_section(d=50, b=100, material=TIMBER).shift_section(
        y_offset=50
    )
    top = rectangular_section(d=50, b=100, material=STEEL).shift_section(y_offset=100)
    geom = bottom + middle + top
    geom.create_mesh(mesh_sizes=200)

    return Section(geometry=geom)


def grouped_elements(section: Section) -> int:
    """Returns the number of elements held by the material groups."""
    return sum(len(group.elements) for group in section.material_groups)


def test_elements_and_groups_are_built_together():
    """Reading the groups first or the elements first gives the same contents."""
    groups_first = build_section()
    elements_first = build_section()

    assert grouped_elements(groups_first) == groups_first.num_elements
    assert len(groups_first.elements) == groups_first.num_elements

    assert len(elements_first.elements) == elements_first.num_elements
    assert grouped_elements(elements_first) == elements_first.num_elements

    # one group for each unique material, holding the elements of the section itself
    assert len(groups_first.material_groups) == 2

    for section in (groups_first, elements_first):
        in_groups = {
            id(el) for group in section.material_groups for el in group.elements
        }
        assert in_groups == {id(el) for el in section.elements}


def test_shallow_copy_before_the_elements_are_built():
    """Shallow copies made before the elements are read add each element once."""
    section = build_section()
    other = copy.copy(section)

    assert len(section.elements) == section.num_elements
    assert len(other.elements) == other.num_elements

    assert grouped_elements(section) == section.num_elements
    assert grouped_elements(other) == other.num_elements
