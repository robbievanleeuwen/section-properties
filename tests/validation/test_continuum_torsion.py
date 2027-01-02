"""Check continuum torsion values for the sections in Pilkey 6.7 and B.2."""

from __future__ import annotations

import pytest

from sectionproperties.analysis import Section
from sectionproperties.pre.library import angle_section, channel_section


@pytest.mark.parametrize(
    ("geom", "lower", "upper"),
    [
        (
            angle_section(d=10.5, b=10.5, t=1, r_r=0, r_t=0, n_r=1),
            6.52865004,
            6.53031655,
        ),
        (
            angle_section(d=15.5, b=10.5, t=1, r_r=0, r_t=0, n_r=1),
            8.19531670,
            8.19698322,
        ),
        (
            channel_section(d=19, b=8.5, t_f=1, t_w=1, r=0, n_r=1),
            11.2661099,
            11.2744709,
        ),
    ],
    ids=["equal-angle", "unequal-angle", "channel"],
)
def test_continuum_torsion(geom, lower, upper):
    """Check J against independent bounds for sharp, unit-thickness sections.

    For -Δu = 1 with zero boundary values, J = 4 ∫u dA. See the trial function
    and flux bounds in https://github.com/robbievanleeuwen/section-properties/discussions/599
    """
    sec = Section(geom.create_mesh(mesh_sizes=[0.02]))
    sec.calculate_frame_properties()
    j = sec.get_j()

    # Agreement with both endpoints limits the relative error to 0.1% for
    # every possible continuum value in the interval.
    assert j == pytest.approx(lower, rel=1e-3)
    assert j == pytest.approx(upper, rel=1e-3)
