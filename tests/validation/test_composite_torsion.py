"""Saint-Venant torsion of perfectly bonded isotropic materials."""

from copy import deepcopy
from dataclasses import replace

import numpy as np
import pytest

from sectionproperties.analysis import Section
from sectionproperties.pre import Material
from sectionproperties.pre.library import circular_section, rectangular_section

STEEL = Material("Steel", 200e3, 0.3, 1, 1, "grey")
CONCRETE = Material("Concrete", 30e3, 0.2, 1, 1, "white")


def layered_section(sandwich=False, mesh_size=250.0):
    """Build the two layouts in #590 with the same material fractions."""
    depth = 100 if sandwich else 200
    lower = rectangular_section(d=depth, b=300, material=STEEL)
    middle = rectangular_section(d=200, b=300, material=CONCRETE)
    geom = lower + middle.shift_section(y_offset=depth)
    if sandwich:
        # The two steel regions have equal but independently created materials.
        upper = rectangular_section(d=depth, b=300, material=replace(STEEL))
        geom += upper.shift_section(y_offset=300)

    return Section(geom.create_mesh(mesh_sizes=mesh_size))


@pytest.mark.parametrize(
    ("sandwich", "ej", "gj"),
    [
        (True, 1.295226513835e14, 5.239111904144e13),
        (False, 1.607183731828e14, 6.371836060428e13),
    ],
)
def test_layered_rectangle(sandwich, ej, gj):
    """Check both moduli against an independent Prandtl stress function series.

    On -150 < x < 150 expand U in cos(k x), k = (n + 1/2) pi / 150.
    In each layer solve u'' - k² u = -4 (-1)^n G / (150 k), matching u and
    u'/G at the interfaces with u = 0 at the outer surfaces. Integrate 2 U
    over the section for GJ. Repeat with E for EJ. Values use 8192 modes.
    """
    sec = layered_section(sandwich)
    frame = sec.calculate_frame_properties()
    assert len(frame) == 6
    assert frame[4] == sec.get_ej()
    assert sec.get_ej() == pytest.approx(ej, rel=1e-4)
    assert sec.get_ej(e_ref=STEEL) == pytest.approx(ej / 200e3, rel=1e-4)
    assert sec.get_gj() == pytest.approx(gj, rel=1e-4)
    gj_frame = sec.get_gj()

    sec.calculate_geometric_properties()
    sec.calculate_warping_properties()
    assert sec.get_gj() == pytest.approx(gj_frame, rel=1e-10)
    assert sec.get_ej() == pytest.approx(frame[4], rel=1e-10)


def test_repeated_material_stress():
    """Both steel layers must contribute to the same nodal stress result."""
    sec = layered_section(sandwich=True, mesh_size=1000)
    geom = deepcopy(sec.geometry)
    geom.geoms[-1].material = geom.geoms[0].material

    def steel_stresses(section):
        section.calculate_geometric_properties()
        section.calculate_warping_properties()
        values = section.calculate_stress(mzz=1e6).get_stress()
        return next(v for v in values if v["material"] == STEEL.name)

    actual = steel_stresses(sec)
    expected = steel_stresses(Section(geom))
    for component in ["sig_zx_mzz", "sig_zy_mzz"]:
        np.testing.assert_allclose(actual[component], expected[component], atol=1e-10)


def test_layered_stress():
    """Differentiate the two-layer series at interior points in each material."""
    sec = layered_section(mesh_size=125)
    sec.calculate_geometric_properties()
    sec.calculate_warping_properties()
    pts = [(225, 150), (225, 250)]
    torque = 1e6
    # (U,y, -U,x) * torque / GJ, in MPa
    expected = [[-0.04623526, 0.06248183], [-0.01654356, 0.03010792]]
    tau = np.array(sec.get_stress_at_points(pts, mzz=torque))[:, 1:]
    np.testing.assert_allclose(tau, expected, atol=2e-4)

    shear = np.array(sec.get_stress_at_points(pts, vx=100, vy=200))
    combined = np.array(sec.get_stress_at_points(pts, vx=100, vy=200, mzz=-torque))
    np.testing.assert_allclose(combined[:, 1:], shear[:, 1:] - tau)


def test_concentric_shaft():
    """Check GJ and both stress recovery paths against the exact circular solution."""
    core = Material("Core", 10e3, 0.45, 1, 1, "grey")
    inner = circular_section(d=60, n=256, material=core)
    outer = circular_section(d=100, n=256, material=CONCRETE)
    geom = inner + (outer - inner)
    sec = Section(geom.create_mesh(mesh_sizes=20))
    sec.calculate_geometric_properties()
    sec.calculate_warping_properties()

    gj = (
        np.pi
        / 2
        * (core.shear_modulus * 30**4 + CONCRETE.shear_modulus * (50**4 - 30**4))
    )
    assert sec.get_gj() == pytest.approx(gj, rel=5e-4)

    torque = 1e6
    values = sec.calculate_stress(mzz=torque).get_stress()
    for material, radius in [(core, 20), (CONCRETE, 40)]:
        factor = torque * material.shear_modulus / gj
        stress = sec.get_stress_at_points([(radius, 0)], mzz=torque)[0]
        assert stress[1] == pytest.approx(0, abs=1e-4)
        assert stress[2] == pytest.approx(factor * radius, rel=1e-3)

        # Compare the nodal field away from the polygonal boundaries.
        result = next(v for v in values if v["material"] == material.name)
        x, y = sec.mesh_nodes.T
        mask = np.abs(np.hypot(x, y) - radius) < 3
        assert mask.any()
        np.testing.assert_allclose(
            result["sig_zx_mzz"][mask], -factor * y[mask], atol=1e-3 * factor * radius
        )
        np.testing.assert_allclose(
            result["sig_zy_mzz"][mask], factor * x[mask], atol=1e-3 * factor * radius
        )


def test_common_poissons_ratio():
    """Hold E and effective Poisson's ratio fixed to isolate the torsion change."""
    sec = layered_section(mesh_size=1000)
    sec.calculate_geometric_properties()
    sec.calculate_warping_properties()
    geom = deepcopy(sec.geometry)
    nu = sec.get_nu_eff()
    for part in geom.geoms:
        part.material = replace(part.material, poissons_ratio=nu)

    common = Section(geom)
    common.calculate_geometric_properties()
    common.calculate_warping_properties()
    assert common.get_gj() == pytest.approx(common.get_ej() / (2 * (1 + nu)))
    np.testing.assert_allclose(common.section_props.omega_g, common.section_props.omega)
    assert sec.get_gj() != pytest.approx(common.get_gj())
    assert sec.get_ej() == pytest.approx(common.get_ej())
    assert sec.get_egamma() == pytest.approx(common.get_egamma())
    np.testing.assert_allclose(sec.get_sc_t(), common.get_sc_t(), atol=1e-8)
    np.testing.assert_allclose(sec.get_sc(), common.get_sc(), atol=1e-8)
    np.testing.assert_allclose(sec.get_eas(), common.get_eas())


def test_torsion_solver():
    """Use a separate preconditioner for the second system."""
    sec = layered_section(mesh_size=1000)
    sec.calculate_geometric_properties()
    sec.calculate_warping_properties()
    gj = sec.get_gj()
    omega = sec.section_props.omega_g
    sec.calculate_warping_properties(solver_type="cgs")
    assert sec.get_gj() == pytest.approx(gj, rel=1e-5)
    np.testing.assert_allclose(sec.section_props.omega_g, omega, atol=0.1)
    sec.calculate_frame_properties(solver_type="cgs")
    assert sec.get_gj() == pytest.approx(gj, rel=1e-5)


def test_shear_modulus_weighting():
    """Check rigidity and nodal stresses against a common-ratio section."""
    sec = layered_section(mesh_size=1000)
    geom = deepcopy(sec.geometry)
    for part in geom.geoms:
        part.material = replace(
            part.material,
            elastic_modulus=2 * part.material.shear_modulus,
            poissons_ratio=0,
        )

    # Same G throughout each region but a different elastic centroid.
    reference = Section(geom)
    for section in (sec, reference):
        section.calculate_geometric_properties()
        section.calculate_warping_properties()
    assert sec.get_gj() == pytest.approx(reference.get_gj(), rel=1e-10)
    stresses = sec.calculate_stress(mzz=1e6).get_stress()
    expected = reference.calculate_stress(mzz=1e6).get_stress()
    for field, ref in zip(stresses, expected, strict=True):
        for component in ["sig_zx_mzz", "sig_zy_mzz"]:
            np.testing.assert_allclose(field[component], ref[component], atol=1e-10)
