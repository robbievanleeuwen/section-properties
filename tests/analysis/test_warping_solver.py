"""Tests for the direct warping solver that fixes a degree of freedom.

The solver must give the same solution as the Lagrangian multiplier method it
replaces, with and without PARDISO, and must reject a load that is not in equilibrium.
"""

from __future__ import annotations

import warnings
from typing import TYPE_CHECKING

import numpy as np
import pytest
from scipy.sparse import coo_matrix

import sectionproperties.analysis._batch as sp_batch
import sectionproperties.analysis._warping as warping
import sectionproperties.analysis.solver as solver
from sectionproperties.analysis.section import Section
from sectionproperties.pre import Material
from sectionproperties.pre.library import (
    angle_section,
    circular_hollow_section,
    circular_section,
    i_section,
    rectangular_section,
)

if TYPE_CHECKING:
    from collections.abc import Callable

    import numpy.typing as npt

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


def i_beam() -> Section:
    """Doubly symmetric I-section."""
    geom = i_section(d=200, b=100, t_f=10, t_w=6, r=8, n_r=8)
    geom.create_mesh(mesh_sizes=10)

    return Section(geometry=geom)


def composite() -> Section:
    """Timber beam with a steel plate on top, not symmetric about x."""
    timber = rectangular_section(d=200, b=80, material=TIMBER)
    plate = rectangular_section(d=10, b=120, material=STEEL)
    plate = plate.align_center(align_to=timber).align_to(other=timber, on="top")
    geom = timber + plate
    geom.create_mesh(mesh_sizes=[20, 5])

    return Section(geometry=geom)


def chs() -> Section:
    """Circular hollow section, a closed and multiply connected mesh."""
    geom = circular_hollow_section(d=100, t=5, n=32)
    geom.create_mesh(mesh_sizes=5)

    return Section(geometry=geom)


def angle() -> Section:
    """Unequal angle, connected and without an axis of symmetry."""
    geom = angle_section(d=150, b=100, t=8, r_r=12, r_t=5, n_r=8)
    geom.create_mesh(mesh_sizes=10)

    return Section(geometry=geom)


SECTIONS = [i_beam, composite, chs]

Entries = tuple[
    "npt.NDArray[np.int_]",
    "npt.NDArray[np.int_]",
    "npt.NDArray[np.float64]",
    "npt.NDArray[np.float64]",
    "npt.NDArray[np.float64]",
]


def torsion_entries(section: Section, use_shear_modulus: bool = False) -> Entries:
    """Stiffness matrix entries, torsion load vector and constraint vector."""
    batch = sp_batch.build_batch(
        coords=section.mesh_nodes[section.mesh_elements].transpose(0, 2, 1),
        node_ids=section.mesh_elements,
    )
    modulus = np.array(
        [
            el.material.shear_modulus
            if use_shear_modulus
            else el.material.elastic_modulus
            for el in section.elements
        ]
    )

    return warping.assemble_torsion_entries(
        batch=batch, modulus=modulus, num_nodes=section.num_nodes
    )


def torsion_solver(section: Section) -> warping.WarpingSolver:
    """Solver for the warping stiffness matrix of a section."""
    row, col, data, _, c_torsion = torsion_entries(section)

    return warping.WarpingSolver(row=row, col=col, data=data, c=c_torsion)


def chain_solver() -> warping.WarpingSolver:
    """Solver for a chain of three nodes, the middle node is the fixed one."""
    row = np.array([0, 0, 1, 1, 1, 2, 2])
    col = np.array([0, 1, 0, 1, 2, 1, 2])
    data = np.array([1.0, -1.0, -1.0, 2.0, -1.0, -1.0, 1.0])
    chain = warping.WarpingSolver(row=row, col=col, data=data, c=np.ones(3))

    assert list(chain.pinned) == [1]

    return chain


@pytest.fixture(params=[False, True], ids=["superlu", "pardiso"])
def pardiso(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> bool:
    """Runs a test with and without PARDISO, skipping PARDISO when not installed."""
    use_pardiso = bool(request.param)

    if use_pardiso and not warping.HAS_PARDISO:
        pytest.skip("pypardiso is not installed")

    monkeypatch.setattr(warping, "HAS_PARDISO", use_pardiso)

    return use_pardiso


@pytest.mark.usefixtures("pardiso")
@pytest.mark.parametrize("build", SECTIONS)
def test_matches_lagrangian(build: Callable[[], Section]) -> None:
    """The warping function equals the Lagrangian multiplier solution."""
    section = build()
    _, _, _, f_torsion, _ = torsion_entries(section)
    k_lg, f_lg = section.assemble_torsion()

    expected = solver.solve_direct_lagrange(k_lg=k_lg, f=f_lg)
    actual = torsion_solver(section).solve(f=f_torsion)

    np.testing.assert_allclose(
        actual, expected, rtol=0, atol=1e-9 * np.abs(expected).max()
    )


@pytest.mark.usefixtures("pardiso")
def test_shear_modulus_weighting_matches_lagrangian() -> None:
    """The shear modulus weighted system is solved like the elastic modulus one.

    A composite section with different Poisson's ratios needs both.
    """
    section = composite()
    row, col, data, f_torsion, c_torsion = torsion_entries(
        section, use_shear_modulus=True
    )
    k_lg = warping.lagrangian_matrix(row=row, col=col, data=data, c=c_torsion)

    expected = solver.solve_direct_lagrange(k_lg=k_lg, f=f_torsion)
    actual = warping.WarpingSolver(row=row, col=col, data=data, c=c_torsion).solve(
        f=f_torsion
    )

    assert not np.allclose(c_torsion, torsion_entries(section)[4])
    np.testing.assert_allclose(
        actual, expected, rtol=0, atol=1e-9 * np.abs(expected).max()
    )


@pytest.mark.usefixtures("pardiso")
@pytest.mark.parametrize("build", SECTIONS)
def test_satisfies_constraint(build: Callable[[], Section]) -> None:
    """Every solution satisfies the constraint that removes the constant."""
    section = build()
    _, _, _, f_torsion, c_torsion = torsion_entries(section)
    warping_solver = torsion_solver(section)

    for f in (f_torsion, -2.5 * f_torsion):
        u = warping_solver.solve(f=f)
        assert abs(c_torsion @ u) <= 1e-12 * np.abs(c_torsion).sum() * np.abs(u).max()


@pytest.mark.usefixtures("pardiso")
def test_several_right_hand_sides() -> None:
    """Solving several right hand sides together equals solving them one by one."""
    section = composite()
    _, _, _, f_torsion, _ = torsion_entries(section)
    warping_solver = torsion_solver(section)

    rhs = np.column_stack((f_torsion, -2.5 * f_torsion, 0.5 * f_torsion))
    together = warping_solver.solve(f=rhs)

    assert together.shape == rhs.shape

    for idx in range(rhs.shape[1]):
        np.testing.assert_allclose(
            together[:, idx],
            warping_solver.solve(f=rhs[:, idx]),
            rtol=0,
            atol=1e-12 * np.abs(together).max(),
        )


@pytest.mark.usefixtures("pardiso")
def test_single_column_keeps_its_shape() -> None:
    """A single column right hand side gives a single column, not a vector."""
    section = composite()
    _, _, _, f_torsion, _ = torsion_entries(section)
    warping_solver = torsion_solver(section)

    vector = warping_solver.solve(f=f_torsion)
    column = warping_solver.solve(f=f_torsion.reshape(-1, 1))

    assert vector.shape == f_torsion.shape
    assert column.shape == (len(f_torsion), 1)
    np.testing.assert_allclose(
        column[:, 0], vector, rtol=0, atol=1e-12 * np.abs(vector).max()
    )


@pytest.mark.usefixtures("pardiso")
def test_unbalanced_load_raises() -> None:
    """A load with a resultant is rejected, also when it sits on the fixed node."""
    chain = chain_solver()

    np.testing.assert_allclose(
        chain.solve(f=np.array([1.0, 0.0, -1.0])), [1.0, 0.0, -1.0], atol=1e-14
    )

    with pytest.raises(RuntimeError, match="not in equilibrium"):
        chain.solve(f=np.array([0.0, 1.0, 0.0]))

    with pytest.raises(RuntimeError, match="not in equilibrium"):
        chain.solve(f=np.array([1.0, 0.0, 0.0]))


def test_round_off_resultant_is_accepted() -> None:
    """A resultant of round-off size is accepted, however small the load itself."""
    chain = chain_solver()
    eps = float(np.finfo(float).eps)

    chain.check_equilibrium(f=np.array([eps, 0.0, 0.0]))

    with pytest.raises(RuntimeError, match="not in equilibrium"):
        chain.check_equilibrium(f=np.array([100.0 * eps, 0.0, 0.0]))


@pytest.mark.usefixtures("pardiso")
def test_one_unbalanced_column_raises() -> None:
    """Every right hand side is checked on its own."""
    chain = chain_solver()
    balanced = np.array([1.0, 0.0, -1.0])
    unbalanced = np.array([0.0, 1.0, 0.0])

    chain.solve(f=np.column_stack((balanced, 2.0 * balanced)))

    with pytest.raises(RuntimeError, match="not in equilibrium"):
        chain.solve(f=np.column_stack((balanced, unbalanced)))


@pytest.mark.usefixtures("pardiso")
def test_unbalanced_section_load_raises() -> None:
    """A torsion load that is off by a millionth of its total is rejected."""
    section = angle()
    _, _, _, f_torsion, _ = torsion_entries(section)
    warping_solver = torsion_solver(section)

    for node in (int(warping_solver.pinned[0]), 0):
        f = f_torsion.copy()
        f[node] += 1e-6 * np.abs(f_torsion).sum()

        with pytest.raises(RuntimeError, match="not in equilibrium"):
            warping_solver.solve(f=f)


@pytest.mark.usefixtures("pardiso")
def test_round_off_load_is_accepted() -> None:
    """The torsion load of a regular polygon cancels to round-off and still solves."""
    geom = circular_section(d=100, n=32)
    geom.create_mesh(mesh_sizes=1e6)
    section = Section(geometry=geom)
    _, _, _, f_torsion, _ = torsion_entries(section)

    # the load is round-off as a whole, so its resultant need not be small next to it
    assert np.abs(f_torsion).max() < 1e-8

    omega = torsion_solver(section).solve(f=f_torsion)

    assert np.abs(omega).max() < 1e-8

    section.calculate_geometric_properties()
    section.calculate_warping_properties()

    assert section.get_j() == pytest.approx(section.get_ic()[0] * 2, rel=1e-12)


@pytest.mark.usefixtures("pardiso")
@pytest.mark.parametrize(("build", "n_solves"), [(angle, 3), (composite, 4)])
def test_warping_analysis_solves_every_equation(
    build: Callable[[], Section],
    n_solves: int,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The torsion and both shear solutions satisfy the equation of every node.

    That includes the equation of the fixed node, which the solver does not solve. The
    composite section has different Poisson's ratios, so its torsional rigidity takes
    a fourth solution, with a second solver.
    """
    solved: list[
        tuple[RecordingSolver, npt.NDArray[np.float64], npt.NDArray[np.float64]]
    ] = []

    class RecordingSolver(warping.WarpingSolver):
        def __init__(
            self,
            row: npt.NDArray[np.int_],
            col: npt.NDArray[np.int_],
            data: npt.NDArray[np.float64],
            c: npt.NDArray[np.float64],
        ) -> None:
            super().__init__(row=row, col=col, data=data, c=c)
            self.k = coo_matrix((data, (row, col)), shape=(len(c), len(c))).tocsr()

        def solve(self, f: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
            u = super().solve(f=f)
            solved.append((self, np.array(f), u))

            return u

    monkeypatch.setattr(warping, "WarpingSolver", RecordingSolver)

    section = build()
    section.calculate_geometric_properties()
    section.calculate_warping_properties()

    # the warping function and both shear functions are solved together
    assert len(solved) == n_solves - 2

    columns = [
        (warping_solver, f_column, u_column)
        for warping_solver, f, u in solved
        for f_column, u_column in zip(
            f.reshape(len(f), -1).T, u.reshape(len(u), -1).T, strict=True
        )
    ]
    assert len(columns) == n_solves
    assert len({id(warping_solver) for warping_solver, _, _ in solved}) == n_solves - 2

    for warping_solver, f, u in columns:
        residual = warping_solver.k @ u - f
        scale = (abs(warping_solver.k) @ np.abs(u)).max()

        assert np.abs(residual).max() <= 1e-12 * scale
        assert abs(residual[warping_solver.pinned[0]]) <= 1e-12 * scale
        assert (
            abs(warping_solver.c @ u)
            <= 1e-12 * np.abs(warping_solver.c).sum() * np.abs(u).max()
        )


@pytest.mark.parametrize("build", SECTIONS)
def test_warping_properties_match_cgs(build: Callable[[], Section]) -> None:
    """A full warping analysis agrees with the iterative Lagrangian solver."""
    direct = build()
    direct.calculate_geometric_properties()
    direct.calculate_warping_properties(solver_type="direct")

    iterative = build()
    iterative.calculate_geometric_properties()
    iterative.calculate_warping_properties(solver_type="cgs")

    for name in ("j", "gamma", "x_se", "y_se", "a_sx", "a_sy"):
        actual = getattr(direct.section_props, name)
        expected = getattr(iterative.section_props, name)
        assert actual == pytest.approx(expected, rel=1e-5, abs=1e-6), name


def test_frame_analysis_matches_warping_analysis() -> None:
    """The frame analysis uses the same solver and gives the same torsion constant."""
    section = i_beam()
    section.calculate_geometric_properties()
    section.calculate_warping_properties()

    frame = i_beam()
    frame.calculate_frame_properties()

    # the warping analysis solves three right hand sides together, which only
    # changes the order of summation
    assert frame.get_j() == pytest.approx(section.get_j(), rel=1e-9)


def test_disjoint_mesh_fixes_one_dof_per_region() -> None:
    """A mesh of two separate regions still solves, with one dof fixed in each.

    The shear loads of such a mesh balance over the mesh but not over each region, so
    the analysis only runs if equilibrium is checked over the whole mesh.
    """
    left = rectangular_section(d=100, b=20)
    right = rectangular_section(d=100, b=20).shift_section(x_offset=50)
    geom = left + right
    geom.create_mesh(mesh_sizes=20)
    section = Section(geometry=geom)

    _, _, _, f_torsion, _ = torsion_entries(section)
    warping_solver = torsion_solver(section)
    omega = warping_solver.solve(f=f_torsion)

    assert len(warping_solver.pinned) == 2
    assert np.all(np.isfinite(omega))

    section.calculate_geometric_properties()

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        section.calculate_warping_properties()

    assert any("disjoint" in str(warning.message) for warning in caught)
    assert np.isfinite(section.get_j())


def test_section_far_from_origin() -> None:
    """A section far from the origin keeps the properties it has at the origin.

    The coordinates are a thousand times the section size here.  A Jacobian
    determinant formed from products of the coordinates themselves loses so many
    digits that the shear loads no longer balance and the warping analysis stops.
    """
    offset = 1e5
    geom = rectangular_section(d=100, b=50)
    geom.create_mesh(mesh_sizes=20)
    near = Section(geometry=geom)

    # the same mesh, translated, so that only the position differs
    far_geom = geom.shift_section(x_offset=offset, y_offset=offset)
    far_geom.mesh = {**geom.mesh, "vertices": geom.mesh["vertices"] + offset}
    far = Section(geometry=far_geom)

    for section in (near, far):
        section.calculate_geometric_properties()
        section.calculate_warping_properties()

    assert far.get_c() == pytest.approx(
        tuple(c + offset for c in near.get_c()), rel=1e-12
    )
    assert far.get_area() == pytest.approx(near.get_area(), rel=1e-9)
    assert far.get_ic()[:2] == pytest.approx(near.get_ic()[:2], rel=1e-6)
    assert far.get_j() == pytest.approx(near.get_j(), rel=1e-6)
    assert far.get_gamma() == pytest.approx(near.get_gamma(), rel=1e-6)
    assert far.get_as() == pytest.approx(near.get_as(), rel=1e-6)

    # the shear centre stays where it is relative to the centroid
    size = 100.0
    shear_centre = np.subtract(far.get_sc(), far.get_c())
    assert shear_centre == pytest.approx(
        np.subtract(near.get_sc(), near.get_c()), abs=1e-6 * size
    )
