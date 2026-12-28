"""Direct solution of the warping system with a fixed degree of freedom.

This module is private: its contents are not part of the public API and may change
without notice.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.sparse import coo_matrix, csc_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu, spsolve

from sectionproperties.analysis.solver import sp_solve

if TYPE_CHECKING:
    import numpy.typing as npt
    from rich.progress import Progress, TaskID

    from sectionproperties.analysis.fea import Tri6


HAS_PARDISO = sp_solve is not spsolve


def assemble_torsion_entries(
    elements: list[Tri6],
    num_nodes: int,
    use_shear_modulus: bool = False,
    progress: Progress | None = None,
    task: TaskID | None = None,
) -> tuple[
    npt.NDArray[np.int_],
    npt.NDArray[np.int_],
    npt.NDArray[np.float64],
    npt.NDArray[np.float64],
    npt.NDArray[np.float64],
]:
    """Assembles the entries of the warping stiffness matrix.

    Assembles the warping stiffness matrix in COO format, without the Lagrangian
    multiplier, together with the torsion load vector (``f_torsion``) and the
    constraint vector (``c_torsion``) that removes the constant from the warping
    function. Duplicate entries are not summed.

    Args:
        elements: Finite elements of the mesh
        num_nodes: Number of nodes in the mesh
        use_shear_modulus: Weight the stiffness, load and constraint by the shear
            modulus instead of the elastic modulus. Defaults to ``False``.
        progress: Rich progress object
        task: Rich task object

    Returns:
        Row indices, column indices and values of the stiffness matrix entries, the
        torsion load vector and the constraint vector (``row``, ``col``, ``data``,
        ``f_torsion``, ``c_torsion``)
    """
    # initialise variables
    n_size = num_nodes  # size of matrix
    row: list[int] = []  # list holding row indices
    col: list[int] = []  # list holding column indices
    data: list[float] = []  # list holding stiffness matrix entries
    f_torsion = np.zeros(n_size)  # force vector array
    c_torsion = np.zeros(n_size)  # constraint vector array

    # loop through all elements in the mesh
    for el in elements:
        # determine number of nodes in the current element
        n = len(el.node_ids)

        # calculate the element stiffness matrix and torsion load vector
        k_el, f_el, c_el = el.torsion_properties(use_shear_modulus=use_shear_modulus)

        # assemble the torsion load vector
        f_torsion[el.node_ids] += f_el
        c_torsion[el.node_ids] += c_el

        for node_id in el.node_ids:
            row.extend([node_id] * n)
        col.extend(list(el.node_ids) * n)
        data.extend(k_el.flatten())

        if progress and task:
            progress.update(task_id=task, advance=1)

    return (
        np.array(row, dtype=int),
        np.array(col, dtype=int),
        np.array(data, dtype=float),
        f_torsion,
        c_torsion,
    )


def lagrangian_matrix(
    row: npt.NDArray[np.int_],
    col: npt.NDArray[np.int_],
    data: npt.NDArray[np.float64],
    c: npt.NDArray[np.float64],
) -> csc_matrix:
    """Builds the Lagrangian multiplier matrix of the warping system.

    Appends the constraint vector ``c`` as an extra row and column to the stiffness
    matrix given by its COO entries.

    Args:
        row: Row indices of the stiffness matrix entries (COO format)
        col: Column indices of the stiffness matrix entries (COO format)
        data: Values of the stiffness matrix entries (COO format), duplicate entries
            are summed
        c: ``N`` constraint vector, the modulus weighted nodal areas

    Returns:
        ``(N+1) x (N+1)`` Lagrangian multiplier matrix in CSC format
    """
    n_size = len(c)
    nodes = np.arange(n_size)
    lagrange = np.full(n_size, n_size)

    k_lg = coo_matrix(
        (
            np.concatenate((data, c, c)),
            (
                np.concatenate((row, nodes, lagrange)),
                np.concatenate((col, lagrange, nodes)),
            ),
        ),
        shape=(n_size + 1, n_size + 1),
        dtype=float,
    )

    return csc_matrix(k_lg, dtype=float)


class WarpingSolver:
    r"""Direct solver for the warping system :math:`Ku = f`, with :math:`c \cdot u = 0`.

    The warping stiffness matrix ``k`` is singular: adding a constant to a warping or
    shear function leaves the equations unchanged. :func:`solve_direct_lagrange`
    removes that freedom with a Lagrangian multiplier, which appends a fully dense row
    and column to an otherwise very sparse matrix. Eliminating that row during the
    factorisation produces a large amount of fill-in.

    This solver fixes a single degree of freedom instead, which leaves a sparse,
    symmetric positive definite system, and shifts every solution by the constant that
    satisfies the constraint. The solution is the same, and the matrix is factorised
    once on construction and reused for every right hand side passed to
    :meth:`solve`.

    The null space of ``k`` contains a constant for every connected region of the
    mesh, so one degree of freedom is fixed per region. A mesh with more than one region
    is not valid for a warping analysis, but the analysis still runs, as it does with
    the Lagrangian multiplier.
    """

    def __init__(
        self,
        row: npt.NDArray[np.int_],
        col: npt.NDArray[np.int_],
        data: npt.NDArray[np.float64],
        c: npt.NDArray[np.float64],
    ) -> None:
        """Inits and factorises the WarpingSolver.

        Args:
            row: Row indices of the stiffness matrix entries (COO format)
            col: Column indices of the stiffness matrix entries (COO format)
            data: Values of the stiffness matrix entries (COO format), duplicate entries
                are summed
            c: ``N`` constraint vector, the modulus weighted nodal areas
        """
        n_size = len(c)
        self.c = c

        k = csc_matrix(
            coo_matrix((data, (row, col)), shape=(n_size, n_size), dtype=float),
            dtype=float,
        )

        # fix the best conditioned degree of freedom of every connected region
        on_diagonal = row == col
        diagonal = np.bincount(
            row[on_diagonal], weights=data[on_diagonal], minlength=n_size
        )
        n_regions, region = connected_components(csgraph=k, directed=False)

        self.pinned = np.array(
            [
                int(np.flatnonzero(region == idx)[np.argmax(diagonal[region == idx])])
                for idx in range(n_regions)
            ]
        )

        # replace the equations of the fixed degrees of freedom with u[dof] = 0
        is_pinned = np.zeros(n_size, dtype=bool)
        is_pinned[self.pinned] = True
        keep = ~(is_pinned[row] | is_pinned[col])

        k_pinned = csc_matrix(
            coo_matrix(
                (
                    np.concatenate((data[keep], np.ones(n_regions))),
                    (
                        np.concatenate((row[keep], self.pinned)),
                        np.concatenate((col[keep], self.pinned)),
                    ),
                ),
                shape=(n_size, n_size),
                dtype=float,
            ),
            dtype=float,
        )

        # PARDISO keeps the factorisation of the last matrix it was given, SuperLU is
        # told the matrix is symmetric positive definite: symmetric ordering and no
        # partial pivoting
        self.k_pinned = k_pinned
        self.lu = (
            None
            if HAS_PARDISO
            else splu(
                k_pinned,
                permc_spec="MMD_AT_PLUS_A",
                diag_pivot_thresh=0.0,
                options={"SymmetricMode": True},
            )
        )

    def solve(
        self,
        f: npt.NDArray[np.float64],
    ) -> npt.NDArray[np.float64]:
        """Solves the warping system for one or more right hand sides.

        Args:
            f: ``N`` right hand side of the linear system, or ``N x M`` right hand
                sides solved together

        Returns:
            The solution, of the same shape as ``f``, that satisfies the constraint

        Raises:
            RuntimeError: If a right hand side is not in equilibrium, see
                :meth:`check_equilibrium`
        """
        load = np.asarray(f, dtype=float)
        self.check_equilibrium(f=load)

        rhs = np.array(load)
        rhs[self.pinned, ...] = 0.0

        if self.lu is None:
            u = np.asarray(sp_solve(A=self.k_pinned, b=rhs), dtype=float)
        else:
            u = np.asarray(self.lu.solve(rhs), dtype=float)

        # PARDISO returns a single column right hand side as a vector
        u = u.reshape(load.shape)

        return u - (self.c @ u) / float(self.c.sum())

    def check_equilibrium(
        self,
        f: npt.NDArray[np.float64],
    ) -> None:
        r"""Checks that every right hand side is in equilibrium.

        The rows of the stiffness matrix sum to zero, so :math:`Ku = f` only has a
        solution if the entries of :math:`f` sum to zero as well. The equation of a
        fixed degree of freedom is not solved, so a resultant would otherwise go
        unnoticed: it is exactly the residual of that equation. The Lagrangian
        multiplier method takes it up with its multiplier,
        :math:`\lambda = \sum f / \sum c`.

        A resultant is an error if it is larger than ``1e-9`` times the sum of the
        absolute loads. A load vector that cancels to round-off as a whole, such as
        the torsion load of a regular polygon, has no meaningful sum of absolute
        loads, so the multiplier must also exceed the absolute tolerance of
        :func:`solve_direct_lagrange`.

        The resultant is taken over the whole mesh. The shear loads of a mesh with
        several regions only balance over the mesh, not over each region.

        Args:
            f: ``N`` right hand side of the linear system, or ``N x M`` right hand sides

        Raises:
            RuntimeError: If the resultant of a right hand side exceeds the tolerances
        """
        load = f.reshape(len(self.c), -1)
        resultant = np.abs(load.sum(axis=0))
        relative = resultant > 1e-9 * np.abs(load).sum(axis=0)
        absolute = resultant > 10.0 * np.finfo(float).eps * abs(float(self.c.sum()))

        if np.any(relative & absolute):
            msg = "Warping load vector is not in equilibrium, the error exceeds the "
            msg += "prescribed tolerance, consider refining your mesh. If this error "
            msg += "is unexpected raise an issue at "
            msg += "https://github.com/robbievanleeuwen/section-properties/issues."
            raise RuntimeError(msg)
