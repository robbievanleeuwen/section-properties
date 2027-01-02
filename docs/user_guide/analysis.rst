.. _label-analysis:

Analysis
========

Section Object
--------------

The first step in running a cross-section analysis in ``sectionproperties`` involves the
creation of a :class:`~sectionproperties.analysis.section.Section` object. This object
stores the cross-section geometry and finite element mesh, providing methods to perform
various types of cross-sectional analyses.

.. automethod:: sectionproperties.analysis.section.Section.__init__
    :noindex:

The analyses work on arrays of the mesh that are stored when the ``Section`` object is
created. The finite element objects in ``elements`` and the ``material_groups`` that
hold them are built together from those arrays the first time either of them is read,
and the ``mesh_search_tree`` the first time it is read. An analysis that does not need
them does not build them. The number of elements is available as ``num_elements``
without building the elements. ``elements``, ``material_groups`` and
``mesh_search_tree`` cannot be reassigned.

.. warning::

    Do not change the inputs of a ``Section`` object after it has been created. Editing
    an element in place, for example its ``coords`` or its ``material``, changes the
    analyses that read the elements but not the ones that read the mesh arrays. The
    section properties and the stress results then no longer describe the same
    cross-section. Create a new ``Section`` object after changing the geometry, the
    mesh, a material or an element.

Checking Mesh Quality
---------------------

Before carrying out a section analysis it is a good idea to check the quality
of the finite element mesh. Some useful methods are provided to display mesh statistics
and to plot the finite element mesh:

..  automethod:: sectionproperties.analysis.section.Section.display_mesh_info
    :noindex:

..  automethod:: sectionproperties.analysis.section.Section.plot_mesh
    :noindex:

Geometric Analysis
------------------

A geometric analysis calculates the area properties of the section.

..  automethod:: sectionproperties.analysis.section.Section.calculate_geometric_properties
    :noindex:

Plastic Analysis
----------------

A plastic analysis calculates the plastic properties of the section.

..  warning:: The plastic analysis in *sectionproperties* assumes all materials are
  able to reach their yield stress defined in the material properties. Care should be
  taken if analysing materials or cross-sections exhibiting non-linear behaviour, e.g.
  reinforced concrete or non-compact steel sections.

..  automethod:: sectionproperties.analysis.section.Section.calculate_plastic_properties
    :noindex:

Warping Analysis
----------------

A warping analysis calculates the torsion and shear properties of the section.

..  warning:: There must be connectivity between all elements of the mesh to perform a
  valid warping analysis. This is a limitation of the elastic theory that this
  implementation is based on, as there is no way to quantify the transfer of shear and
  warping between two unconnected regions. Warping and frame analyses raise an error if
  the mesh contains disconnected regions. Regions must share part of an edge, touching
  at a point is not enough. Check for gaps between adjoining regions or analyse
  independent members separately.

..  automethod:: sectionproperties.analysis.section.Section.calculate_warping_properties
    :noindex:

Frame Analysis
--------------

Calculates the section properties required for a 2D or 3D frame analysis.

..  note:: This method is significantly faster than performing a geometric and
  a warping analysis and has no prerequisites.

..  automethod:: sectionproperties.analysis.section.Section.calculate_frame_properties
    :noindex:

Stress Analysis
---------------

A stress analysis calculates the section stresses arising from a set of forces
and moments. Executing this method returns a
:class:`~sectionproperties.post.stress_post.StressPost` object, which stores the
section stresses and provides stress plotting methods.

..  warning:: The stress analysis in *sectionproperties* is linear-elastic and does not
  account for the yielding of materials or any non-linearities.

..  automethod:: sectionproperties.analysis.section.Section.calculate_stress
    :noindex:
