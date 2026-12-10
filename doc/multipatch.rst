Multipatch domains
******************

This chapter describes the symbolic multipatch topology in SymPDE.  No mesh,
spline space, degrees of freedom, or MPI decomposition is created here.  A
SymPDE multipatch domain answers topological questions such as:

* which tensor-product patches constitute the domain;
* which boundary faces are identified;
* how the tangential coordinates of the two faces correspond;
* which faces remain on the exterior boundary; and
* which patch-local corners represent the same topological vertex.

Psydac consumes this information later when it creates a discrete geometry.
Keeping the topology independent of a particular discretization is important:
the same domain may be discretized with different cell counts, degrees, knot
vectors, and process counts.

The stable collection views described below are additive, and ordinary
single-patch construction with ``Line``, ``Square``, ``Cube``, mappings,
``domain.interior``, and ``domain.boundary`` is unchanged.  The multipatch
interface API and serialized interface format intentionally replace older,
ambiguous representations; see `Migration from the previous multipatch API`_.

The object model
================

A multipatch domain has four important levels::

   logical NCube patches              Square('A'), Cube('B'), ...
           |
           | optional patch mappings
           v
   physical patches                   F_A(A), F_B(B), ...
           |
           | Domain.join(...)
           v
   Domain
      |-- patches                     stable tuple of patch interiors
      |-- boundary                    faces not used by an interface
      |-- interface_map               name -> Interface
      |-- boundary_sides              stable tuple of exterior faces
      |-- indexed_interfaces          name -> interface with patch indices
      |-- indexed_boundary_sides      exterior faces with patch indices
      |-- vertices                    all vertices, with patch indices
      `-- edges                       all edges, with patch indices

``patches``, ``interface_map`` and ``boundary_sides`` are views of the
symbolic objects used in expressions; ``domain.interior``,
``domain.interfaces`` and ``domain.boundary`` retain their original
behavior.  ``indexed_interfaces``, ``indexed_boundary_sides``,
``vertices`` and ``edges`` describe the topology with plain Python data for
discretization codes.

The logical dimension is denoted by ``ldim`` below.  A patch face has
dimension ``ldim - 1``.  Logical axes are zero-based: a square has axes 0 and
1, and a cube has axes 0, 1, and 2.  A mapped patch also has a physical
dimension ``pdim``, the dimension of the space it lies in, for example 3 for a
surface in 3D; without a mapping, ``pdim`` equals ``ldim``.

Creating patches
================

The usual logical patches are ``Line``, ``Square``, and ``Cube``:

.. code-block:: python

   from sympde.api import Line, Square, Cube

   interval = Line('I', bounds=(-1, 2))
   square = Square('A', bounds1=(0, 2), bounds2=(-1, 1))
   cube = Cube(
       'B',
       bounds1=(0, 1),
       bounds2=(0, 2),
       bounds3=(-1, 1),
   )

The parameters have the following meanings.

``name``
   A unique patch name.  Names are used for inspection, serialization, and
   patch-specific discretization parameters.

``bounds``, ``bounds1``, ``bounds2``, ``bounds3``
   The lower and upper logical coordinate of each tensor-product direction.
   Every lower bound must be strictly smaller than its upper bound.  Bounds
   describe the parameter domain; they do not place a mapped patch in physical
   space.

``NCube(name, ldim, min_coords, max_coords)`` is the dimension-independent
constructor.  ``Line``, ``Square``, and ``Cube`` are its convenient 1D, 2D,
and 3D forms.  Multipatch geometry is developed and tested primarily for these
three dimensions.

Logical and physical patches
----------------------------

A mapping is applied to a logical patch by calling it:

.. code-block:: python

   from sympde.api import AffineMapping, IdentityMapping, Square

   logical_a = Square('A')
   logical_b = Square('B')

   patch_a = IdentityMapping('F_A', dim=2)(logical_a)
   patch_b = AffineMapping(
       'F_B', dim=2,
       c1=1, c2=0,
       a11=1, a12=0,
       a21=0, a22=1,
   )(logical_b)

For ``Mapping(name, dim=dim)``, ``dim`` sets both the logical and physical
dimension.  More generally, ``ldim`` and ``pdim`` may be supplied by mapping
classes which support embedded geometries.  Parameters such as ``c1`` and
``a11`` are specific to the mapping class.  An ``AffineMapping`` in 2D is

.. math::

   F(\eta_1,\eta_2) =
   \begin{pmatrix}c_1\\c_2\end{pmatrix} +
   \begin{pmatrix}a_{11}&a_{12}\\a_{21}&a_{22}\end{pmatrix}
   \begin{pmatrix}\eta_1\\\eta_2\end{pmatrix}.

If every patch passed to ``Domain.join`` is mapped, the joined domain receives
a ``MultiPatchMapping`` and a corresponding ``logical_domain``.  Mixing mapped
and unmapped patches is representable, but no aggregate multipatch mapping is
created.  Downstream geometry and variational code generally expects the
patches to be consistently all mapped or all logical.

A mapping may also be applied to an already joined logical domain.  In that
case its interfaces are mapped together with its interiors and boundaries.
Each mapped interface retains the original interface as its ``logical_domain``
and receives an ``InterfaceMapping`` for interface integrals.

Domain gallery
==============

Reusable symbolic examples live in ``sympde.topology.multipatch_gallery``.
They have no dependency on Psydac or on a discretization:

.. code-block:: python

   from sympde.topology.multipatch_gallery import (
       build_cartesian_multipatch_domain_2d,
       build_multipatch_domain_2d,
   )

   annulus = build_multipatch_domain_2d('annulus_4')
   square_with_a_hole = build_multipatch_domain_2d('square_8')

``build_multipatch_domain_2d`` also provides ``square_2``, ``square_4``,
``square_6``, ``square_9``, ``annulus_3``, ``curved_L_shape``, ``pretzel``,
``pretzel_f``, ``pretzel_annulus``, and ``pretzel_debug``.
Each named geometry has a dedicated public builder in the same module; the
name-based function is only a convenience dispatcher.

``build_cartesian_multipatch_domain_2d`` creates a rectangular grid from a 2D
layout. Every non-``None`` entry creates one patch and a ``None`` entry leaves
a hole. The values themselves are not interpreted by SymPDE, so the same array
may later carry patch-specific cell counts for a discretizer. Both identity
and polar patch mappings are available.

The gallery also contains 3D domains. ``build_two_cube_3d`` constructs two
sheared cubes with a cross-axis interface, and ``build_torus_3d`` constructs
the four-patch hollow or solid toroidal volume. In the solid torus, the faces
at minor radius zero collapse onto the centreline of the tube. They are still
boundary sides of the domain, so they must be excluded when boundary
conditions are imposed on ``domain.boundary``. Additional diagnostic domains
exercise oriented cube faces and three patches sharing an edge.
``build_multipatch_domain_3d`` selects these builders by name, including
``two_cube`` and ``torus``, and forwards optional arguments to the selected
builder.

The gallery module can also plot any registered 2D or 3D domain directly.
For example, the following commands open an ordinary annulus plot and save an
annotated two-cube topology plot, respectively:

.. code-block:: console

   python -m sympde.topology.multipatch_gallery annulus_4
   python -m sympde.topology.multipatch_gallery two_cube \
       --topology --no-show --output two_cube.png

The corresponding Python entry point is ``plot_multipatch_domain``. Its
``builder_options`` argument forwards domain-specific parameters to the
selected 2D or 3D builder.

Joining patches
===============

The public constructor is

.. code-block:: python

   Domain.join(patches, interfaces=interfaces, name=name)

``patches``
   A non-empty ordered list or tuple of ``Domain`` objects.  All patches must
   have the same logical dimension and the same physical dimension, which is
   the logical dimension for a patch without a mapping.  Either all patches or
   none have a mapping.  An integer patch in an interface specification is a
   position in this list.  The joined domain does not keep this order: its
   ``patches`` are sorted by name, and all patch indices of the domain are
   positions in that tuple (see :ref:`below <multipatch-patch-indices>`).
   Patch objects, physical interior names, and logical names used by
   serialization must all be unique.

``interfaces``
   A list or tuple of interface descriptions.  Each description is the tuple
   ``(minus, plus, orientation)`` or
   ``(minus, plus, orientation, name)``.  The optional explicit name is
   preserved exactly and must be unique.  The whole collection is a sequence
   because several distinct interfaces may connect the same pair of patches.
   ``connectivity`` is an equivalent positional/keyword spelling.
   Omitting both arguments is equivalent to providing an empty tuple.

``name``
   The name of the resulting domain.

If one patch and an empty connectivity are supplied, that patch is returned
unchanged.  A one-patch domain with non-empty connectivity follows the normal
join path and can therefore contain self-interfaces.

Describing an interface side
----------------------------

Each side is the triple ``(patch, axis, ext)``:

``patch``
   Either the patch object itself or its integer position in ``patches``.

``axis``
   The logical direction normal to the face, in ``range(ldim)``.

``ext``
   ``-1`` selects the minimum-coordinate face and ``+1`` the
   maximum-coordinate face.

For example:

.. code-block:: python

   left = (A, 0, -1)
   top = (A, 1, +1)

An interface combines two side triples with their orientation:

.. code-block:: python

   interface = ((A, 0, +1), (B, 1, -1), -1)

``Domain.join`` resolves each side to an existing symbolic ``Boundary``
object.

``minus`` and ``plus`` are ordered labels.  They do not mean that one patch is
geometrically smaller, coarser, or located on a particular side in physical
space.  The ordering establishes the direction in which the orientation is
read and remains the ordering stored by the resulting ``Interface``.

Interface orientation
=====================

The public orientation value depends on the patch dimension:

``1D``
   ``None``.  An endpoint has no tangential coordinate.

``2D``
   One sign, ``+1`` or ``-1``.  It says whether the coordinates along the two
   edges increase in the same or opposite directions.

``3D``
   ``(flag, sign1, sign2)``, where all three entries are ``+1`` or ``-1``.
   ``flag=+1`` preserves the order of the two tangential coordinates;
   ``flag=-1`` exchanges their order.  ``sign1`` and ``sign2`` then give the
   directions of the first and second resulting correspondences.

Thus the common orientations are:

.. code-block:: python

   identity_2d = +1
   reversed_2d = -1

   identity_3d = (+1, +1, +1)
   swap_3d = (-1, +1, +1)
   swap_and_flip_3d = (-1, +1, -1)

The ordered tangential axes are obtained by removing the face-normal axis from
``range(ldim)`` without otherwise changing the order.  The most convenient
way to inspect the decoded result is ``interface.axis_map``.  It returns
``(minus_axis, plus_axis, direction)`` for every tangential direction.

For example, consider a 3D interface whose minus normal is axis 0 and whose
plus normal is axis 1:

.. code-block:: python

   from sympde.api import Cube, Domain

   patch_a = Cube('A')
   patch_b = Cube('B')
   domain = Domain.join(
       patches=[patch_a, patch_b],
       interfaces=[(
           (0, 0, +1),
           (1, 1, -1),
           (-1, +1, -1),
       )],
       name='Omega',
   )
   interface, = domain.interface_map.values()
   assert interface.orientation == (-1, +1, -1)
   assert interface.axis_map == ((1, 2, 1), (2, 0, -1))

The first tuple says minus axis 1 maps to plus axis 2 in the same direction.
The second says minus axis 2 maps to plus axis 0 in the opposite direction.
Normal axes are intentionally absent from the orientation value: they already
belong to the two side triples.  The orientation is decoded against each
face's own normal axis.  Therefore the two normal axes need not be equal.

An ``Interface`` deliberately has no single ``axis`` property because its two
faces may have different normal axes.  Read ``interface.minus.axis`` and
``interface.plus.axis`` explicitly, and ``interface.axis_map`` for the
correspondence of the tangential axes.

Discretization codes usually need the full transform between the logical
coordinates of the two patches, normal axes included.  Going out of the minus
patch through its face means going into the plus patch through its face, so
the normal axes have the direction ``interface.normal_direction``, equal to
``-minus.ext * plus.ext``.  With the interface of the example above:

.. code-block:: python

   assert interface.normal_direction == +1
   assert interface.signed_permutation == ((1, +1), (2, +1), (0, -1))
   assert interface.inverse_signed_permutation == ((2, -1), (0, +1), (1, +1))
   assert interface.permutation_matrix == ((0, 0, -1), (1, 0, 0), (0, 1, 0))
   assert interface.handedness == -1
   assert interface.map_point((1, 0.25, 0.5)) == (0.5, 0, 0.25)
   assert interface.map_component(1, 'hcurl') == (2, 1)
   assert interface.map_component(0, 'hdiv') == (1, -1)

``signed_permutation`` gives ``(plus_axis, direction)`` for every minus axis,
and ``inverse_signed_permutation`` gives ``(minus_axis, direction)`` for every
plus axis.  ``permutation_matrix`` maps a direction of the minus patch to the
plus patch, and ``handedness`` is its determinant.  ``map_point`` maps logical
coordinates of the minus patch to the plus patch, or the reverse with
``inverse=True``.  The coordinates may be NumPy arrays, and the bounds of the
logical coordinates of each patch, ``(0, 1)`` by default, are given by its
``minus_bounds`` and ``plus_bounds`` arguments.

``map_component(k, kind)`` relates the logical components of a vector field on
both sides, as defined by the pull-back of the field: covariant components for
``kind='hcurl'``, and contravariant Piola components with the signed Jacobian
determinant for ``kind='hdiv'``.  It returns ``(j, factor)`` such that
``u_minus[k] = factor * u_plus[j]`` at a point of the minus face and its image
by ``map_point``.  With ``(j, s) = signed_permutation[k]``, ``h`` the
handedness, and ``Lm`` and ``Lp`` the lengths of the intervals of the logical
coordinates of each patch, the factors are:

.. list-table::
   :header-rows: 1

   * - ``kind``
     - continuous components
     - ``factor``
   * - ``'hcurl'``
     - tangential, ``k != minus.axis``
     - ``s * Lp[j] / Lm[k]``
   * - ``'hdiv'``
     - normal, ``k == minus.axis``
     - ``h * s * (prod(Lp) / prod(Lm)) * Lm[k] / Lp[j]``

These relations follow from the tangential columns of the Jacobians of the two
mappings, which are the only ones that match on the interface.  The other
components, and the densities of L2 fields, have no relation across the
interface unless the geometry is smooth across it, and ``map_component``
raises a ``ValueError`` for them.  With ``inverse=True``, component ``k`` of the
plus side is related to the minus side.

``IndexedInterface`` has the same properties and methods.

Identity orientation means that tangential positions retain their order and
all signs are positive.  It does not mean that the two normal axes must be
equal, their extremities must differ, or the physical mappings must be
identical.

A complete 2D example
=====================

This example joins two mapped squares twice.  The touching seam preserves its
tangential coordinate, while the outer seam reverses it:

.. code-block:: python

   from sympde.api import (
       AffineMapping, Domain, IdentityMapping, Square,
   )

   A = IdentityMapping('F_A', dim=2)(Square('A'))
   B = AffineMapping(
       'F_B', dim=2,
       c1=1, c2=0,
       a11=1, a12=0,
       a21=0, a22=1,
   )(Square('B'))

   omega = Domain.join(
       patches=[A, B],
       interfaces=[
           ((A, 0, +1), (B, 0, -1), +1),
           ((A, 0, -1), (B, 0, +1), -1),
       ],
       name='twisted_strip',
   )

This example illustrates two independent facts:

* the same ordered patch pair can have more than one interface; and
* the orientation belongs to each interface, not to the patch pair.

The strip is only a topological example: it is a Möbius strip, which is not
orientable (see `Orientability and handedness`_), and its mappings do not
match on the second interface, where the sides ``x = 0`` and ``x = 2`` are
identified.  It cannot be discretized as a planar domain.

Interface names are generated from the side-domain names; for mapped patches,
from the names of their logical patches, so that ``F(A)`` and ``G(B)`` give
``A|B``.  If that base name is repeated, the interfaces receive ``#2``,
``#3``, and so on, in the order of their faces (patch, axis and extremity of
the minus side, then of the plus side), so that the names do not depend on
the order of the connectivity.  The names are checked against all previously
generated names, including names which already contain ``#`` or ``|``, so one
interface cannot overwrite another.  A mapped interface and its logical
interface have the same name.  The names are stable keys in
``omega.interface_map``, a read-only mapping ordered by name.

Self-interfaces
===============

Two distinct faces of one patch may be identified:

.. code-block:: python

   P = Square('P')
   periodic_x = Domain.join(
       patches=[P],
       interfaces=[((P, 0, -1), (P, 0, +1), +1)],
       name='periodic_x',
   )

Both ``interface.minus.domain`` and ``interface.plus.domain`` are ``P``.  The
two boundary objects remain distinct because their extremities differ.  A
self-interface is part of the topology; whether a particular discretization
consumer realizes it as periodic basis functions or as an explicit constraint
is a separate question.

Vertices, edges and indexed interfaces
======================================

Discretization codes such as Psydac work with patch indices rather than with
symbolic objects.  The properties ``indexed_interfaces``,
``indexed_boundary_sides``, ``vertices`` and ``edges`` of a domain describe
its topology with plain Python data from the
module ``sympde.topology.incidence``, in which a patch is given by its
position in ``omega.patches``:

.. code-block:: python

   for name, interface in omega.indexed_interfaces.items():
       print(name,
             interface.minus.patch_index, interface.minus.axis,
             interface.minus.ext,
             interface.plus.patch_index, interface.plus.axis,
             interface.plus.ext,
             interface.orientation, interface.axis_map)

   for side in omega.indexed_boundary_sides:
       print(side.patch_index, side.axis, side.ext)

   index = omega.patch_index(omega.patches[0])

   for vertex in omega.vertices:
       print(vertex.index, vertex.patch_indices, vertex.is_boundary)
       for incidence in vertex.incidences:
           print(incidence.patch_index, incidence.logical_corner)

   # In 3D only
   for edge in omega.edges:
       print(edge.index, edge.patch_indices, edge.is_boundary)
       for incidence in edge.incidences:
           print(incidence.patch_index, incidence.logical_edge,
                 incidence.direction)

``omega.indexed_interfaces`` is a read-only mapping from interface name to an
``IndexedInterface``, ordered by name like ``omega.interface_map``.  Each
side is a ``PatchSide`` with its patch index, normal axis and extremity.
Since a face belongs to at most one interface, the interface names and the
sides are both unique keys.  ``omega.indexed_boundary_sides`` contains the
faces that are not part of an interface, as ``PatchSide`` objects too.

.. _multipatch-patch-indices:

A patch index is a position in ``omega.patches``, which is sorted by name, not
a position in the list given to ``Domain.join``.  The two orders differ as soon
as the names do not sort like the list, e.g. ``P10`` comes before ``P2``.  A
mapped patch sorts by its mapped name, e.g. ``F2(A)``, so the order of the
logical domain's patches can differ as well.
``omega.patch_index`` returns the position of a patch, given by its interior,
by a single-patch domain or by one of its boundaries; for a mapped domain, the
logical patch is also accepted.  Per-patch data, such as the number of cells,
is best keyed by the patch name or ordered through ``omega.patch_index``.

Joining faces also identifies their corners and edges.  SymPDE computes this
transitively: if an interface identifies a corner of A with a corner of B and
another identifies that B corner with a corner of C, all three belong to one
vertex.  For each interface, the corners and edges of its minus face are
mapped to the plus face with ``interface.axis_map``, and the identified
corners and edges are merged.  This supports, for example, three or more 2D patches meeting at
one vertex, 3D patches meeting at one edge, and 3D faces with permuted axes.

``omega.vertices`` and ``omega.edges`` contain every vertex and edge, shared
or not, and record whether it lies on the exterior boundary.  A patch-local corner is a
tuple of ``0`` (lower end) and ``1`` (upper end) for every axis; a
patch-local edge has ``None`` for the axis along the edge.  An edge where
several patches meet has one incidence per patch, for example the central
edge of ``build_three_patch_shared_edge``.  The ``direction`` of an edge
incidence is ``+1`` or ``-1``, relative to the first incidence of the edge,
and fixes the sign of the tangential components shared along the edge.

The incidences of a vertex or an edge may contain the same patch more than
once, when a patch is glued to itself: both ends of the self-connected square
are one vertex with two corners of the same patch, and the eight corners of a
cube whose opposite faces are all identified are a single vertex.  The patch
index alone is therefore not a key for an incidence: key the corners by
``(incidence.patch_index, incidence.logical_corner)`` and the edges by
``(incidence.patch_index, incidence.logical_edge)``.  ``patch_indices`` lists
the incident patches without duplicates.

The reverse lookups return the global entity that a patch-local corner, edge
or side belongs to:

.. code-block:: python

   vertex = omega.vertex_of(patch_index, (0, 1))         # TopologyVertex
   edge, direction = omega.edge_of(patch_index, (None, 0, 1))  # 3D only
   entity = omega.side_of(patch_index, axis, ext)

``edge_of`` also returns the direction of the patch edge relative to the first
incidence of the edge, and ``side_of`` returns the ``IndexedInterface`` of
which the side is the minus or the plus side, or the ``PatchSide`` of
``omega.indexed_boundary_sides`` equal to the side.

``side_of`` does not tell which side of the interface the given side is, but
``map_point`` and ``map_component`` map from the minus to the plus side, and
from the plus to the minus side only with ``inverse=True``.  Compare the
interface sides with the given side to choose the direction:

.. code-block:: python

   from sympde.topology.incidence import IndexedInterface, PatchSide

   side = PatchSide(patch_index, axis, ext)
   entity = omega.side_of(patch_index, axis, ext)
   if isinstance(entity, IndexedInterface):
       inverse = entity.plus == side
       image = entity.map_point(eta, inverse=inverse)

Compare the whole ``PatchSide``, not only the patch indices: both sides of a
self-interface belong to the same patch.  Compare with ``==``, since
``omega.indexed_interfaces`` builds new objects on every access.

The faces, edges and vertices of the patches are best sorted by their
codimension.  The faces (codimension 1) are glued in pairs by the interfaces,
so that every face is a boundary side or a side of one interface.  The edges
and vertices of higher codimension are glued transitively, through chains of
interfaces, and any number of patches may meet at them:

====================  ============================  ============================
                      2D                            3D
====================  ============================  ============================
codimension 1         ``indexed_interfaces``        ``indexed_interfaces``
                      and                           and
                      ``indexed_boundary_sides``    ``indexed_boundary_sides``
codimension 2         ``vertices``                  ``edges``
codimension 3                                       ``vertices``
====================  ============================  ============================

In 2D, the edges of the patches are their sides, so that ``omega.edges`` is
only defined in 3D.

Orientability and handedness
============================

The handedness of an interface, ``interface.handedness``, is the determinant
of its ``permutation_matrix``: ``-1`` if going from the minus to the plus
patch reflects the logical axes.  A domain is orientable if every patch can be
given a sign ``s`` with ``s[plus] == s[minus] * interface.handedness`` for
every interface.  ``omega.patch_handedness`` returns these signs, in the order
of ``omega.patches``, with ``+1`` for the first patch of every connected
component, or ``None`` if the domain is not orientable.  ``omega.is_orientable``
tells whether they exist.  A self-interface or a cycle of interfaces with a
handedness product of ``-1`` makes a domain non-orientable, like the square
whose opposite sides are identified with reversed directions, a Möbius strip:

.. code-block:: python

   from sympde.api import Domain, Square

   cylinder = Domain.join([Square('P')], [((0, 0, -1), (0, 0, +1), +1)], 'cylinder')
   moebius = Domain.join([Square('P')], [((0, 0, -1), (0, 0, +1), -1)], 'moebius')
   assert cylinder.patch_handedness == (1,)
   assert not moebius.is_orientable

The patches of a mapped domain may be left-handed, with a negative Jacobian
determinant, and different patches may have different handedness: the pull-backs
use the signed determinant, so that the handedness of the patches cancels in
the relations of ``map_component``.  Codes that evaluate the pull-backs or
push-forwards numerically must use the signed determinant as well, not its
absolute value: otherwise their H(div) and L2 fields change sign on the
left-handed patches, and the logical derivatives no longer commute with the
pull-backs there.  If the mappings have ``ldim == pdim`` and
match on the interfaces, the signs of their Jacobian determinants follow
``omega.patch_handedness``, up to one sign per connected component.  Hence such
a domain is orientable, and a non-orientable domain with ``ldim == pdim``
cannot be realized geometrically.  SymPDE does not reject non-orientable
domains, which are valid topologies and can be realized as surfaces with
``pdim > ldim``, but discretizations of oriented quantities, such as
H(div) fields, should check ``omega.is_orientable``.

Inspecting and plotting 2D and 3D topology
==========================================

The plotting utilities turn the symbolic connectivity into a textual summary
or an annotated figure.  No mesh or Psydac discretization is created:

.. code-block:: python

   from sympde.api import plot_domain, print_topology

   print_topology(omega)

   figure = plot_domain(
       omega,
       draw=False,
       refinement=60,
       isolines=True,
       topology=True,
       vertex_labels=True,
   )
   figure.savefig('omega-topology.png', dpi=180, bbox_inches='tight')

In a 2D annotated topology plot, each side of an interface is drawn slightly
inside its own patch: the minus side solid, the plus side dashed, in a colour
shared by both sides. The arrow of the minus side points along its increasing
tangential coordinate, and the arrow of the plus side shows where that
coordinate goes on the plus side: it points against the plus side's own
coordinate for a reversing interface, such as the twisted strip. If identified sides are separated in the drawing, they are labelled
``I0-`` and ``I0+`` and a dotted curve connects their midpoints; this makes
cut-open periodic or quotient topologies visible without moving the patches.
The exterior boundary is drawn in black, and the vertices are marked white on
the boundary and black in the interior. Patches get their own colour from a
colour-blind safe palette, or, when there are more patches than colours,
neighbouring patches get different colours.

The 3D view is intentionally lighter. It draws the exterior patch faces as
translucent surfaces, fills the minus face of every interface in the
interface colour, and places arrows along the two tangential coordinates of the
minus face, solid, and along their images on the plus face, dashed. All arrows
are labelled with the coordinates of the minus face, so the arrows of the two
faces coincide when the declared orientation matches the geometry. The result is
intended for connectivity inspection rather than publication-quality
rendering of a complex volume decomposition. :func:`print_topology` reports
the same topology as text, including the signed ``axis_map`` of every
interface.

Complete-vertex inspection and annotated plotting support 2D and 3D domains
whose physical dimension equals their logical dimension. The ordinary
geometric ``plot_domain`` paths remain available when ``topology=False``.

Selecting patch subdomains
==========================

``domain.get_subdomain(names)`` returns the topology induced by the requested
patch names.  An interface is retained when both of its sides belong to the
selection.  This includes repeated interfaces and interfaces from a patch to
itself.  When exactly one side is selected, that side becomes part of the new
exterior boundary.

For mapped patches, the returned domain receives the corresponding patch
mapping or ``MultiPatchMapping`` and a logical subdomain with matching
connectivity.  Interface objects and their names are retained, so orientation,
``axis_map``, ``InterfaceMapping``, and logical-interface identity are not
reconstructed or lost.

``Domain.join`` accepts atomic patch domains without existing connectivity.
Use ``get_subdomain`` to select from an existing joined domain; nested joined
domains are not implicitly flattened by another call to ``Domain.join``.

Exterior boundary construction
==============================

``Domain.join`` starts from every boundary face of every patch and removes all
faces used as an interface side.  The remaining faces form ``domain.boundary``.
Consequently a weak form integrated on ``domain.boundary`` sees only the
exterior boundary, not internal seams.

The join operation does not infer connectivity by comparing physical
coordinates.  Every interface must be declared.  Conversely, a declared face
is removed from the exterior boundary even if its two physical mappings do not
actually coincide.

What SymPDE validates
=====================

``Domain.join`` validates the structural contract:

* ``patches`` and ``connectivity`` have the expected container types;
* every input to ``Domain.join`` is an atomic, unconnected patch domain;
* patch objects, interior names, and serialized logical names are unique;
* all patch objects have a common logical dimension and a common physical
  dimension;
* either all patches or none have a mapping;
* patch indices are in range and patch objects belong to ``patches``;
* axes are valid and extremities are ``-1`` or ``+1``;
* every face is part of at most one interface, and no face is joined with
  itself;
* every interface has an explicit dimension-appropriate orientation; and
* every orientation flag and sign belongs to ``{-1, +1}``.

Axes, extremities, and orientation flags must be integer values.  Floating
point values are rejected even when they are numerically equal to an integer,
and booleans are not interpreted as ``0`` or ``1``.

It does *not* establish geometric or discretization compatibility.  The caller
is responsible for ensuring that:

* the mapped physical faces coincide to the desired tolerance;
* patch maps are regular and have the intended physical dimension;
* the face parameterizations satisfy the declared orientation; and
* later discrete trace meshes and spaces meet the requirements of the chosen
  Psydac operator.

This separation permits general quotient topologies, repeated patch-pair
interfaces, self-identifications, cross-axis gluing, reversed coordinates, and
3D face-axis permutations without baking a mesh policy into the symbolic
geometry.

Migration from the previous multipatch API
==========================================

The explicit orientation contract removes compatibility paths whose meaning
was ambiguous for cross-axis or three-dimensional interfaces.  Existing
multipatch callers should apply the following replacements:

.. list-table::
   :header-rows: 1

   * - Previous API or data
     - Current replacement
   * - ``Boundary.join(other, ornt=...)``
     - ``Boundary.join(other, orientation)``
   * - ``Interface(..., ornt=...)``
     - ``Interface(..., orientation)``
   * - ``interface.ornt``
     - ``interface.orientation``
   * - ``interface.axis``
     - ``interface.minus.axis`` and ``interface.plus.axis``
   * - ``Edge``
     - ``Boundary``
   * - interface dictionaries
     - ``(minus, plus, orientation[, name])`` tuples
   * - omitted interface orientation
     - an explicit dimension-appropriate orientation
   * - ``sympde.utilities.utils.plot_domain``
     - ``sympde.api.plot_domain``

The topology file-format migration is described in `Serialization`_.  In
particular, legacy interface entries without an explicit orientation are not
loaded implicitly.

Serialization
=============

``domain.todict()`` contains the interior, exterior boundary, and connectivity.
``domain.export('topology.h5')`` writes this dictionary as ``topology.yml`` in
an HDF5 file. The exterior boundary is always represented as a list: an empty
list for a fully closed domain, a one-element list for one boundary side, and a
longer list otherwise. The reader also accepts the historical single-side
dictionary representation.

Every serialized interface contains three entries: its minus side, plus side,
and explicit orientation. Its connectivity dictionary key is the interface
name and is preserved when the file is loaded. For example:

.. code-block:: yaml

   connectivity:
     A|B:
       - {axis: '0', ext: '1', name: \Gamma_2, patch: A, mapping: None}
       - {axis: '1', ext: '-1', name: \Gamma_3, patch: B, mapping: None}
       - [-1, 1, -1]

Load topology with ``Domain.from_file(filename)``.  Files written by the old
orientation-less format are deliberately rejected: assigning an implicit
orientation would be ambiguous and could silently change the topology.  Such
files must be regenerated or migrated. Files containing the experimental
``permutation``/``directions`` orientation mapping are likewise obsolete;
current files store the same compact values accepted by ``Domain.join``.
The loader derives the exterior boundary from the connectivity and rejects a
file when that result disagrees with boundary metadata that is present. Missing
or null legacy metadata is treated as unavailable and replaced by the derived
boundary.

A domain whose patches are ``InteriorDomain`` objects without a ``dtype`` has
no parametric box from which to derive its boundary. The loader restores its
exterior boundaries and interfaces as they were stored instead, including
their names and any boundary without an axis or extremity. Such patches are
only supported without a mapping.

SymPDE's ``Domain.export`` stores symbolic topology only.  A Psydac geometry
file additionally stores spline or NURBS knots, control points, weights, and
parallelizable mapping data; see Psydac's multipatch discretization tutorial.

Current scope
=============

The symbolic representation covers the following independently:

* 1D endpoint, 2D edge, and 3D face connections;
* unequal normal-axis indices on the two patches;
* all two 2D and all eight 3D face orientations;
* several interfaces between the same two patches;
* interfaces from a patch to itself; and
* arbitrary transitive corner incidence generated by those faces.

That is the scope of the *topology model*.  A downstream consumer may support
only a subset.  Psydac's standard variational and parallel interface paths
support signed cross-axis orientations for matching traces, while conforming
projectors and nested unequal trace couplings retain additional restrictions.
Those restrictions belong to Psydac and should not be encoded as assumptions
in a SymPDE domain.
