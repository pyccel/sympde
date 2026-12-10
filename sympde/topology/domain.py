# coding: utf-8
from __future__ import annotations

import os

from collections import OrderedDict
from typing import Union as TypeUnion, Optional, List, Iterable, TYPE_CHECKING
# Union clashes with core.basic.Union

from sympy import Integer
from sympy.core.singleton import Singleton
from sympy.core import Basic, symbols
from sympy.core.containers import Tuple
from sympy.tensor import IndexedBase, Indexed
from sympy.core import Add
from sympy.core.expr import AtomicExpr
from sympy.utilities.iterables import is_sequence

from sympde.core.basic import (
    CalculusFunction,
    new_basic,
    restore_container_argument,
    restore_int_argument,
    restore_optional_argument,
    restore_string_argument,
)
from .basic            import BasicDomain, InteriorDomain, Boundary, Union, Connectivity
from .basic            import Interval, Interface
from .basic            import ProductDomain
from .basic            import _as_integer
from .incidence        import collect_edges, collect_vertices, orient_patches
from .incidence        import index_boundary_sides, index_interfaces

# TODO fix circular dependency between domain and mapping
if TYPE_CHECKING:
    from sympde.topology.mapping import Mapping

iterable_types = (tuple, list, Tuple, Union)

#==============================================================================
def _serialized_integer(value, name):
    """Read legacy decimal strings without accepting numeric floats."""
    if isinstance(value, str):
        try:
            return int(value)
        except ValueError as error:
            raise TypeError(f'{name} must be an integer') from error
    return _as_integer(value, name)

#==============================================================================
def _describe_sequence(obj):
    """Describe an object for the errors of Domain.join: its type, and its
    length if it is a tuple or a list."""
    if isinstance(obj, (tuple, list)):
        return f'a {type(obj).__name__} of length {len(obj)}'
    return f'an object of type {type(obj).__name__}'

#==============================================================================
class Domain(BasicDomain):
    """
    Represents an undefined domain.
    A domain is defined by at least one interior domain and possible boundaries.
    A domain without a boundary is either infinite or periodic.
    Instead of interior domains, only a dimension can be given, in which case
    a single interior domain with the name of the domain is created.
    Multi-patch domains additionally carry a connectivity, which describes the
    interfaces between their patches.
    """
    # Topology data and lookups, computed when they are first needed: the
    # indexed interfaces, the patch handedness, the vertices and edges, and
    # the lookups from patches and patch-local corners, edges and sides
    _indexed_interfaces = None
    _patch_handedness   = None
    _vertices           = None
    _edges              = None
    _patch_lookup       = None
    _vertex_lookup      = None
    _edge_lookup        = None
    _side_lookup        = None

    def __new__(cls, name : str,
            interiors : TypeUnion[Iterable[InteriorDomain], InteriorDomain, None] = None,
            boundaries : TypeUnion[Iterable[Boundary], Boundary, None] = None,
            mapping : Optional[Mapping] = None,
            logical_domain : Optional[Domain] = None,
            connectivity : TypeUnion[Connectivity, Iterable[Interface], None] = None,
            *, ldim : Optional[int] = None):
        """
        Either interiors or ldim must be given. The mapping and the
        logical_domain must be given together, or not at all.

        The positional arguments follow the order of `self.args`, so that
        `domain.func(*domain.args)` reconstructs the domain.

        Parameters
        ----------
        name : str
            Name of the domain
        interiors : Iterable[InteriorDomain], Union, InteriorDomain or None, optional
            Interior domains. Nested iterables are flattened by one level.
        boundaries : Iterable[Boundary], Union, Boundary or None, optional
            The boundaries of the domain
        mapping : Mapping or None, optional
            Maps the logical domain to the physical domain
        logical_domain : Domain or None, optional
            Logical domain that is mapped to the physical domain
        connectivity : Connectivity, Iterable[Interface] or None, optional
            Interfaces of the domain, either as a Connectivity object or as an
            iterable of Interface objects
        ldim : int, optional
            Dimension of the domain. Only used to create a single interior
            domain if interiors is not given; otherwise the dimension is taken
            from the interiors.
        """
        name = restore_string_argument(name)
        boundaries = restore_optional_argument(boundaries)
        mapping = restore_optional_argument(mapping)
        logical_domain = restore_optional_argument(logical_domain)
        connectivity = restore_container_argument(connectivity)
        ldim = restore_int_argument(ldim)

        if not isinstance(name, str):
            raise TypeError('> name must be a string')

        if interiors is None and ldim is None:
            raise ValueError('> either interiors or ldim must be given')

        if not( interiors is None ):
            if not isinstance( interiors, (*iterable_types, InteriorDomain)):
                raise TypeError('> Expecting an iterable or a InteriorDomain')

            if isinstance( interiors, InteriorDomain ):
                interiors = [interiors]

            else:
                new_interiors = []
                for i in interiors:
                    if isinstance(i , iterable_types):
                        new_interiors += list(i)
                    else:
                        new_interiors.append(i)

                interiors = new_interiors

                if not all([isinstance(i, InteriorDomain) for i in interiors]):
                    raise TypeError('> all interiors must be of type InteriorDomain')

            interiors = Tuple(*interiors)

        if not( boundaries is None ):
            if not isinstance( boundaries, (*iterable_types, Boundary)):
                raise TypeError('> Expecting an iterable or a Boundary')

            if isinstance( boundaries, Boundary ):
                boundaries = [boundaries]

            else:
                if not all([isinstance(i, Boundary) for i in boundaries]):
                    raise TypeError('> all boundaries must be of type Boundary')

        else:
            boundaries = []

        boundaries = Tuple(*boundaries)

        if connectivity is None:
            connectivity = Connectivity()

        elif not isinstance( connectivity, Connectivity ):
            if not isinstance( connectivity, iterable_types ):
                raise TypeError('> Expecting a Connectivity or an iterable of Interface')

            if not all([isinstance(i, Interface) for i in connectivity]):
                raise TypeError('> all interfaces must be of type Interface')

            names = [str(i.name) for i in connectivity]
            if len(names) != len(set(names)):
                raise ValueError('> interface names must be unique')
            connectivity = Connectivity(dict(zip(names, connectivity)))

        # Order the interfaces by name, so that the domain does not depend on
        # the order in which they are given
        connectivity = Connectivity(dict(sorted(connectivity.items())))

        # TODO check that patches appearing in connectivity are in interiors

        if interiors is None and ldim:
            interiors = [InteriorDomain(name, ldim=ldim)]

        if len(interiors) == 0 and ldim is None:
            raise TypeError('No interior domain found')

        # All patches must have the same physical dimension (#140)
        pdims = {i.pdim for i in interiors}
        if len(pdims) > 1:
            raise ValueError(
                'all interiors must have the same physical dimension, '
                f'got {sorted(pdims)}')
        pdim = pdims.pop() if pdims else ldim

        if len(interiors) == 1:
            dtype = interiors[0].dtype
            ldim   = interiors[0].ldim
            interiors = Union(*interiors)
        else:
            ldim   = interiors[0].ldim
            interiors = Union(*interiors)
            dtype = [i.dtype for i in interiors]

        assert mapping is None and logical_domain is None or \
        mapping is not None and logical_domain  is not None

        boundaries = Union(*boundaries)

        obj = new_basic(cls, name, interiors, boundaries, mapping,
                         logical_domain, tuple(connectivity.values()))
        obj._connectivity   = connectivity
        obj._dtype          = dtype
        obj._ldim           = ldim
        obj._pdim           = pdim
        obj._logical_domain = logical_domain
        return obj

    @property
    def name(self) -> str:
        return self.args[0].name

    @property
    def interior(self) -> TypeUnion[Union, InteriorDomain]:
        """Either a Union object containing the interiors or just the interior 
        domain if there is only one"""
        return self.args[1]

    @property
    def boundary(self) -> TypeUnion[Union, Boundary]:
        """Either a Union object containing the boundaries or just a boundary 
        if there is only one"""
        return restore_optional_argument(self.args[2])

    @property
    def mapping(self) -> Optional[Mapping]:
        """The mapping that maps the logical domain to the physical domain"""
        return restore_optional_argument(self.args[3])

    @property
    def patches(self) -> tuple:
        """The patches (interior domains) as a tuple.

        Unlike the symbolic :attr:`interior`, which is a ``Union`` of several
        patches or a single patch, this is always a tuple. For a single-patch
        domain it contains exactly that domain's interior.

        The patches are sorted by name, whatever order they were given in to
        :meth:`join`; a mapped patch sorts by its mapped name, e.g.
        ``F(A)``. All patch indices of the domain are positions in this
        tuple.
        """
        if isinstance(self.interior, InteriorDomain):
            return (self.interior,)
        return self.interior.as_tuple()

    @property
    def mappings(self) -> OrderedDict:
        return OrderedDict([(P.logical_domain, P.mapping)
                           for P in self.patches])

    @property
    def logical_domain(self) -> Domain:
        """The domain is the image of the logical_domain under the mapping"""
        return self._logical_domain

    @property
    def interface_map(self) -> Connectivity:
        """Interfaces keyed by their unique names.

        Unlike the symbolic :attr:`interfaces` property, this view always has
        mapping semantics, including when the domain has zero or one interface.
        The mapping is read-only and ordered by name.
        """
        return self._connectivity

    @property
    def indexed_interfaces(self):
        """Interfaces with patch indices instead of SymPy objects, keyed by
        their names.

        Each value is an :class:`~sympde.topology.incidence.IndexedInterface`
        with the name, the two sides as (patch index, axis, extremity), the
        orientation and the axis map of the interface. The mapping is
        read-only and ordered by name, like :attr:`interface_map`.
        """
        if self._indexed_interfaces is None:
            self._indexed_interfaces = index_interfaces(self)
        return self._indexed_interfaces

    def patch_index(self, patch) -> int:
        """Return the position in :attr:`patches` of a patch.

        Parameters
        ----------
        patch : InteriorDomain, Domain or Boundary
            A patch of this domain, given by its interior, by a single-patch
            domain, or by one of its boundaries. For a mapped domain, the
            logical patch is also accepted.

        Returns
        -------
        int
            The index of the patch.
        """
        if isinstance(patch, Interface):
            raise TypeError(
                'an interface has two patches; use interface.minus or '
                'interface.plus')
        if isinstance(patch, Boundary):
            patch = patch.domain
        elif isinstance(patch, Domain):
            if len(patch.patches) != 1:
                raise TypeError('expected a single patch, not a multipatch domain')
            patch = patch.patches[0]

        # A logical patch is matched through the logical domain of each mapped
        # patch, not by its position in logical_domain.patches: both tuples
        # are sorted by name, and the mapped names can sort differently.
        if self._patch_lookup is None:
            lookup = {}
            for index, candidate in enumerate(self.patches):
                lookup[candidate] = index
                if self.logical_domain is not None:
                    lookup[candidate.logical_domain] = index
            self._patch_lookup = lookup
        try:
            return self._patch_lookup[patch]
        except (KeyError, TypeError):
            raise ValueError(
                f'{patch} is not a patch of the domain {self.name}') from None

    @property
    def boundary_sides(self) -> tuple:
        """Exterior boundary sides as a stable tuple."""
        boundary = self.boundary
        if boundary is None:
            return ()
        if isinstance(boundary, Boundary):
            return (boundary,)
        return boundary.as_tuple()

    @property
    def indexed_boundary_sides(self) -> tuple:
        """Exterior boundary sides with patch indices instead of SymPy
        objects.

        Each side is a :class:`~sympde.topology.incidence.PatchSide` with the
        patch index, the normal axis and the extremity of the face, in the
        order of :attr:`boundary_sides`.
        """
        return index_boundary_sides(self)

    @property
    def ldim(self) -> int:
        """Logical dimension of the domain."""
        return self._ldim

    @property
    def pdim(self) -> int:
        """Physical dimension of the domain: the common physical dimension
        of its patches, which equals :attr:`ldim` without a mapping."""
        return self._pdim

    @property
    def dtype(self) -> dict:
        """Dictionary containing information about domain"""
        return self._dtype

    @property
    def interfaces(self) -> TypeUnion[Union, Interface, None]:
        """
        Union of the interfaces

        The Union constructor is applied to the interfaces. If there is only 
        one interface it returns the interface object and None if there is no 
        interface.
        """
        return self._connectivity.interfaces

    @property
    def patch_handedness(self):
        """Relative handedness of the patches, or None if the domain is not
        orientable.

        A tuple with one sign per patch, in the order of :attr:`patches`,
        such that ``s[plus] == s[minus] * interface.handedness`` for every
        interface; the first patch of every connected component has the
        sign +1. If the patches have mappings with ``ldim == pdim``, which
        match on the interfaces, the signs of their Jacobian determinants
        follow these relative signs. Such a domain is always orientable, so
        that a non-orientable domain with ``ldim == pdim`` cannot be realized
        geometrically. See
        :func:`~sympde.topology.incidence.orient_patches`.
        """
        if self._patch_handedness is None:
            # orient_patches returns None for a non-orientable domain, which
            # is cached as False
            self._patch_handedness = orient_patches(self) or False
        return self._patch_handedness or None

    @property
    def is_orientable(self) -> bool:
        """Whether the patches can be given handedness signs that are
        consistent across all interfaces, see :attr:`patch_handedness`.

        A self-interface or a cycle of interfaces whose handedness product is
        -1, like a Möbius strip, makes a domain non-orientable.
        """
        return self.patch_handedness is not None

    @property
    def vertices(self) -> tuple:
        """All vertices of the domain, as plain data with patch indices.

        Each vertex is a :class:`~sympde.topology.incidence.TopologyVertex`,
        which lists the corners of the patches identified with it through the
        interfaces, and tells whether it lies on the exterior boundary.
        """
        if self._vertices is None:
            self._vertices = collect_vertices(self)
        return self._vertices

    @property
    def edges(self) -> tuple:
        """All edges of a 3D domain, as plain data with patch indices.

        Each edge is a :class:`~sympde.topology.incidence.TopologyEdge`,
        which lists the edges of the patches identified with it through the
        interfaces, with their directions, and tells whether it lies on the
        exterior boundary. In 2D, the edges of the patches are their sides,
        given by :attr:`indexed_interfaces` and :attr:`indexed_boundary_sides`,
        so that this property raises a ``ValueError``.
        """
        if self._edges is None:
            self._edges = collect_edges(self)
        return self._edges

    def vertex_of(self, patch_index, corner):
        """Return the vertex of the domain that a corner of a patch belongs to.

        Parameters
        ----------
        patch_index : int
            Position of the patch in :attr:`patches`.

        corner : tuple[int, ...]
            Corner of the parametric box of the patch: 0 (lower end) or 1
            (upper end) for every axis.

        Returns
        -------
        TopologyVertex
            The element of :attr:`vertices` with the incidence
            ``(patch_index, corner)``.
        """
        if self._vertex_lookup is None:
            self._vertex_lookup = {
                (incidence.patch_index, incidence.logical_corner): vertex
                for vertex in self.vertices
                for incidence in vertex.incidences}
        try:
            return self._vertex_lookup[int(patch_index), tuple(corner)]
        except KeyError:
            raise ValueError(f'{tuple(corner)} is not a corner of the patch '
                             f'{patch_index}') from None

    def edge_of(self, patch_index, logical_edge):
        """Return the edge of a 3D domain that an edge of a patch belongs to.

        Parameters
        ----------
        patch_index : int
            Position of the patch in :attr:`patches`.

        logical_edge : tuple
            Edge of the parametric box of the patch: None for the axis along
            the edge, and 0 (lower end) or 1 (upper end) for the other axes.

        Returns
        -------
        tuple[TopologyEdge, int]
            The element of :attr:`edges` with the incidence
            ``(patch_index, logical_edge)``, and the direction of this
            incidence: +1 if the patch edge has the same direction as the
            first incidence of the edge, and -1 otherwise.
        """
        if self._edge_lookup is None:
            self._edge_lookup = {
                (incidence.patch_index, incidence.logical_edge): (edge, incidence.direction)
                for edge in self.edges
                for incidence in edge.incidences}
        try:
            return self._edge_lookup[int(patch_index), tuple(logical_edge)]
        except KeyError:
            raise ValueError(f'{tuple(logical_edge)} is not an edge of the patch '
                             f'{patch_index}') from None

    def side_of(self, patch_index, axis, ext):
        """Return the interface or the boundary side that a side of a patch
        belongs to.

        Parameters
        ----------
        patch_index : int
            Position of the patch in :attr:`patches`.

        axis : int
            Logical axis normal to the side.

        ext : int
            -1 for the lower side, +1 for the upper side.

        Returns
        -------
        IndexedInterface | PatchSide
            The element of :attr:`indexed_interfaces` of which the side is
            the minus or the plus side, or the element of
            :attr:`indexed_boundary_sides` equal to the side. For an
            interface, ``interface.plus == PatchSide(patch_index, axis, ext)``
            tells whether to pass ``inverse=True`` to its
            :meth:`~sympde.topology.basic.InterfaceTransform.map_point` and
            :meth:`~sympde.topology.basic.InterfaceTransform.map_component`.
        """
        if self._side_lookup is None:
            lookup = {}
            for interface in self.indexed_interfaces.values():
                for side in (interface.minus, interface.plus):
                    lookup[side.patch_index, side.axis, side.ext] = interface
            for side in self.indexed_boundary_sides:
                lookup[side.patch_index, side.axis, side.ext] = side
            self._side_lookup = lookup
        try:
            return self._side_lookup[int(patch_index), int(axis), int(ext)]
        except KeyError:
            raise ValueError(f'(axis={axis}, ext={ext}) is not a side of the '
                             f'patch {patch_index}') from None

    def __len__(self):
        if isinstance(self.interior, InteriorDomain):
            return 1

        elif isinstance(self.interior, Union):
            return len(self.interior)

    @property
    def interior_names(self) -> List[str]:
        if isinstance(self.interior, InteriorDomain):
            return [self.interior.name]

        elif isinstance(self.interior, Union):
            return [i.name for i in self.interior.args]

    def _sympystr(self, printer):
        sstr = printer.doprint
        return '{}'.format(sstr(self.name))

    def get_boundary(self, axis, ext, patch=None):
        """
        Return the exterior boundary at the given extremity of the required axis.

        Parameters
        ----------
        axis : int | None
            Index of the coordinate (0 <= axis < ldim) which has constant value at the boundary.
            In 1D passing `axis=None` is accepted, in which case it is interpreted as 0.
        ext : {-1, +1}
            Extremity identifier:
              * If -1, the boundary is at the minimum value of $x_{axis}$
              * If +1, the boundary is at the maximum value of $x_{axis}$
        patch : InteriorDomain, Domain or Boundary, optional
            The patch of the boundary, in any form accepted by
            :meth:`patch_index`. It is required when several patches of a
            multipatch domain have a boundary side at this axis and
            extremity.

        Returns
        -------
        Boundary (from sympde.topology.basic)
            The domain boundary of interest.
        """
        if axis is None:
            if self.interior.ldim != 1:
                raise ValueError('axis may be None only for a 1D domain')
            axis = 0
        else:
            axis = _as_integer(axis, 'boundary axis')
        ext = _as_integer(ext, 'boundary extremity')

        if not 0 <= axis < self.ldim:
            raise ValueError(
                f'boundary axis must be between 0 and {self.ldim - 1}')
        if ext not in (-1, 1):
            raise ValueError('boundary extremity must be either -1 or 1')

        sides = [side for side in self.boundary_sides
                 if side.axis == axis and side.ext == ext]
        if patch is not None:
            index = self.patch_index(patch)
            sides = [side for side in sides if self.patch_index(side) == index]

        if not sides:
            raise ValueError(f'> could not find boundary with axis {axis} and ext {ext}')
        if len(sides) > 1:
            patches = ', '.join(str(side.domain.name) for side in sides)
            raise ValueError(
                f'several patches have a boundary side with axis {axis} and '
                f'ext {ext} ({patches}); give the patch')
        return sides[0]

    def get_interface(self, patch1, patch2) -> tuple:
        """Return the interfaces that join two patches, in either order.

        Parameters
        ----------
        patch1, patch2 : InteriorDomain, Domain or Boundary
            Patches of this domain, given in any form accepted by
            :meth:`patch_index`. They may be the same patch, for its
            self-interfaces.

        Returns
        -------
        tuple[Interface, ...]
            The interfaces between the two patches, ordered by name. Two
            patches may share several interfaces, or none.
        """
        pair = {self.patch_index(patch1), self.patch_index(patch2)}
        return tuple(
            self.interface_map[name]
            for name, interface in self.indexed_interfaces.items()
            if {interface.minus.patch_index,
                interface.plus.patch_index} == pair)

    def get_interior(self, name):
        """return interior by name."""
        if isinstance(self.interior, Union):
            x = [i for i in self.interior.args if i.name == name]
            if len(x) == 0:
                raise ValueError('> could not find interior {}'.format(name))

            return x[0]

        elif isinstance(self.interior, InteriorDomain):
            if self.interior.name == name:
                return self.interior

            else:
                return None

    def todict(self):
        name         = str(self.name)
        ldim         = str(self.ldim)
        pdim         = str(self.pdim)
        interior     = self.interior.todict()
        boundary     = [side.todict() for side in self.boundary_sides]
        connectivity = self._connectivity.todict()

        dtype = self.dtype
        if dtype is None:
            dtype = 'None'

        d = {'name':         name,
             'ldim':         ldim,
             'pdim':         pdim,
             'dtype':        dtype,
             'interior':     interior,
             'boundary':     boundary,
             'connectivity': connectivity}

        return dict(sorted(d.items()))

    def export( self, filename ):
        import h5py
        import numpy as np
        import yaml

        yml = self.todict()

        # Dump metadata to string in YAML file format
        geo = yaml.safe_dump(data=yml, sort_keys=None)

        # Create HDF5 file (in parallel mode if MPI communicator size > 1)
        with h5py.File(filename, mode='w') as h5:
            # Write geometry metadata as fixed-length array of ASCII characters
            h5['topology.yml'] = np.array(geo, dtype='S')

    @classmethod
    def from_file(cls, filename):
        """
        Read the "topology.yml" portion of an HDF5 geometry file and create a (mapped)
        multipatch domain using the information therein.

        Parameters
        ----------
        filename : str
            Name of the HDF5 geometry file to be read.

        Returns
        -------
        Domain
            Multipatch domain.
        """
        import h5py
        import yaml

        # ... check extension of the file
        _, ext = os.path.splitext(filename)

        if ext != '.h5':
            raise ValueError('> Only h5 files are supported')

        from sympde.topology.mapping import Mapping

        with h5py.File(filename, mode='r') as h5:
            yml = yaml.safe_load(h5['topology.yml'][()])

        if 'dim' in yml:
            raise ValueError(f"'{filename}' was written by an older version of SymPDE:"
                             " replace its 'dim' key with the keys 'ldim' and 'pdim'")

        domain_name    = yml['name']
        ldim           = int(yml['ldim'])
        pdim           = int(yml['pdim'])
        dtype          = yml['dtype']
        d_interior     = yml['interior']
        has_boundary_metadata = (
            'boundary' in yml and yml['boundary'] is not None)
        d_boundary     = yml.get('boundary', [])
        d_connectivity = yml.get('connectivity', {})

        # Boundary metadata was historically cardinality-dependent: a single
        # side was stored as a dictionary and several sides as a list. Accept
        # that representation while making the canonical format always a list.
        if d_boundary is None:
            d_boundary = []
        elif isinstance(d_boundary, dict):
            d_boundary = [d_boundary]
        elif not isinstance(d_boundary, list):
            raise TypeError('boundary topology must be a list or a dictionary')

        if d_connectivity is None:
            d_connectivity = {}
        elif not isinstance(d_connectivity, dict):
            raise TypeError('connectivity topology must be a dictionary')

        if dtype == 'None':
            dtype = None
        if isinstance(d_interior, dict):
            d_interior = [d_interior]
            dtype      = [dtype]
        if dtype is None:
            dtype = [None] * len(d_interior)

        # Patches without a dtype are topological InteriorDomain objects,
        # whose boundaries cannot be derived from a parametric box
        if not any(dtype):
            return cls._from_topological_dict(
                domain_name, ldim, d_interior, d_boundary, d_connectivity)
        if not all(dtype):
            raise ValueError(
                'either all or none of the serialized patches must have a dtype')

        constructors = [globals()[dt['type']] for dt in dtype]
        interiors    = [cs(i['name'], **dt['parameters']) for cs,i,dt in zip(constructors, d_interior, dtype)]
        mappings     = [Mapping(I['mapping'], ldim=ldim, pdim=pdim) if I.get('mapping', "None") != "None" else None for I in d_interior]
        domains      = [mapping(i) if mapping else i for i,mapping in zip(interiors, mappings)]
        patch_index  = {I.name:ind for ind,I in enumerate(interiors)}

        stored_boundary_sides = []
        for boundary_data in d_boundary:
            if not isinstance(boundary_data, dict):
                raise TypeError('each serialized boundary must be a dictionary')
            name = boundary_data['patch']
            axis = _serialized_integer(
                boundary_data['axis'], 'serialized boundary axis')
            ext  = _serialized_integer(
                boundary_data['ext'], 'serialized boundary extremity')
            if name not in patch_index:
                raise ValueError(
                    f'serialized boundary references unknown patch: {name}')
            domains[patch_index[name]].get_boundary(axis=axis, ext=ext)
            stored_boundary_sides.append((str(name), axis, ext))

        if len(stored_boundary_sides) != len(set(stored_boundary_sides)):
            raise ValueError('serialized boundary contains duplicate sides')

        connectivity = []
        for interface_name, interface_data in d_connectivity.items():
            if not isinstance(interface_name, str):
                raise TypeError('serialized interface names must be strings')
            if len(interface_data) != 3:
                raise ValueError(
                    'multipatch topology files must store two interface sides '
                    'and an explicit orientation; regenerate legacy files '
                    'that contain only two interface sides')
            minus, plus, orientation = interface_data

            minus_name = minus['patch']
            minus_axis = _serialized_integer(
                minus['axis'], 'serialized interface axis')
            minus_ext  = _serialized_integer(
                minus['ext'], 'serialized interface extremity')
            if minus_name not in patch_index:
                raise ValueError(
                    f'serialized interface references unknown patch: {minus_name}')
            minus_patch_i = patch_index[minus_name]

            plus_name = plus['patch']
            plus_axis = _serialized_integer(
                plus['axis'], 'serialized interface axis')
            plus_ext  = _serialized_integer(
                plus['ext'], 'serialized interface extremity')
            if plus_name not in patch_index:
                raise ValueError(
                    f'serialized interface references unknown patch: {plus_name}')
            plus_patch_i = patch_index[plus_name]
            interface = ((minus_patch_i, minus_axis, minus_ext),
                         (plus_patch_i, plus_axis, plus_ext), orientation,
                         interface_name)

            connectivity.append(interface)

        if len(domains) == 1 and not connectivity:
            domain = domains[0]
        else:
            domain = Domain.join(domains, connectivity, domain_name)

        derived_boundary_sides = []
        for boundary in domain.boundary_sides:
            boundary_data = boundary.todict()
            derived_boundary_sides.append((
                str(boundary_data['patch']),
                int(boundary_data['axis']),
                int(boundary_data['ext'])))

        if has_boundary_metadata and \
           set(stored_boundary_sides) != set(derived_boundary_sides):
            raise ValueError(
                'serialized boundary does not match the exterior boundary '
                'derived from connectivity')

        return domain

    @classmethod
    def _from_topological_dict(cls, name, ldim, d_interior, d_boundary,
                               d_connectivity):
        """
        Create a domain whose patches are `InteriorDomain` objects without a
        dtype, as read by `from_file`.

        The exterior boundaries cannot be derived from the patches, so they are
        restored as they were stored, with their names, and with their axes
        and extremities when these are known.
        """
        if any(I.get('mapping', 'None') != 'None' for I in d_interior):
            raise NotImplementedError(
                'reading mapped patches without a dtype is not supported')

        interiors = {I['name']: InteriorDomain(I['name'], ldim=ldim)
                     for I in d_interior}

        def boundary(data, kind):
            if not isinstance(data, dict):
                raise TypeError(f'each serialized {kind} side must be a dictionary')
            patch = data['patch']
            if patch not in interiors:
                raise ValueError(
                    f'serialized {kind} references unknown patch: {patch}')

            def optional_integer(key, label):
                value = data[key]
                if value in (None, 'None'):
                    return None
                return _serialized_integer(value, f'serialized {kind} {label}')

            axis = optional_integer('axis', 'axis')
            ext  = optional_integer('ext', 'extremity')
            return Boundary(data['name'], interiors[patch], axis=axis, ext=ext)

        boundaries = [boundary(data, 'boundary') for data in d_boundary]

        interfaces = []
        for interface_name, interface_data in d_connectivity.items():
            if not isinstance(interface_name, str):
                raise TypeError('serialized interface names must be strings')
            if len(interface_data) != 3:
                raise ValueError(
                    'multipatch topology files must store two interface sides '
                    'and an explicit orientation; regenerate legacy files '
                    'that contain only two interface sides')
            minus, plus, orientation = interface_data
            if isinstance(orientation, list):
                orientation = tuple(orientation)
            interfaces.append(Interface(
                interface_name, boundary(minus, 'interface'),
                boundary(plus, 'interface'), orientation))

        return Domain(name, interiors=list(interiors.values()),
                      boundaries=boundaries, connectivity=interfaces)

    @classmethod
    def join(cls, patches, connectivity=None, name=None, *, interfaces=None):
        """
        Create a domain by joining one or more patches in 1D, 2D, or 3D.

        A single patch is returned unchanged when ``connectivity`` is empty.
        With non-empty connectivity, its distinct boundaries may be joined to
        create self-interfaces such as periodic identifications.

        Parameters
        ----------
        patches : sequence of Domain
            Ordered non-empty collection of atomic, unconnected patches. All
            patches must have the same logical dimension and the same
            physical dimension, which is the logical dimension for a patch
            without a mapping. Either all patches or none have a mapping.
            An integer patch in `connectivity` is a position in this
            sequence. The returned domain does not keep this order: its
            :attr:`patches` are sorted by name, and all patch indices of the
            domain (:meth:`patch_index`, :attr:`indexed_interfaces`,
            :meth:`side_of`, ...) are positions in that tuple. Use
            :meth:`patch_index` to find the index of a given patch.
            Patch objects, interior names, and serialized logical names must be
            unique. Joined multipatch domains must be flattened before being
            passed to this method.

        connectivity : sequence, optional
            Interface descriptions. Each description is the tuple
            `(minus, plus, orientation)` or
            `(minus, plus, orientation, name)`. The optional name is
            preserved exactly and must be unique among all interfaces.
            A face may be part of at most one interface, and an interface
            cannot join a face with itself.
            If both this argument and `interfaces` are omitted, the
            connectivity is empty.

            Each side is `(patch, axis, ext)`. `patch` is either a patch
            object, its logical patch if the patches are mapped, or its
            integer position in `patches`. `axis` is the
            zero-based logical axis normal to the face. `ext=-1` selects the
            lower-coordinate face and `ext=+1` the upper-coordinate face.

            `minus` and `plus` define the direction in which orientation
            is read. In 1D, orientation is `None`. In 2D, it is `+1` or
            `-1`. In 3D, it is `(flag, sign1, sign2)` as documented by
            :class:`Interface`.

        interfaces : sequence, optional
            Keyword alias for `connectivity`.  Provide exactly one of
            `connectivity` and `interfaces`.

        name : str
            Name of the domain.

        Returns
        -------
        Domain
            Multipatch domain.

        Notes
        -----
        The compact orientation convention follows the convention used by
        GeoPDEs; see its `multipatch geometry specification
        <https://github.com/rafavzqz/geopdes/blob/master/geopdes/doc/geo_specs_mp_v21.txt#L193-L237>`_
        and T. Dokken, E. Quak, V. Skytt, *Requirements from Isogeometric
        Analysis for Changes in Product Design Ontologies* (2010).

        Connectivity is symbolic. This method does not infer interfaces from
        physical coordinates or verify that mapped faces coincide. It also
        does not impose a mesh, spline space, or trace-coupling policy.

        Examples
        --------
        A four-patch 2D connectivity may reference patch objects directly:

        >>> from sympde.api import Cube, Domain, Square
        >>> patches = [Square(f'P{i}') for i in range(4)]
        >>> connectivity = [
        ...     ((patches[0], 0, -1), (patches[1], 0, +1), +1),
        ...     ((patches[1], 1, -1), (patches[3], 1, +1), -1),
        ...     ((patches[0], 1, -1), (patches[2], 1, +1), +1),
        ...     ((patches[2], 0, -1), (patches[3], 0, +1), -1),
        ... ]
        >>> omega = Domain.join(patches, connectivity, name='Omega')

        The equivalent connectivity may use positions in ``patches``:

        >>> connectivity = [
        ...     ((0, 0, -1), (1, 0, +1), +1),
        ...     ((1, 1, -1), (3, 1, +1), -1),
        ...     ((0, 1, -1), (2, 1, +1), +1),
        ...     ((2, 0, -1), (3, 0, +1), -1),
        ... ]
        >>> omega = Domain.join(patches, connectivity, name='Omega')

        A tuple also describes a cross-axis 3D interface:

        >>> A = Cube('A')
        >>> B = Cube('B')
        >>> omega = Domain.join(
        ...     patches=[A, B],
        ...     interfaces=[(
        ...         (A, 0, +1),
        ...         (B, 1, -1),
        ...         (-1, +1, -1),
        ...     )],
        ...     name='Omega3D',
        ... )
        >>> interface, = omega.interface_map.values()
        >>> interface.axis_map
        ((1, 2, 1), (2, 0, -1))
        """
        if not isinstance(patches, (tuple, list)):
            raise TypeError('patches must be a list or tuple')
        if not patches or not all(isinstance(patch, Domain) for patch in patches):
            raise TypeError('patches must contain Domain objects')

        if len({id(patch) for patch in patches}) != len(patches):
            raise ValueError('patches must not contain the same object twice')

        if any(not isinstance(patch.interior, InteriorDomain) or
               patch.interface_map for patch in patches):
            raise ValueError(
                'Domain.join expects atomic patch domains without existing '
                'connectivity; flatten joined domains before joining them')

        patch_names = [str(patch.interior.name) for patch in patches]
        if len(set(patch_names)) != len(patch_names):
            raise ValueError('patch interior names must be unique')

        serialized_patch_names = [
            str(patch.interior.logical_domain.name)
            if patch.interior.logical_domain is not None
            else str(patch.interior.name)
            for patch in patches
        ]
        if len(set(serialized_patch_names)) != len(serialized_patch_names):
            raise ValueError(
                'logical patch names used for serialization must be unique')

        if interfaces is not None:
            if connectivity is not None:
                raise TypeError(
                    'provide either connectivity or interfaces, not both')
            connectivity = interfaces
        elif connectivity is None:
            connectivity = ()
        if not isinstance(connectivity, (tuple, list)):
            raise TypeError('connectivity/interfaces must be a list or tuple')
        if not isinstance(name, str):
            raise TypeError('name must be a string')

        if len(patches) == 1 and not connectivity:
            # Preserve the original single-patch domain when there is no
            # topology to add. A non-empty connectivity may contain a
            # self-interface and must follow the normal joining path.
            return patches[0]

        if not all(p.ldim == patches[0].ldim for p in patches):
            raise ValueError('all patches must have the same logical dimension')
        if len({p.pdim for p in patches}) > 1:
            raise ValueError('all patches must have the same physical dimension')
        if len({p.mapping is None for p in patches}) > 1:
            raise ValueError('either all patches or none must have a mapping')
        ldim = int(patches[0].ldim)

        normalized_connectivity = []
        explicit_interface_names = set()
        for interface_data in connectivity:
            if not isinstance(interface_data, tuple) or \
               len(interface_data) not in (3, 4):
                raise TypeError(
                    'an interface must be the tuple '
                    '(minus, plus, orientation) or '
                    '(minus, plus, orientation, name), not '
                    f'{_describe_sequence(interface_data)}')

            minus_spec, plus_spec, orientation = interface_data[:3]
            interface_name = (
                interface_data[3] if len(interface_data) == 4 else None)
            if interface_name is not None:
                if not isinstance(interface_name, str):
                    raise TypeError('an explicit interface name must be a string')
                if not interface_name:
                    raise ValueError('an explicit interface name cannot be empty')
                if interface_name in explicit_interface_names:
                    raise ValueError(
                        f'duplicate explicit interface name: {interface_name}')
                explicit_interface_names.add(interface_name)

            normalized_connectivity.append(
                (minus_spec, plus_spec, orientation, interface_name))

        from sympde.topology.mapping import MultiPatchMapping
        # ... connectivity
        interfaces = {}
        boundaries = []
        # Reserve every explicit name before allocating generated ones. This
        # makes explicit identity independent of the interface input order.
        interface_names = set(explicit_interface_names)

        def get_unique_interface_name(base, used_names):
            """Return an unused name while preserving the historical pattern."""
            if base not in used_names:
                used_names.add(base)
                return base

            occurrence = 2
            while f'{base}#{occurrence}' in used_names:
                occurrence += 1
            name = f'{base}#{occurrence}'
            used_names.add(name)
            return name

        def logical_patch_name(boundary):
            patch = boundary.logical_domain or boundary
            return patch.domain.name

        def get_boundary(boundary_spec):
            if not isinstance(boundary_spec, tuple) or len(boundary_spec) != 3:
                raise TypeError(
                    'an interface side must be the tuple '
                    '(patch, axis, extremity), not '
                    f'{_describe_sequence(boundary_spec)}')
            patch_ref, axis, ext = boundary_spec
            if isinstance(patch_ref, bool):
                raise TypeError(
                    'a patch reference must be a patch or integer index')
            if isinstance(patch_ref, Domain):
                # A mapped patch may also be given by its logical patch
                matching_patches = [
                    patch for patch in patches
                    if patch_ref is patch or patch_ref is patch.logical_domain]
                if not matching_patches:
                    raise ValueError(
                        'an interface references a patch not present in '
                        'patches, nor the logical patch of one of them')
                patch = matching_patches[0]
            else:
                try:
                    patch_index = _as_integer(patch_ref, 'patch index')
                except TypeError as error:
                    raise TypeError(
                        'a patch reference must be a patch or integer index') \
                        from error
                if not 0 <= patch_index < len(patches):
                    raise IndexError(f'patch index {patch_index} is out of range')
                patch = patches[patch_index]
            axis = _as_integer(axis, 'interface side axis')
            ext = _as_integer(ext, 'interface side extremity')
            if not 0 <= axis < ldim:
                raise ValueError(f'axis must be between 0 and {ldim - 1}')
            if ext not in (-1, 1):
                raise ValueError('boundary extremity must be either -1 or 1')
            return patch.get_boundary(axis=axis, ext=ext)

        sides = []
        joined_boundaries = set()
        for minus_spec, plus_spec, orientation, explicit_name \
                in normalized_connectivity:

            bnd_minus = get_boundary(minus_spec)
            bnd_plus  = get_boundary(plus_spec)
            # A face is part of at most one interface, and it is not joined
            # with itself
            if bnd_minus == bnd_plus:
                raise ValueError(
                    f'an interface joins the face {bnd_minus} with itself')
            for bnd in (bnd_minus, bnd_plus):
                if bnd in joined_boundaries:
                    raise ValueError(
                        f'the face {bnd} is part of more than one interface')
                joined_boundaries.add(bnd)
            sides.append((bnd_minus, bnd_plus, orientation, explicit_name))

        def side_key(side):
            bnd_minus, bnd_plus = side[:2]
            return (logical_patch_name(bnd_minus), bnd_minus.axis, bnd_minus.ext,
                    logical_patch_name(bnd_plus), bnd_plus.axis, bnd_plus.ext)

        # Generate the missing names in the order of the faces, so that they
        # do not depend on the order of the connectivity. A mapped interface
        # and its logical interface share one name, generated from the
        # logical patch names. This keeps the name of the logical interface
        # when the domain is read from a file.
        for bnd_minus, bnd_plus, orientation, explicit_name \
                in sorted(sides, key=side_key):
            if explicit_name is None:
                base = (f'{logical_patch_name(bnd_minus)}|'
                        f'{logical_patch_name(bnd_plus)}')
                interface_name = get_unique_interface_name(
                    base, interface_names)
            else:
                interface_name = explicit_name

            interface = bnd_minus.join(
                bnd_plus, orientation, name=interface_name,
                logical_name=interface_name)

            interfaces[str(interface.name)] = interface
            boundaries.append(bnd_minus)
            boundaries.append(bnd_plus)

        connectivity = Connectivity(interfaces)

        # ... boundary
        boundaries = Union(*[b for p in patches for b in p.boundary]).complement(Union(*boundaries))
        if boundaries is None:
            boundaries = ()
        elif isinstance(boundaries, Boundary):
            boundaries = (boundaries,)
        else:
            boundaries = boundaries.as_tuple()

        # ... interiors
        interior_patches = [p.interior for p in patches]
        interiors       = Union(*interior_patches)

        if all(e.mapping for e in interior_patches):
            logical_interiors    = Union(*[e.logical_domain for e in interior_patches])
            logical_boundaries   = [e.logical_domain for e in boundaries]
            logical_connectivity = Connectivity({
                str(v.logical_domain.name): v.logical_domain
                for v in connectivity.values()})

            # Follow the order of the patches of the domain, sorted by name,
            # not the order of the input patches
            sorted_patches = (interiors.as_tuple() if isinstance(interiors, Union)
                              else (interiors,))
            patch_mappings = {
                e.logical_domain: e.mapping for e in sorted_patches}
            mapping = (
                interior_patches[0].mapping if len(interior_patches) == 1
                else MultiPatchMapping(patch_mappings))
            logical_domain = Domain(name,
                            interiors=logical_interiors,
                            boundaries=logical_boundaries,
                            connectivity=logical_connectivity)
        else:
            mapping        = None
            logical_domain = None

        return Domain(name,
                      interiors=interiors,
                      boundaries=boundaries,
                      connectivity=connectivity,
                      mapping=mapping,
                      logical_domain=logical_domain)

    def get_subdomain(self, names):
        """
        Return the subdomain induced by a selection of patch names.

        Parameters
        ----------
        names : tuple of str or str
            Names of the patches to retain. If a string is given, a one-patch
            subdomain is returned. If a tuple is given, its order determines
            the generated subdomain name.

        Notes
        -----
        Interfaces whose two sides belong to selected patches are retained,
        including repeated and self-interfaces. If exactly one side is
        selected, that side becomes part of the subdomain's exterior boundary.
        """
        if names == ():
            return None

        if isinstance(names, str):
            names = (names,)
        elif not isinstance(names, tuple):
            raise TypeError('names must be a string or a tuple of strings')

        if not all(isinstance(name, str) for name in names):
            raise TypeError('every subdomain name must be a string')
        if len(set(names)) != len(names):
            raise ValueError('subdomain names must be unique')

        interior_names = tuple(self.interior_names)
        unknown_names = [
            name for name in names
            if name not in interior_names and name != self.name
        ]
        if unknown_names:
            unknown = ', '.join(unknown_names)
            raise ValueError(f'unknown subdomain name(s): {unknown}')

        # Selecting the containing domain or every patch is an identity
        # operation, preserving its name and object identity.
        if self.name in names or set(names) == set(interior_names):
            return self

        selected_names = set(names)
        interior_dict = {interior.name: interior for interior in self.patches}
        interiors = [interior_dict[name] for name in names]

        # Existing boundary sides remain boundary sides when their patch is
        # selected.
        boundaries = [
            boundary for boundary in self.boundary_sides
            if boundary.domain.name in selected_names
        ]
        interfaces = OrderedDict()

        # Connectivity induces both the retained interfaces and the new cut
        # boundary. Iterating the original mapping preserves interface keys and
        # distinguishes repeated interfaces between the same patch pair.
        for key, interface in self.interface_map.items():
            minus_selected = interface.minus.domain.name in selected_names
            plus_selected = interface.plus.domain.name in selected_names

            if minus_selected and plus_selected:
                interfaces[key] = interface
            elif minus_selected:
                boundaries.append(interface.minus)
            elif plus_selected:
                boundaries.append(interface.plus)

        connectivity = Connectivity(interfaces)
        name = '|'.join(names)
        mapping = None
        logical_domain = None

        if all(interior.mapping is not None for interior in interiors):
            logical_interiors = [
                interior.logical_domain for interior in interiors]
            logical_boundaries = [
                boundary.logical_domain for boundary in boundaries]
            logical_interfaces = OrderedDict()

            if any(interior is None for interior in logical_interiors) or \
               any(boundary is None for boundary in logical_boundaries):
                raise ValueError(
                    'mapped patch topology is missing logical-domain metadata')

            for interface in interfaces.values():
                logical_interface = interface.logical_domain
                if logical_interface is None:
                    raise ValueError(
                        'mapped interface is missing logical-domain metadata')
                logical_interfaces[str(logical_interface.name)] = \
                    logical_interface

            logical_domain = Domain(
                name,
                interiors=logical_interiors,
                boundaries=logical_boundaries,
                connectivity=Connectivity(logical_interfaces))

            if len(interiors) == 1:
                mapping = interiors[0].mapping
            else:
                from sympde.topology.mapping import MultiPatchMapping
                mapping = MultiPatchMapping({
                    interior.logical_domain: interior.mapping
                    for interior in interiors
                })

        return Domain(
            name,
            interiors=interiors,
            boundaries=boundaries,
            connectivity=connectivity,
            mapping=mapping,
            logical_domain=logical_domain)


#==============================================================================
class PeriodicDomain(BasicDomain):

    def __init__(self, domain, periods):

        assert isinstance(domain, Domain)
        self._domain = domain
        self._periods = tuple(periods)
        boundary_dict = domain.boundary.todict()

        names = []
        for bd in boundary_dict:
            if periods[int(bd['axis'])] == True:
                names += [bd['name']]

        boundary = [bd for bd in domain.boundary.args if bd.name not in names]

        if len(boundary)>1:
            self._boundary = Union(*boundary)
        else:
            self._boundary = None

    @property
    def domain(self):
        return self._domain

    @property
    def periods(self):
        return self._periods

    @property
    def boundary(self):
        return self._boundary

    @property
    def ldim(self):
        return self.domain.ldim

    @property
    def pdim(self):
        return self.domain.pdim

    @property
    def coordinates(self):
        return self.domain.coordinates

    def __hash__(self):
        return hash((self._domain, self._periods))


#==============================================================================
class NCubeInterior(InteriorDomain):

    def __new__(cls, name, ldim=None, dtype=None, min_coords=None, max_coords=None,
                    mapping=None, logical_domain=None):

        name = restore_string_argument(name)
        ldim = restore_int_argument(ldim)
        dtype = restore_container_argument(dtype)
        min_coords = restore_container_argument(min_coords)
        max_coords = restore_container_argument(max_coords)
        mapping = restore_optional_argument(mapping)
        logical_domain = restore_optional_argument(logical_domain)

        obj = new_basic(cls, name, ldim, dtype, min_coords, max_coords,
                         mapping, logical_domain)
        obj._ldim = ldim
        obj._target = None
        obj._dtype = dtype
        obj._mapping = mapping
        obj._logical_domain = logical_domain

        obj._min_coords = min_coords
        obj._max_coords = max_coords

        boundaries = []
        i = 1
        for axis in range(ldim):
            for ext in [-1, 1]:
                bnd_name = r'\Gamma_{}'.format(i)
                bd_logical_domain = logical_domain
                if bd_logical_domain:
                    bd_logical_domain = bd_logical_domain.get_boundary(axis=axis, ext=ext)
                Gamma = Boundary(bnd_name, obj, axis=axis, ext=ext, mapping=mapping, logical_domain=bd_logical_domain)
                boundaries += [Gamma]
                i += 1
        obj._boundary   = Union(*boundaries)
        return obj

    @property
    def min_coords(self):
        return self._min_coords

    @property
    def max_coords(self):
        return self._max_coords

    @property
    def mapping(self):
        return self._mapping

    @property
    def logical_domain(self):
        return self._logical_domain

    @property
    def boundary(self):
        return self._boundary

    def get_boundary(self, axis=None, ext=None):
        """return boundary by (axis, ext)."""
        if ext is None:
            raise ValueError('boundary extremity must be provided')

        if axis is None:
            if self.ldim != 1:
                raise ValueError('axis may be None only for a 1D domain')
            axis = 0
        else:
            axis = _as_integer(axis, 'boundary axis')
        ext = _as_integer(ext, 'boundary extremity')

        if not 0 <= axis < self.ldim:
            raise ValueError(
                f'boundary axis must be between 0 and {self.ldim - 1}')
        if ext not in (-1, 1):
            raise ValueError('boundary extremity must be either -1 or 1')

        if isinstance(self.boundary, Union):
            x = [i for i in self.boundary.args if i.ext == ext and i.axis==axis]
            if x:return x[0]
        raise ValueError('> could not find boundary with axis {} and ext {}'.format(axis, ext))
#==============================================================================
# Ncube's properties (in addition to Domain's properties):
#   . min_coords (default value is tuple of zeros)
#   . max_coords (default value is tuple of ones)
#
class NCube(Domain):

    def __new__(cls, name, ldim, min_coords, max_coords, *structural_args):
        """
        Create an n-dimensional box [min_coords, max_coords]. Depending on
        ldim, a Line, Square or Cube is returned for ldim <= 3.

        When SymPy rebuilds the object via `func(*args)`, the positional
        parameters receive the stored Domain arguments instead (`name`,
        `interiors`, `boundaries`, `mapping`, `logical_domain` and
        `connectivity`). These are forwarded unchanged to `Domain.__new__`.

        Parameters
        ----------
        name : str
            Name of the domain
        ldim : int
            Number of dimensions
        min_coords : Iterable[float]
            Lower bounds of the domain, one per dimension
        max_coords : Iterable[float]
            Upper bounds of the domain, one per dimension
        """
        if structural_args:
            return cls._rebuild(name, ldim, min_coords, max_coords,
                                *structural_args)

        name = restore_string_argument(name)
        ldim = restore_int_argument(ldim)
        min_coords = restore_container_argument(min_coords)
        max_coords = restore_container_argument(max_coords)

        assert isinstance(name, str)
        assert isinstance(ldim, (int, Integer))
        assert isinstance(min_coords, iterable_types[:-1])
        assert isinstance(max_coords, iterable_types[:-1])

        if not name:
            raise ValueError("Name must be provided")

        if ldim < 1:
            raise ValueError("Number of dimensions must be at least 1")

        if not (ldim == len(min_coords) == len(max_coords)):
            raise ValueError("Input arguments must have 'ldim' components")

        if not all(xmin < xmax for xmin, xmax in zip(min_coords, max_coords)):
            raise ValueError("Min coordinates must be smaller than max")

        # Choose which type to use:
        #   a) if ldim <= 3, use Line, Square or Cube;
        #   b) if ldim <= 4, use a generic 'NCube' type.
        #
        # Moreover, store all initialization parameters in a 'dtype' dictionary.
        # This dictionary will be written to file when exporting the geometry,
        # and it must contain all information necessary for building a new object
        # by calling the appropriate constructor:
        #
        #   cls = globals()[dtype['type']]
        #   domain = cls(name, **dtype['parameters'])
        #
        min_coords = tuple(float(i) for i in min_coords)
        max_coords = tuple(float(i) for i in max_coords)

        if ldim == 1:
            cls = Line
            dtype = {'type': 'Line',
                     'parameters': {'bounds': [min_coords[0], max_coords[0]]}}
        elif ldim == 2:
            cls = Square
            dtype = {'type': 'Square',
                     'parameters': {'bounds1': [min_coords[0], max_coords[0]],
                                    'bounds2': [min_coords[1], max_coords[1]]}}
        elif ldim == 3:
            cls = Cube
            dtype = {'type': 'Cube',
                     'parameters': {'bounds1': [min_coords[0], max_coords[0]],
                                    'bounds2': [min_coords[1], max_coords[1]],
                                    'bounds3': [min_coords[2], max_coords[2]]}}
        else:
            dtype = {'type': 'NCube',
                     'parameters': {'ldim'       : ldim,
                                    'min_coords': [*min_coords],
                                    'max_coords': [*max_coords]}}

        interior = NCubeInterior(name, ldim=ldim, dtype=dtype, min_coords=tuple(min_coords), max_coords=tuple(max_coords))

        # Create instance of given type
        obj = super().__new__(cls, name, interiors=[interior], boundaries=interior.boundary)

        # Store attributes in object
        obj._coordinates = cls._make_coordinates(ldim)

        # Return object
        return obj

    @classmethod
    def _rebuild(cls, *args):
        """Rebuild the domain from the stored Domain arguments."""
        obj = Domain.__new__(cls, *args)
        obj._coordinates = cls._make_coordinates(obj.ldim)
        return obj

    @staticmethod
    def _make_coordinates(ldim):
        """Return the coordinate symbols x1, ..., x{ldim}."""
        return tuple(symbols('x1:{}'.format(ldim + 1), real=True))

    @classmethod
    def from_file(cls, filename):
        msg = "Class method 'from_file' must be called on 'Domain' base class"
        raise TypeError(msg)

    @property
    def min_coords(self):
        return self.interior.min_coords

    @property
    def max_coords(self):
        return self.interior.max_coords
#==============================================================================
class Line(NCube):

    def __new__(cls, name='Line', bounds=(0, 1), *structural_args):
        """
        Create the interval [bounds[0], bounds[1]].

        When SymPy rebuilds the object via `func(*args)`, the positional
        parameters receive the stored Domain arguments instead, see
        `NCube.__new__`.
        """
        if structural_args:
            return cls._rebuild(name, bounds, *structural_args)
        ldim = 1
        min_coords = (bounds[0],)
        max_coords = (bounds[1],)
        return super().__new__(cls, name, ldim, min_coords, max_coords)

    @property
    def bounds(self):
        return (self.min_coords[0], self.max_coords[0])

#==============================================================================
class Square(NCube):

    def __new__(cls, name='Square', bounds1=(0, 1), bounds2=(0, 1),
                *structural_args):
        """
        Create the rectangle bounds1 x bounds2.

        When SymPy rebuilds the object via `func(*args)`, the positional
        parameters receive the stored Domain arguments instead, see
        `NCube.__new__`.
        """
        if structural_args:
            return cls._rebuild(name, bounds1, bounds2, *structural_args)
        ldim = 2
        min_coords = (bounds1[0], bounds2[0])
        max_coords = (bounds1[1], bounds2[1])
        return super().__new__(cls, name, ldim, min_coords, max_coords)

    @property
    def bounds1(self):
        return (self.min_coords[0], self.max_coords[0])

    @property
    def bounds2(self):
        return (self.min_coords[1], self.max_coords[1])

#==============================================================================
class Cube(NCube):

    def __new__(cls, name='Cube', bounds1=(0, 1), bounds2=(0, 1),
                bounds3=(0, 1), *structural_args):
        """
        Create the box bounds1 x bounds2 x bounds3.

        When SymPy rebuilds the object via `func(*args)`, the positional
        parameters receive the stored Domain arguments instead, see
        `NCube.__new__`.
        """
        if structural_args:
            return cls._rebuild(name, bounds1, bounds2, bounds3,
                                *structural_args)
        ldim = 3
        min_coords = (bounds1[0], bounds2[0], bounds3[0])
        max_coords = (bounds1[1], bounds2[1], bounds3[1])
        return super().__new__(cls, name, ldim, min_coords, max_coords)

    @property
    def bounds1(self):
        return (self.min_coords[0], self.max_coords[0])

    @property
    def bounds2(self):
        return (self.min_coords[1], self.max_coords[1])

    @property
    def bounds3(self):
        return (self.min_coords[2], self.max_coords[2])

#==============================================================================
class BoundaryVector(IndexedBase):
    is_commutative = False

class NormalVector(BoundaryVector):
    pass

class MinusNormalVector(NormalVector):
    pass

class PlusNormalVector(NormalVector):
    pass

class TangentVector(BoundaryVector):
    pass

#==============================================================================
class ElementDomain(Basic, metaclass=Singleton):
    pass

#==============================================================================
class BasicArea(AtomicExpr):

    def __new__(cls, domain):
        if not isinstance(domain, (BasicDomain, ElementDomain)):
            raise TypeError('expecting a BasicDomain or ElementDomain')

        return Basic.__new__(cls, domain)

    @property
    def domain(self):
        return self.args[0]

class DomainArea(BasicArea):
    pass

class ElementArea(BasicArea):
    pass

#==============================================================================
class BasicGeometryOperator(CalculusFunction):

    def __getitem__(self, indices, **kw_args):
        if is_sequence(indices):
            # Special case needed because M[*my_tuple] is a syntax error.
            return Indexed(self, *indices, **kw_args)
        else:
            return Indexed(self, indices, **kw_args)

#==============================================================================
class Area(BasicGeometryOperator):

    def __new__(cls, *args, **options):
        # (Try to) sympify args first

        if options.pop('evaluate', True):
            r = cls.eval(*args)
        else:
            r = None

        if r is None:
            return Basic.__new__(cls, *args, **options)
        else:
            return r

    @classmethod
    def eval(cls, *args):
        """."""

        if not args:
            return

        if not len(args) == 1:
            raise ValueError('Expecting one argument')

        expr = args[0]
        if isinstance(expr, Union):
            return Add(*[cls.eval(a) for a in expr.args])

        elif isinstance(expr, ElementDomain):
            return ElementArea(expr)

#        elif isinstance(expr, InteriorDomain):
#            return DomainArea(expr)

        return cls(expr, evaluate=False)



#==============================================================================
def split(domain, value):
    """Split a Line domain at `value` into two Lines joined by an interface.

    Parameters
    ----------
    domain : Line
        The domain to split.
    value : int or float
        The coordinate at which the domain is split, between its bounds.

    Returns
    -------
    Domain
        The two-patch domain, with the name of `domain`, made of the Lines
        `{name}_l` and `{name}_r`.
    """
    if domain.dtype['type'] != 'Line':
        raise NotImplementedError('only Line domains can be split')
    if not isinstance(value, (int, float)):
        raise TypeError('value must be a number')

    lower, upper = domain.bounds
    if not lower < value < upper:
        raise ValueError(f'value must be between {lower} and {upper}')

    left  = Line(name='{name}_l'.format(name=domain.name), bounds=(lower, value))
    right = Line(name='{name}_r'.format(name=domain.name), bounds=(value, upper))
    return Domain.join([left, right], [((0, 0, 1), (1, 0, -1), None)],
                       domain.name)
