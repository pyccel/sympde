from pathlib import Path


def test_package_initializers_are_minimal():
    package_dir = Path(__file__).parents[2]
    initializers = package_dir.rglob('__init__.py')

    for initializer in initializers:
        if initializer.parent == package_dir:
            # The top-level package only exposes its version
            assert initializer.read_text() == 'from .version import __version__\n'
        elif initializer.parent != package_dir / 'api':
            assert initializer.read_text() == ''


def test_version_is_available_from_top_level_package():
    from sympde import __version__
    from sympde.version import __version__ as version

    assert __version__ is version


def test_api_has_only_explicit_exports():
    import sympde.api as api

    assert len(api.__all__) == len(set(api.__all__))
    assert all(hasattr(api, name) for name in api.__all__)
    assert {name for name in vars(api) if not name.startswith('_')} == {
        name for name in api.__all__ if not name.startswith('_')
    }


def test_api_objects_come_from_defining_modules():
    from sympde.api import BilinearForm, Constant, Cube, Mapping, elements_of
    from sympde.api import ScalarFunctionSpace, VectorFunctionSpace
    from sympde.core.basic import Constant as CoreConstant
    from sympde.expr.expr import BilinearForm as ExprBilinearForm
    from sympde.topology.domain import Cube as TopologyCube
    from sympde.topology.mapping import Mapping as TopologyMapping
    from sympde.topology.space import elements_of as topology_elements_of
    from sympde.topology.space import ScalarFunctionSpace as TopologyScalarSpace
    from sympde.topology.space import VectorFunctionSpace as TopologyVectorSpace

    assert BilinearForm is ExprBilinearForm
    assert Constant is CoreConstant
    assert Cube is TopologyCube
    assert Mapping is TopologyMapping
    assert elements_of is topology_elements_of
    assert ScalarFunctionSpace is TopologyScalarSpace
    assert VectorFunctionSpace is TopologyVectorSpace


def test_api_contains_all_analytical_mappings():
    import sympde.api as api
    import sympde.topology.analytical_mapping as analytical_mapping
    from sympde.topology.mapping import Mapping

    mappings = {
        name for name, obj in vars(analytical_mapping).items()
        if isinstance(obj, type) and issubclass(obj, Mapping)
        and obj.__module__ == analytical_mapping.__name__
    }
    assert len(mappings) == 14
    assert mappings <= set(api.__all__)


def test_api_contains_the_multipatch_gallery():
    from sympde.api import build_cartesian_multipatch_domain_2d
    from sympde.api import build_multipatch_domain_2d, build_multipatch_domain_3d
    import sympde.topology.multipatch_gallery as gallery

    assert build_cartesian_multipatch_domain_2d is gallery.build_cartesian_multipatch_domain_2d
    assert build_multipatch_domain_2d is gallery.build_multipatch_domain_2d
    assert build_multipatch_domain_3d is gallery.build_multipatch_domain_3d
