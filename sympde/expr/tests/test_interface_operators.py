"""Interface operators must give the same kernels as explicit one-sided traces."""

import pytest

from sympde.api import (
    AffineMapping, BilinearForm, Constant, Domain, LinearForm, LogicalExpr,
    NormalVector, ScalarFunctionSpace, Square, TerminalExpr, VectorFunctionSpace,
    avg, dot, elements_of, grad, integral, jump, minus, plus,
)


@pytest.fixture(params=[False, True], ids=['plain', 'mapped'])
def domain(request):
    patches = [Square('A'), Square('B')]
    if request.param:
        for i, patch in enumerate(patches):
            mapping = AffineMapping(f'F{i}', 2, c1=i, c2=0,
                                    a11=1, a12=0, a21=0, a22=1)
            patches[i] = mapping(patch)
    return Domain.join(patches, [((0, 0, 1), (1, 0, -1), 1)], 'Omega')


def _kernels(domain, args, expression):
    body = integral(domain.interfaces, expression)
    if isinstance(args, tuple):
        form = BilinearForm(args, body)
    else:
        form = LinearForm(args, body)
    if domain.mapping is not None:
        form = LogicalExpr(form, domain)
        domain = domain.logical_domain
    return TerminalExpr(form, domain)


def test_average(domain):
    u, v = elements_of(ScalarFunctionSpace('V', domain), names='u, v')
    expected = (minus(u) + plus(u)) * (minus(v) + plus(v)) / 4
    result = _kernels(domain, (u, v), avg(u) * avg(v))
    assert len(result) == 4
    assert result == _kernels(domain, (u, v), expected)
    assert _kernels(domain, v, avg(v)) == _kernels(domain, v, (minus(v) + plus(v))/2)
    assert _kernels(domain, v, avg(jump(v))) == _kernels(domain, v, minus(v) - plus(v))


def test_average_normal_flux(domain):
    u, v = elements_of(ScalarFunctionSpace('V', domain), names='u, v')
    n = NormalVector('n')
    flux = avg(dot(grad(u), n))
    expected = (dot(grad(minus(u)), n) + dot(grad(plus(u)), n)) / 2
    assert _kernels(domain, (u, v), flux * jump(v)) == _kernels(
        domain, (u, v), expected * (minus(v) - plus(v)))


def test_gradient_of_jump(domain):
    u, v = elements_of(ScalarFunctionSpace('V', domain), names='u, v')
    n = NormalVector('n')
    expected = dot(grad(minus(u)) - grad(plus(u)), n)
    assert _kernels(domain, (u, v), dot(grad(jump(u)), n) * jump(v)) == _kernels(
        domain, (u, v), expected * (minus(v) - plus(v)))


def test_jump_vector(domain):
    space = VectorFunctionSpace('W', domain, kind='hcurl')
    u, v = elements_of(space, names='E, F')
    expected = dot(minus(u) - plus(u), minus(v) - plus(v))
    assert _kernels(domain, (u, v), dot(jump(u), jump(v))) == _kernels(
        domain, (u, v), expected)


def test_product(domain):
    u, v = elements_of(ScalarFunctionSpace('V', domain), names='u, v')
    left = minus(u) * minus(v)
    right = plus(u) * plus(v)
    assert minus(u*v) == left
    assert plus(u*v) == right
    assert minus(u*plus(v)) == minus(u)*plus(v)
    assert plus(u*minus(v)) == plus(u)*minus(v)
    for expression, expected in ((jump(u*v), left - right),
                                 (avg(u*v), (left + right)/2)):
        result = _kernels(domain, (u, v), expression)
        assert len(result) == 2
        assert result == _kernels(domain, (u, v), expected)


def test_constant():
    c = Constant('c')
    assert jump(c) == 0
    assert avg(c) == c
    assert jump(1) == 0
    assert avg(1) == 1
