"""Check discrete updates and clocks for fixed operator substeps."""

from itertools import groupby
from math import sqrt

import numpy as np
import pytest

import exode
import fractional_step as fs


START = 0.125
LENGTH = 0.25
COUNT = 4


def stage_times(count, abscissae, start=START, duration=LENGTH):
    h = duration / count
    return [start + (i + c)*h for i in range(count) for c in abscissae]


def parameters(count):
    return {} if count is None else {1: {"n_steps": count}}


def ode(method, count, autonomous=True):
    times = []

    def rhs(t, y):
        times.append(t)
        return -2*y if autonomous else np.full_like(y, t*t)

    result = fs.fractional_step(
        [rhs], LENGTH, np.array([1.0]), START, START + LENGTH, "Godunov",
        {(1,): method}, solver_parameters=parameters(count),
    )
    return np.asarray(result).item(), times


@pytest.mark.parametrize("count", [None, 1, COUNT, np.int64(COUNT)])
def test_autonomous_forward_euler(count):
    value, times = ode("FE", count)
    steps = count or 1
    assert value == (1 - 2*LENGTH/steps)**steps
    assert times == stage_times(steps, (0,))


def test_autonomous_backward_euler():
    value, times = ode("BE", COUNT)
    assert value == pytest.approx((1 + 2*LENGTH/COUNT)**(-COUNT), abs=2e-12, rel=0)
    # The nonlinear solver can evaluate the same stage more than once.
    assert [t for t, _ in groupby(times)] == stage_times(COUNT, (1,))


@pytest.mark.parametrize("method,abscissae,weights", [
    ("Heun", (0, 1), (0.5, 0.5)),
    ("outside", (0, 1.5), (2/3, 1/3)),
])
def test_nonautonomous_runge_kutta(method, abscissae, weights, monkeypatch):
    if method == "outside":
        # A second-order explicit RK method with one stage beyond its interval.
        tableau = fs.Tableau(np.array(abscissae), np.array([[0., 0.], [1.5, 0.]]),
                             np.array(weights))
        monkeypatch.setitem(fs.tableaus, method, tableau)
    value, times = ode(method, COUNT, autonomous=False)
    expected_times = stage_times(COUNT, abscissae)
    expected = 1 + LENGTH/COUNT * np.dot(expected_times, expected_times*np.tile(weights, COUNT))
    assert times == expected_times
    assert value == pytest.approx(expected, abs=2e-12, rel=0)


def test_signed_fractional_interval():
    times = []

    def rhs(t, y):
        times.append(t)
        return -2*y

    # The first operator goes backwards before advancing to the final time.
    result = fs.fractional_step(
        [rhs, lambda t, y: np.zeros_like(y)], LENGTH, np.array([1.0]),
        START, START + LENGTH, [[-0.5, 1], [1.5, 0]], {(1,): "FE"},
        solver_parameters=parameters(COUNT),
    )
    expected = (1 + LENGTH/COUNT)**COUNT * (1 - 3*LENGTH/COUNT)**COUNT
    assert np.asarray(result).item() == pytest.approx(expected, abs=2e-12, rel=0)
    assert times == (stage_times(COUNT, (0,), duration=-LENGTH/2)
                     + stage_times(COUNT, (0,), START - LENGTH/2, 3*LENGTH/2))


def embedded_stage_times():
    intervals = [
        (START, LENGTH/2), (START, LENGTH/4),
        (START + LENGTH/2, LENGTH/2), (START + LENGTH/4, LENGTH/2),
        (START + 3*LENGTH/4, LENGTH/4),
    ]
    return [t for start, duration in intervals
            for t in stage_times(COUNT, (0,), start, duration)]


def test_embedded_ode_pair():
    times = []

    def rhs(t, y):
        times.append(t)
        return np.ones_like(y)

    result = fs.fractional_step(
        [rhs, lambda t, y: np.zeros_like(y)], LENGTH, np.array([1.0]),
        START, START + LENGTH, "Strang-Milne", {(1,): "FE"},
        solver_parameters=parameters(COUNT),
    )
    assert np.asarray(result).item() == 1 + LENGTH
    assert times == embedded_stage_times()


@pytest.mark.parametrize("count,error", [
    (0, ValueError), (-2, ValueError), (1.5, TypeError), (True, TypeError),
    (np.bool_(True), TypeError), ("4", TypeError),
])
def test_invalid_counts(count, error):
    with pytest.raises(error, match="n_steps must be a positive integer"):
        ode("FE", count)


@pytest.mark.parametrize("method,operator", [
    ("ANALYTIC", 1), ("ADAPTIVE", 1), ("EPIRK2", 1), ("FE", 0),
])
def test_unsupported_option(method, operator):
    with pytest.raises(ValueError, match="n_steps"):
        fs.fractional_step(
            [lambda t, y: -2*y], LENGTH, np.array([1.0]), START, START + LENGTH,
            "Godunov", {(1,): method}, solver_parameters={operator: {"n_steps": COUNT}},
        )


@pytest.mark.parametrize("count,steps", [(None, 20), (COUNT, COUNT)])
def test_epi_multistep_count(count, steps, monkeypatch):
    original = fs.EpiMultistep.step
    intervals = []

    def observed_step(self, rhs, t, y, dt, *args, **kwargs):
        intervals.append((t, dt))
        return original(self, rhs, t, y, dt, *args, **kwargs)

    monkeypatch.setattr(fs.EpiMultistep, "step", observed_step)
    value, _ = ode("EPI2", count)
    assert value == pytest.approx(np.exp(-2*LENGTH), abs=2e-10, rel=0)
    assert len(intervals) == steps
    np.testing.assert_allclose(intervals, list(zip(stage_times(steps, (0,)),
                                                  [LENGTH/steps]*steps)))


@pytest.mark.parametrize("backend", ["CV_BDF", "ARKODE_FE", (None, "ARKODE_FE")])
def test_epi_sundials_constructor_options(backend, monkeypatch):
    constructor_calls = []

    class RecordingExode:
        def __init__(self, y, method, rtol, atol, **kwargs):
            constructor_calls.append((method, rtol, atol, kwargs))

        def solve(self, rhs, y, t0, tf):
            return fs.solve_ivp(rhs, (t0, tf), y, rtol=1e-10, atol=1e-12).y[:, -1]

        def free(self):
            pass

    original = fs.EpiMultistep.solve
    received_counts = []

    def observed_solve(self, *args, **kwargs):
        received_counts.append(kwargs["n_steps"])
        return original(self, *args, **kwargs)

    monkeypatch.setattr(fs, "SundialsExode", RecordingExode)
    monkeypatch.setattr(exode, "SundialsExode", RecordingExode)
    monkeypatch.setattr(fs.EpiMultistep, "solve", observed_solve)
    options = {1: {"n_steps": COUNT, "max_steps": 60}}
    result = fs.fractional_step(
        [lambda t, y: -2*y], LENGTH, np.array([1.0]), START, START + LENGTH,
        "Godunov", {(1,): "EPI2"}, epi_options={1: (backend, (1e-8, 1e-9))},
        solver_parameters=options,
    )
    assert np.asarray(result).item() == pytest.approx(np.exp(-2*LENGTH), abs=2e-9, rel=0)
    assert constructor_calls == [(backend, 1e-8, 1e-9, {"max_steps": 60})]
    assert received_counts == [COUNT]
    assert options == {1: {"n_steps": COUNT, "max_steps": 60}}


@pytest.fixture
def firedrake_problem():
    fd = pytest.importorskip("firedrake")
    space = fd.FunctionSpace(fd.UnitIntervalMesh(1), "CG", 1)
    return fd, fd.Function(space).assign(1), fd.Constant(START), fd.Constant(LENGTH)


def clock(constant):
    return constant.values()[0].item()


def check_function(solution, value):
    np.testing.assert_allclose(solution.dat.data_ro, value, atol=2e-12, rtol=0)


@pytest.mark.parametrize("count,public", [(None, False), (1, False), (COUNT, False), (COUNT, True)])
def test_firedrake_explicit_callable(firedrake_problem, count, public):
    fd, y, t, dt = firedrake_problem
    times = []
    options = {} if count is None else {"n_steps": count}

    def rhs(at, u):
        assert at is t
        times.append(clock(at))
        return fd.Function(u.function_space()).assign(clock(at)**2)

    if public:
        result = fs.fractional_step(
            [rhs], dt, y, t, START + LENGTH, "Godunov", {(1,): "Heun"},
            solver_parameters={1: options},
        )
    else:
        result = fs.time_step(rhs, LENGTH, y, t, fs.tableaus["Heun"], **options)
        assert clock(t) == START
    assert clock(dt) == LENGTH
    steps = count or 1
    expected_times = stage_times(steps, (0, 1))
    assert times == expected_times
    check_function(result, 1 + LENGTH/steps*sum(at**2 for at in expected_times)/2)


def test_firedrake_explicit_form(firedrake_problem):
    fd, y, t, _ = firedrake_problem
    form = t*t*fd.TestFunction(y.function_space())*fd.dx
    result = fs.time_step(form, LENGTH, y, t, fs.tableaus["Heun"], n_steps=COUNT)
    expected = 1 + LENGTH/COUNT*sum(at**2 for at in stage_times(COUNT, (0, 1)))/2
    check_function(result, expected)
    assert clock(t) == START


def test_firedrake_explicit_restores_clock_after_failure(firedrake_problem):
    fd, y, t, _ = firedrake_problem
    times = []

    def rhs(at, u):
        times.append(clock(at))
        if len(times) == 2:
            raise RuntimeError("injected RHS failure")
        return fd.Function(u.function_space())

    with pytest.raises(RuntimeError, match="injected RHS failure"):
        fs.time_step(rhs, LENGTH, y, t, fs.tableaus["Heun"], n_steps=COUNT)
    assert times == stage_times(COUNT, (0, 1))[:2]
    assert clock(t) == START


def test_firedrake_embedded_pair(firedrake_problem):
    fd, y, t, dt = firedrake_problem
    times = []

    def rhs(at, u):
        times.append(clock(at))
        return fd.Function(u.function_space()).assign(1)

    def zero(at, u):
        return fd.Function(u.function_space())

    result = fs.fractional_step(
        [rhs, zero], dt, y, t, START + LENGTH, "Strang-Milne", {(1,): "FE"},
        solver_parameters=parameters(COUNT),
    )
    check_function(result, 1 + LENGTH)
    assert times == embedded_stage_times()


def record_advance(stepper, starts, sizes):
    advance = stepper.advance

    def observed_advance():
        starts.append(clock(stepper.t))
        sizes.append(clock(stepper.dt))
        return advance()

    stepper.advance = observed_advance
    return stepper


@pytest.mark.parametrize("count", [None, 1, COUNT])
def test_irksome_public(firedrake_problem, count, monkeypatch):
    irk = pytest.importorskip("irksome")
    original = fs.TimeStepper
    fd, y, t, dt = firedrake_problem
    form = (irk.Dt(y) - t*t)*fd.TestFunction(y.function_space())*fd.dx
    starts, sizes = [], []

    def instrumented_stepper(*args, **kwargs):
        return record_advance(original(*args, **kwargs), starts, sizes)

    monkeypatch.setattr(fs, "TimeStepper", instrumented_stepper)
    result = fs.fractional_step(
        [form], dt, y, t, START + LENGTH, "Godunov", {(1,): irk.BackwardEuler()},
        solver_parameters=parameters(count),
    )
    steps = count or 1
    assert starts == stage_times(steps, (0,))
    assert sizes == [LENGTH/steps]*steps
    expected = 1 + LENGTH/steps*sum(at**2 for at in stage_times(steps, (1,)))
    check_function(result, expected)


@pytest.mark.parametrize("problem", ["autonomous", "quadratic", "gauss"])
def test_irksome_stages_and_borrowed_objects(firedrake_problem, problem):
    irk = pytest.importorskip("irksome")
    fd, y, t, dt = firedrake_problem
    space = y.function_space()
    scratch = fd.Function(space).assign(17)
    stepper_clock = fd.Constant(-0.5)
    dt.assign(0.5)
    method = irk.GaussLegendre(2) if problem == "gauss" else irk.BackwardEuler()
    if problem == "autonomous":
        forcing = -2*scratch
        expected = (1 + 2*LENGTH/COUNT)**(-COUNT)
    elif problem == "gauss":
        forcing = stepper_clock**4
        stages = stage_times(COUNT, (0.5 - sqrt(3)/6, 0.5 + sqrt(3)/6))
        expected = 1 + LENGTH/COUNT*sum(at**4 for at in stages)/2
    else:
        forcing = stepper_clock**2
        expected = 1 + LENGTH/COUNT*sum(at**2 for at in stage_times(COUNT, (1,)))
    form = (irk.Dt(scratch) - forcing)*fd.TestFunction(space)*fd.dx
    starts, sizes = [], []
    stepper = record_advance(irk.TimeStepper(form, method, stepper_clock, dt, scratch),
                             starts, sizes)
    result = fs.time_step(form, LENGTH, y, t, stepper, restore=True, n_steps=COUNT)
    check_function(result, expected)
    assert starts == stage_times(COUNT, (0,))
    assert sizes == [LENGTH/COUNT]*COUNT
    assert clock(t) == START
    assert clock(stepper_clock) == -0.5
    assert clock(dt) == 0.5
    check_function(scratch, 17)


def test_irksome_restores_borrowed_objects_after_failure(firedrake_problem):
    irk = pytest.importorskip("irksome")
    fd, y, t, dt = firedrake_problem
    scratch = fd.Function(y.function_space()).assign(17)
    form = (irk.Dt(scratch) - t)*fd.TestFunction(y.function_space())*fd.dx
    starts, sizes = [], []
    stepper = irk.TimeStepper(form, irk.BackwardEuler(), t, dt, scratch)
    advance = stepper.advance

    def fail_on_second_step():
        if len(starts) == 2:
            raise RuntimeError("injected stage failure")
        advance()

    stepper.advance = fail_on_second_step
    record_advance(stepper, starts, sizes)
    with pytest.raises(RuntimeError, match="injected stage failure"):
        fs.time_step(form, LENGTH, y, t, stepper, restore=True, n_steps=COUNT)
    assert starts == stage_times(COUNT, (0,))[:2]
    assert sizes == [LENGTH/COUNT]*2
    assert clock(t) == START
    assert clock(dt) == LENGTH
    check_function(scratch, 17)
    check_function(y, 1)
