#!/usr/bin/env python3
"""Independent nonlinear reference generator for the Comfort Plate project.

This tool reads a PLATE 1 plan that declares a temperature-dependent
diffusivity law (``segment`` piecewise-constant records or a ``curve exp``
record) and produces a CSV of independent reference data used by the C++
tests and the ``nlcheck`` command:

  * node fields on a probe lattice (default 64 intervals per axis; the
    Richardson field lives on the nested 32-interval coarse lattice and is
    emitted at even probe indices, which are exactly the nodes of the
    8/16/32 grid-convergence levels),
  * sensor/probe values at the plan's sensor coordinates,
  * instantaneous boundary loss rate and cumulative outward/input heat.

The reference is deliberately produced by a different numerical method than
the C++ solver: a node-centred conservative second-order finite-difference
flux scheme (central half-face gradients, arithmetic-mean face temperature
for the coefficient, second-order one-sided boundary derivatives, trapezoidal
edge quadrature) integrated with classical RK4.  Two nested resolutions
(N=32 and N=64) are combined with Richardson extrapolation, so the committed
data is far more accurate than the production fourth-order runs at 8/16/32
cells.

Only the Python standard library is used.  Run with ``python3 -I`` so that
the interpreter ignores the current directory and user site-packages::

    python3 -I tools/generate_nonlinear_reference.py \
        fixtures/nonlinear_smooth.plate fixtures/nonlinear_smooth.ref.csv
"""

from __future__ import annotations

import argparse
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

PI = math.pi
SECONDS_PER_TICK = 1e-6


class LawError(ValueError):
    pass


@dataclass
class Segment:
    t_low: float
    t_high: float
    diffusivity: float


@dataclass
class Law:
    ambient: float
    segments: list[Segment] = field(default_factory=list)
    curve_d0: float = 0.0
    curve_k: float = 0.0
    curve_tref: float = 20.0
    curve_low: float = 0.0
    curve_high: float = 0.0
    is_curve: bool = False

    def value(self, temperature: float) -> float:
        if not math.isfinite(temperature):
            raise LawError("non-finite temperature")
        if self.is_curve:
            if temperature < self.curve_low or temperature > self.curve_high:
                raise LawError(
                    f"T={temperature:.6g} outside curve validity "
                    f"[{self.curve_low:g},{self.curve_high:g}]"
                )
            return self.curve_d0 * math.exp(
                self.curve_k * (temperature - self.curve_tref)
            )
        for index, seg in enumerate(self.segments):
            upper_closed = index == len(self.segments) - 1
            if temperature >= seg.t_low and (
                temperature < seg.t_high
                or (upper_closed and temperature <= seg.t_high)
            ):
                return seg.diffusivity
        raise LawError(
            f"T={temperature:.6g} outside segment law range "
            f"[{self.segments[0].t_low:g},{self.segments[-1].t_high:g}]"
        )


@dataclass
class Mode:
    mx: int
    my: int
    amplitude: float


@dataclass
class Window:
    begin: int
    end: int
    mode: Mode


@dataclass
class Sensor:
    name: str
    x: float
    y: float


@dataclass
class Plan:
    width: float = 1.0
    height: float = 1.0
    material_d: float = 0.1
    ambient: float = 20.0
    nx: int = 16
    ny: int = 16
    duration: int = 10000
    max_step: int = 100
    accuracy: float = 0.02
    initial: list[Mode] = field(default_factory=list)
    sources: list[Window] = field(default_factory=list)
    outputs: list[int] = field(default_factory=list)
    sensors: list[Sensor] = field(default_factory=list)
    law: Law | None = None


def _numbers(text: str, count: int) -> list[float]:
    tokens = text.split()
    if len(tokens) != count + 1:
        raise LawError(f"expected {count} fields after tag, got: {text!r}")
    values = []
    for token in tokens[1:]:
        value = float(token)
        if not math.isfinite(value):
            raise LawError(f"non-finite number in {text!r}")
        values.append(value)
    return values


def parse_plan(path: Path) -> Plan:
    plan = Plan()
    law_segments: list[Segment] = []
    curve: tuple[float, float, float, float, float] | None = None
    saw_header = False
    saw_end = False
    for lineno, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        tokens = line.split()
        tag = tokens[0]
        try:
            if not saw_header:
                if tag != "PLATE" or len(tokens) != 2 or int(tokens[1]) != 1:
                    raise LawError("only PLATE 1 plans are supported")
                saw_header = True
                continue
            if tag == "END":
                if len(tokens) != 1:
                    raise LawError("END has trailing fields")
                saw_end = True
                continue
            if tag == "domain":
                v = _numbers(line, 2)
                plan.width, plan.height = v
            elif tag == "grid":
                v = _numbers(line, 2)
                plan.nx, plan.ny = int(v[0]), int(v[1])
            elif tag == "material":
                v = _numbers(line, 2)
                plan.material_d, plan.ambient = v
            elif tag == "time":
                v = _numbers(line, 2)
                plan.duration, plan.max_step = int(v[0]), int(v[1])
            elif tag == "accuracy":
                plan.accuracy = _numbers(line, 1)[0]
            elif tag == "mode":
                v = _numbers(line, 3)
                plan.initial.append(Mode(int(v[0]), int(v[1]), v[2]))
            elif tag == "source":
                v = _numbers(line, 5)
                plan.sources.append(
                    Window(int(v[0]), int(v[1]),
                           Mode(int(v[2]), int(v[3]), v[4]))
                )
            elif tag == "output":
                plan.outputs.append(int(_numbers(line, 1)[0]))
            elif tag == "sensor":
                if len(tokens) != 4:
                    raise LawError("sensor needs name x y")
                plan.sensors.append(Sensor(tokens[1], float(tokens[2]), float(tokens[3])))
            elif tag == "segment":
                v = _numbers(line, 3)
                law_segments.append(Segment(v[0], v[1], v[2]))
            elif tag == "curve":
                if curve is not None:
                    raise LawError("duplicate curve record")
                v = _numbers(line, 5)
                curve = (v[0], v[1], v[2], v[3], v[4])
            else:
                raise LawError(f"unsupported tag {tag!r} in reference generator")
        except LawError:
            raise
        except Exception as error:  # pragma: no cover - defensive parsing
            raise LawError(f"line {lineno}: {error}") from error
    if not saw_header or not saw_end:
        raise LawError("plan must contain PLATE 1 header and END")
    if not plan.outputs or plan.outputs[0] != 0 or plan.outputs[-1] != plan.duration:
        raise LawError("outputs must start at 0 and end at duration")
    if law_segments and curve is not None:
        raise LawError("cannot combine segment and curve laws")
    if law_segments:
        law = Law(ambient=plan.ambient, segments=sorted(law_segments, key=lambda s: s.t_low))
        for a, b in zip(law.segments, law.segments[1:]):
            if a.t_high != b.t_low:
                raise LawError("segment intervals must be contiguous and ordered")
        if not (law.segments[0].t_low <= plan.ambient <= law.segments[-1].t_high):
            raise LawError("ambient temperature outside segment law range")
        for seg in law.segments:
            if seg.diffusivity <= 0.0:
                raise LawError("segment diffusivity must be positive")
        plan.law = law
    elif curve is not None:
        d0, k, tref, tlo, thi = curve
        if d0 <= 0.0:
            raise LawError("curve reference diffusivity must be positive")
        if not (tlo <= plan.ambient <= thi):
            raise LawError("ambient temperature outside curve validity interval")
        plan.law = Law(
            ambient=plan.ambient, curve_d0=d0, curve_k=k, curve_tref=tref,
            curve_low=tlo, curve_high=thi, is_curve=True,
        )
    else:
        plan.law = Law(ambient=plan.ambient,
                       segments=[Segment(-1e9, 1e9, plan.material_d)])
    return plan


def mode_shape(mode: Mode, x: float, y: float, plan: Plan) -> float:
    return mode.amplitude * math.sin(PI * mode.mx * x / plan.width) * math.sin(
        PI * mode.my * y / plan.height
    )


def source_modes_active(plan: Plan, time_us: int) -> list[Mode]:
    totals: dict[tuple[int, int], float] = {}
    for window in plan.sources:
        if window.begin <= time_us < window.end:
            key = (window.mode.mx, window.mode.my)
            totals[key] = totals.get(key, 0.0) + window.mode.amplitude
    return [Mode(mx, my, amp) for (mx, my), amp in sorted(totals.items()) if amp != 0.0]


class ReferenceRun:
    """Node-centred 2nd-order conservative FD + RK4 on an N-interval grid."""

    def __init__(self, plan: Plan, n: int, dt_us: float):
        self.plan = plan
        self.n = n
        self.dt_s = dt_us * SECONDS_PER_TICK
        self.dt_us = dt_us
        self.hx = plan.width / n
        self.hy = plan.height / n
        self.node_count = n + 1
        self.inx = n - 1
        self.size = self.inx * self.inx
        self.xs = [i * self.hx for i in range(self.node_count)]
        self.ys = [j * self.hy for j in range(self.node_count)]
        self.law = plan.law  # type: ignore[assignment]
        self.db = self.law.value(plan.ambient)
        self.initial = self.synthesize(plan.initial)
        self._source_cache: dict[int, list[float]] = {}

    def idx(self, i: int, j: int) -> int:
        return (j - 1) * self.inx + (i - 1)

    def node(self, flat: list[float], i: int, j: int) -> float:
        if i <= 0 or i >= self.node_count - 1 or j <= 0 or j >= self.node_count - 1:
            return 0.0
        return flat[self.idx(i, j)]

    def synthesize(self, modes: list[Mode]) -> list[float]:
        field = [0.0] * self.size
        for j in range(1, self.node_count - 1):
            y = self.ys[j]
            for i in range(1, self.node_count - 1):
                x = self.xs[i]
                total = 0.0
                for mode in modes:
                    total += mode_shape(mode, x, y, self.plan)
                field[self.idx(i, j)] = total
        return field

    def source_field(self, time_us: int) -> list[float]:
        cached = self._source_cache.get(time_us)
        if cached is not None:
            return cached
        field = self.synthesize(source_modes_active(self.plan, time_us))
        if len(self._source_cache) < 64:
            self._source_cache[time_us] = field
        return field

    def x_face_flux(self, u: list[float], face_i: int, j: int) -> float:
        u_left = self.node(u, face_i, j)
        u_right = self.node(u, face_i + 1, j)
        grad = (u_right - u_left) / self.hx
        t_face = self.plan.ambient + 0.5 * (u_left + u_right)
        return self.law.value(t_face) * grad

    def y_face_flux(self, u: list[float], face_j: int, i: int) -> float:
        u_low = self.node(u, i, face_j)
        u_high = self.node(u, i, face_j + 1)
        grad = (u_high - u_low) / self.hy
        t_face = self.plan.ambient + 0.5 * (u_low + u_high)
        return self.law.value(t_face) * grad

    def derivative(self, u: list[float], source: list[float]) -> list[float]:
        out = [0.0] * self.size
        for j in range(1, self.node_count - 1):
            for i in range(1, self.node_count - 1):
                divergence = (
                    (self.x_face_flux(u, i, j) - self.x_face_flux(u, i - 1, j)) / self.hx
                    + (self.y_face_flux(u, j, i) - self.y_face_flux(u, j - 1, i)) / self.hy
                )
                out[self.idx(i, j)] = divergence + source[self.idx(i, j)]
        return out

    def edge_loss_rate(self, u: list[float]) -> float:
        # Boundary loss-rate convention (positive for a hot hump), matching
        # the C++ Laplacian::outward_flux: D_b * integral of
        #   left u_x(0) + right (-u_x(W)) + bottom u_y(0) + top (-u_y(H)).
        # Second-order one-sided derivatives (boundary node value is zero),
        # trapezoidal edge quadrature.
        left_x = [0.0] * self.node_count
        right_x_loss = [0.0] * self.node_count
        for j in range(self.node_count):
            left_x[j] = (4.0 * self.node(u, 1, j) - self.node(u, 2, j)) / (2.0 * self.hx)
            # -u_x(W) with u_W = 0: (4 u_{N-1} - u_{N-2})/(2 hx)
            right_x_loss[j] = (
                4.0 * self.node(u, self.n - 1, j) - self.node(u, self.n - 2, j)
            ) / (2.0 * self.hx)
        bottom_y = [0.0] * self.node_count
        top_y_loss = [0.0] * self.node_count
        for i in range(self.node_count):
            bottom_y[i] = (4.0 * self.node(u, i, 1) - self.node(u, i, 2)) / (2.0 * self.hy)
            top_y_loss[i] = (
                4.0 * self.node(u, i, self.n - 1) - self.node(u, i, self.n - 2)
            ) / (2.0 * self.hy)

        def trap(values: list[float], delta: float) -> float:
            return delta * (0.5 * values[0] + sum(values[1:-1]) + 0.5 * values[-1])

        along_x_edges = trap(
            [left_x[j] + right_x_loss[j] for j in range(self.node_count)], self.hy
        )
        along_y_edges = trap(
            [bottom_y[i] + top_y_loss[i] for i in range(self.node_count)], self.hx
        )
        return self.db * (along_x_edges + along_y_edges)

    def integral(self, u: list[float]) -> float:
        total = 0.0
        for j in range(1, self.node_count - 1):
            total += sum(self.node(u, i, j) for i in range(1, self.node_count - 1))
        return total * self.hx * self.hy

    def bicubic_sample(self, lattice: list[float], stride: int, n: int,
                       x: float, y: float) -> float:
        """4x4 Lagrange (bicubic) sample of a node lattice with stride n+1."""
        fx = min(max(x / self.plan.width * n, 0.0), float(n))
        fy = min(max(y / self.plan.height * n, 0.0), float(n))
        i0 = min(max(int(math.floor(fx)) - 1, 0), n - 3)
        j0 = min(max(int(math.floor(fy)) - 1, 0), n - 3)
        ax = fx - i0
        ay = fy - j0

        def lagrange_weights(t: float) -> list[float]:
            nodes = [0.0, 1.0, 2.0, 3.0]
            weights = []
            for k in range(4):
                value = 1.0
                for m in range(4):
                    if m != k:
                        value *= (t - nodes[m]) / (nodes[k] - nodes[m])
                weights.append(value)
            return weights

        wx = lagrange_weights(ax)
        wy = lagrange_weights(ay)
        result = 0.0
        for b in range(4):
            for a in range(4):
                result += wy[b] * wx[a] * lattice[(j0 + b) * stride + (i0 + a)]
        return result

    def run(self, output_times: list[int]):
        """Integrate over event intervals with fixed dt; clip at events."""
        plan = self.plan
        events = sorted(
            set(plan.outputs) | {t for w in plan.sources for t in (w.begin, w.end)}
        )
        outputs = set(output_times)
        u = list(self.initial)
        snapshots: dict[int, list[float]] = {0: list(u)}
        edge_at: dict[int, float] = {0: self.edge_loss_rate(u)}
        out_cum: dict[int, float] = {0: 0.0}
        in_cum: dict[int, float] = {0: 0.0}
        total_out = 0.0
        total_in = 0.0
        time_us = 0
        event_pos = 0
        while event_pos < len(events) and events[event_pos] <= 0:
            event_pos += 1
        while time_us < plan.duration:
            next_event = events[event_pos] if event_pos < len(events) else plan.duration
            interval_end = min(next_event, plan.duration)
            interval_start = int(round(time_us))
            source = self.source_field(interval_start)
            source_integral = self.integral(source)
            while time_us < interval_end - 1e-9:
                step_us = min(self.dt_us, interval_end - time_us)
                dt_s = step_us * SECONDS_PER_TICK
                old_edge = self.edge_loss_rate(u)
                k1 = self.derivative(u, source)
                u2 = [u[k] + 0.5 * dt_s * k1[k] for k in range(self.size)]
                e2 = self.edge_loss_rate(u2)
                k2 = self.derivative(u2, source)
                u3 = [u[k] + 0.5 * dt_s * k2[k] for k in range(self.size)]
                e3 = self.edge_loss_rate(u3)
                k3 = self.derivative(u3, source)
                u4 = [u[k] + dt_s * k3[k] for k in range(self.size)]
                e4 = self.edge_loss_rate(u4)
                k4 = self.derivative(u4, source)
                for k in range(self.size):
                    u[k] += dt_s / 6.0 * (
                        k1[k] + 2.0 * k2[k] + 2.0 * k3[k] + k4[k]
                    )
                total_out += (old_edge + 2 * e2 + 2 * e3 + e4) * dt_s / 6.0
                total_in += source_integral * dt_s
                time_us += step_us
                rounded = int(round(time_us))
                if rounded in outputs and abs(time_us - rounded) < 1e-6:
                    snapshots[rounded] = list(u)
                    edge_at[rounded] = self.edge_loss_rate(u)
                    out_cum[rounded] = total_out
                    in_cum[rounded] = total_in
            time_us = float(interval_end)
            if event_pos < len(events) and abs(events[event_pos] - interval_end) < 1e-9:
                event_pos += 1
        missing = outputs - set(snapshots)
        if missing:
            raise RuntimeError(f"reference run missed output times {sorted(missing)}")
        return snapshots, edge_at, out_cum, in_cum


def richardson_lattice(coarse: ReferenceRun, fine: ReferenceRun,
                       c_snap: dict[int, list[float]], f_snap: dict[int, list[float]],
                       t: int) -> list[float]:
    """Richardson field on the coarse (N=coarse.n) node lattice."""
    n = coarse.n
    uc = c_snap[t]
    uf = f_snap[t]
    stride = n + 1
    result = [0.0] * (stride * stride)
    for j in range(n + 1):
        for i in range(n + 1):
            vc = coarse.node(uc, i, j)
            vf = fine.node(uf, 2 * i, 2 * j)
            result[j * stride + i] = vf + (vf - vc) / 3.0
    return result


def richardson_scalar(c_value: float, f_value: float) -> float:
    return f_value + (f_value - c_value) / 3.0


def write_csv(plan: Plan, out_path: Path, probe_lattice: int = 64,
              plan_name: str = "plan.plate") -> None:
    outputs = list(plan.outputs)
    coarse_n = probe_lattice // 2
    coarse = ReferenceRun(plan, coarse_n, 20.0)
    fine = ReferenceRun(plan, probe_lattice, 10.0)
    print(f"[ref] coarse N={coarse.n} dt={coarse.dt_us:g}us; "
          f"fine N={fine.n} dt={fine.dt_us:g}us", file=sys.stderr)
    c_snap, c_edge, c_out, c_in = coarse.run(outputs)
    f_snap, f_edge, f_out, f_in = fine.run(outputs)

    lines: list[str] = [
        "# comfort-nonlinear-reference v1",
        f"# plan={plan_name}",
        "# generator=tools/generate_nonlinear_reference.py (stdlib only)",
        f"# method=node-centred conservative 2nd-order FD + RK4; "
        f"Richardson N={coarse.n}/N={fine.n}",
        f"# probe_lattice={probe_lattice} (node rows emitted at even indices)",
        "kind,time_us,i,j,x,y,value",
    ]
    for t in outputs:
        rich = richardson_lattice(coarse, fine, c_snap, f_snap, t)
        stride = coarse.n + 1
        for j in range(coarse.n + 1):
            for i in range(coarse.n + 1):
                value = rich[j * stride + i]
                pi, pj = 2 * i, 2 * j
                x = i * plan.width / coarse.n
                y = j * plan.height / coarse.n
                lines.append(
                    f"node,{t},{pi},{pj},{x:.17g},{y:.17g},{value:.17g}"
                )
        for sensor in plan.sensors:
            value = coarse.bicubic_sample(
                rich, stride, coarse.n, sensor.x, sensor.y
            )
            lines.append(
                f"probe,{t},-1,-1,{sensor.x:.17g},{sensor.y:.17g},{value:.17g}"
            )
        lines.append(f"edge,{t},-1,-1,0,0,{richardson_scalar(c_edge[t], f_edge[t]):.17g}")
        lines.append(f"outward,{t},-1,-1,0,0,{richardson_scalar(c_out[t], f_out[t]):.17g}")
        lines.append(f"input,{t},-1,-1,0,0,{richardson_scalar(c_in[t], f_in[t]):.17g}")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[ref] wrote {out_path} ({len(lines)} lines)", file=sys.stderr)
    t = outputs[-1]
    diffs = [
        abs(fine.node(f_snap[t], 2 * i, 2 * j) - coarse.node(c_snap[t], i, j))
        for j in range(coarse.n + 1) for i in range(coarse.n + 1)
    ]
    print(f"[ref] coarse/fine max node difference at final: {max(diffs):.3e}", file=sys.stderr)
    print(
        f"[ref] final edge={richardson_scalar(c_edge[t], f_edge[t]):.12g} "
        f"outward={richardson_scalar(c_out[t], f_out[t]):.12g} "
        f"input={richardson_scalar(c_in[t], f_in[t]):.12g}",
        file=sys.stderr,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--probe-lattice", type=int, default=64)
    args = parser.parse_args(argv)
    try:
        plan = parse_plan(args.plan)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        write_csv(plan, args.output, args.probe_lattice, str(args.plan))
    except (LawError, OSError) as error:
        print(f"error=reference-generation: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
