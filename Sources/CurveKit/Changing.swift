// CurveKit/Changing.swift
// Curves made of other curves.

import SIMDKit

extension Curve {
    /// A part of it, which goes over the same parameters as before. For a closed curve it may go on past the end.
    public subscript(range: ClosedRange<Double>) -> Curve {
        let l = spans.end - spans.start
        var a = range.lowerBound, points: [Place] = []
        if isClosed { a -= ((a - spans.start) / l).rounded(.down) * l }
        a = min(max(a, spans.start), spans.end)
        let shift = range.lowerBound - a, end = isClosed ? min(range.upperBound - shift, a + l) : min(max(range.upperBound, a), spans.end)
        var breaks = [a + shift], round = 0.0
        while true {
            for i in 0..<count {
                let x = spans.breaks[i] + round, y = spans.breaks[i + 1] + round, h = y - x
                if y <= a || x >= end || h <= 0 { continue }
                let u = max((a - x) / h, 0), v = min((end - x) / h, 1)
                points += spans.stretch(i, u, v); breaks.append(min(y, end) + shift)
            }
            round += l
            if !isClosed || spans.start + round >= end { break }
        }
        if points.isEmpty { let (i, u) = spans.find(a); points = [Place](repeating: spans.place(i, u), count: spans.order); breaks.append(a + shift) }
        return Curve(Spans(order: spans.order, points: points, breaks: breaks, hasWeights: hasWeights))
    }
    /// What is before a parameter, and what is after it.
    public func split(at t: Double) -> (Curve, Curve) { (self[range.lowerBound...max(t, range.lowerBound)], self[min(t, range.upperBound)...range.upperBound]) }

    /// The same way, from its end to its beginning.
    public func reversed() -> Curve {
        var s = spans
        s.points.reverse(); s.breaks = spans.breaks.reversed().map { spans.start + spans.end - $0 }
        return Curve(s)
    }
    /// This curve and then another one. Its parameters go on where these end.
    public func appending(_ other: Curve, isClosed: Bool = false) -> Curve {
        let n = max(spans.order, other.spans.order), a = spans.raised(to: n), b = other.spans.raised(to: n), shift = a.end - b.start
        return Curve(Spans(order: n, points: a.points + b.points, breaks: a.breaks + b.breaks.dropFirst().map { $0 + shift }, hasWeights: a.hasWeights || b.hasWeights, isClosed: isClosed))
    }
    /// The same curve in the same time, over other parameters.
    public func over(_ range: ClosedRange<Double>) -> Curve {
        var s = spans
        let k = (range.upperBound - range.lowerBound) / max(spans.end - spans.start, 1e-300)
        s.breaks = spans.breaks.map { range.lowerBound + ($0 - spans.start) * k }; s.breaks[count] = range.upperBound
        return Curve(s)
    }
    /// The same curve with more control points.
    public func raised(toDegree n: Int) -> Curve { Curve(spans.raised(to: min(n, 31) + 1)) }

    /// Moved, turned, stretched or slanted: each point of it is `x * p.x + y * p.y + z * p.z + offset`.
    public func mapped(x: Point, y: Point, z: Point? = nil, offset: Point) -> Curve {
        var s = spans
        let (a, b, c, d) = (x.all, y.all, z?.all ?? Place(0, 0, 1, 0), offset.all)
        for i in s.points.indices { let p = s.points[i]; var q = a * p.x; q += b * p.y; q += c * p.z; q += d * p.w; q.w = p.w; s.points[i] = q }
        return Curve(s)
    }

    /// Another curve that is nowhere farther from this one than a tolerance, with spans that are cubic and have no weights: what SVG, fonts and most programs know.
    /// Corners stay corners. A curve that is like that already is returned as it is.
    public func cubic(tolerance: Double = 1e-4) -> Curve {
        if degree <= 3, !hasWeights { return Curve(spans.raised(to: 4)) }
        var points: [Place] = [], breaks = [spans.start]
        for i in 0..<count {
            func add(_ a: Double, _ b: Double, _ depth: Int) {
                let h = (b - a) * (spans.breaks[i + 1] - spans.breaks[i]) / 3, p = spans.derivatives(i, a), q = spans.derivatives(i, b), m = (a + b) / 2
                var c = [p.0, p.0 + p.1 * h, q.0 - q.1 * h, q.0]
                for k in 0..<4 { c[k].w = 1 }
                let far = [0.25, 0.5, 0.75].reduce(0) { max($0, (Spans.place(c.span, $1).xyz - spans.seen(i, a + (b - a) * $1)).length) }
                if depth > 0, far > tolerance { add(a, m, depth - 1); add(m, b, depth - 1); return }
                points += c; breaks.append(parameter(i, b))
            }
            add(0, 1, 16)
        }
        return Curve(Spans(order: 4, points: points, breaks: breaks, isClosed: isClosed))
    }

    /// A curve beside this one in a plane, always as far away from it: to the side of ``normal(at:)``, or to the other one if the distance is negative.
    ///
    /// Where this curve bends more than the distance allows, the other one has a tip and turns back for a while, as the rule says.
    public func offset(by distance: Double, tolerance: Double = 1e-6) -> Curve {
        precondition(Point.dimensions == 2, "What is beside a curve is only known in a plane")
        var s: Spans?
        for i in 0..<count {
            let one = Self.fitted(spans.breaks[i]...spans.breaks[i + 1], tolerance) { t in
                let d = spans.derivatives(i, (t - spans.breaks[i]) / (spans.breaks[i + 1] - spans.breaks[i]))
                let l = max(d.1.length, 1e-12), n = d.1.left / l, l2 = l * l, c = d.1.turn(d.2), k = c / (l2 * l)
                // The bend changes along the way, too.
                let c1 = d.1.turn(d.3), l1 = d.1.dot(d.2) / l, k1 = c1 / (l2 * l) - 3 * k * l1 / l, f = 1 - distance * k
                return (d.0 + n * distance, d.1 * f, d.2 * f - d.1 * (distance * k1))
            }
            if s == nil { s = one } else { s?.points += one.points; s?.breaks += one.breaks.dropFirst() }
        }
        s?.isClosed = isClosed
        return Curve(s!)
    }

    /// The same way with even speed: the parameter is the length.
    public func evenly(tolerance: Double = 1e-6) -> Curve {
        let way = measured(tolerance: tolerance / 4), l = way.length
        if l <= 0 { return self }
        var s: Spans?
        // Spans stay apart, so that corners stay corners.
        let cuts = spans.breaks.map { way.length(to: $0) }
        for i in 0..<count where cuts[i + 1] > cuts[i] {
            let h = spans.breaks[i + 1] - spans.breaks[i]
            let one = Self.fitted(cuts[i]...cuts[i + 1], tolerance / 2) { x in
                let t = x <= cuts[i] ? spans.breaks[i] : x >= cuts[i + 1] ? spans.breaks[i + 1] : way.parameter(at: x)
                let d = spans.derivatives(i, min(max((t - spans.breaks[i]) / h, 0), 1)), v = max(d.1.squared, 1e-24), a = d.1.dot(d.2)
                return (d.0, d.1 / v.squareRoot(), (d.2 - d.1 * (a / v)) / v)
            }
            if s == nil { s = one } else { s?.points += one.points; s?.breaks += one.breaks.dropFirst() }
        }
        s?.isClosed = isClosed
        return Curve(s ?? spans)
    }
}
