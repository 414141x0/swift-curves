// CurveKit/Measuring.swift
// What can be asked about a curve as a whole.

import SIMDKit

/// How far it is along a curve. Making it takes longer than asking it, so keep it as long as the curve stays the same.
///
///     let way = curve.measured()
///     way.length
///     curve[way.parameter(at: 10)]     // 10 from the beginning
public struct CurveLength: Equatable, Sendable {
    /// The parameter as a curve over the length.
    let times: Spans
    public var length: Double { times.end }
    /// The parameter after a length from the beginning.
    public func parameter(at length: Double) -> Double { let (i, u) = times.find(length); return times.place(i, u).x }
    /// How far it is from the beginning to a parameter.
    public func length(to t: Double) -> Double {
        var low = 0, high = times.count
        while high - low > 1 { let m = (low + high) / 2; if times.points[m * 4].x <= t { low = m } else { high = m } }
        var a = 0.0, b = 1.0
        for _ in 0..<60 { let m = (a + b) / 2; if times.place(low, m).x <= t { a = m } else { b = m } }
        return times.breaks[low] + (times.breaks[low + 1] - times.breaks[low]) * (a + b) / 2
    }
}

/// A part of a span, and what no place of it is nearer than.
private struct Part { let span: Int, a: Double, b: Double, points: [Place], least: Double }

extension Curve {
    // MARK: - Length

    private func speed(_ i: Int, _ u: Double) -> Double { spans.derivatives(i, u).1.length * (spans.breaks[i + 1] - spans.breaks[i]) }
    /// Goes through pieces so short that one integral gives their length. `body` gets the span, both ends in it, and the length.
    private func pieces(_ tolerance: Double, _ body: (Int, Double, Double, Double) -> Void) {
        for i in 0..<count {
            func go(_ a: Double, _ b: Double, _ whole: Double, _ depth: Int) {
                let m = (a + b) / 2, x = Gauss.integral(a, m) { speed(i, $0) }, y = Gauss.integral(m, b) { speed(i, $0) }
                if depth == 0 || (x + y - whole).magnitude <= tolerance { body(i, a, m, x); body(i, m, b, y); return }
                go(a, m, x, depth - 1); go(m, b, y, depth - 1)
            }
            go(0, 1, Gauss.integral(0, 1) { speed(i, $0) }, 40)
        }
    }
    private var size: Double { let b = bounds; return max((b.high - b.low).length, 1e-300) }
    /// How long it is.
    public var length: Double {
        if degree == 1, !hasWeights { return (0..<count).reduce(0) { $0 + (spans.points[2 * $1 + 1] - spans.points[2 * $1]).xyz.length } }
        var sum = 0.0
        pieces(size * 1e-11) { sum += $3 }
        return sum
    }
    /// Its length, and where it is after each part of it.
    /// - Parameter tolerance: How far a place found with it may be from the right one.
    public func measured(tolerance: Double = 1e-6) -> CurveLength {
        var points: [Place] = [], breaks = [0.0], sum = 0.0
        pieces(size * 1e-11) { i, a, b, l in
            // The parameter over the length, as cubic spans that have the right slope at their ends.
            func go(_ a: Double, _ b: Double, _ l: Double, _ depth: Int) {
                if l <= 0 { return }
                let k = 1 / (spans.breaks[i + 1] - spans.breaks[i]), m = (a + b) / 2, half = Gauss.integral(a, m) { speed(i, $0) }
                let from = parameter(i, a), to = parameter(i, b), x = min(l / max(speed(i, a), 1e-300) / k, 3 * (to - from)), y = min(l / max(speed(i, b), 1e-300) / k, 3 * (to - from))
                let p = [from, from + x / 3, to - y / 3, to].map { Place($0, 0, 0, 1) }
                let miss = (Spans.place(p.span, half / l).x - parameter(i, m)).magnitude * speed(i, m) * k
                if depth > 0, miss > tolerance { go(a, m, half, depth - 1); go(m, b, l - half, depth - 1); return }
                points += p; sum += l; breaks.append(sum)
            }
            go(a, b, l, 30)
        }
        if points.isEmpty { points = [Double](repeating: spans.start, count: 4).map { Place($0, 0, 0, 1) }; breaks.append(0) }
        return CurveLength(times: Spans(order: 4, points: points, breaks: breaks, isClosed: false))
    }

    // MARK: - Room

    /// Where it is smallest and greatest on each axis.
    public var boundingBox: (low: Point, high: Point) { let b = bounds; return (Point(b.low), Point(b.high)) }
    var bounds: (low: Place, high: Place) {
        var low = spans.seen(0, 0), high = low
        for i in 0..<count {
            for u in [0.0, 1] { let p = spans.seen(i, u); low = low.least(p); high = high.most(p) }
            for k in 0..<Point.dimensions {
                // Only where a control point is farther out can the curve be so too.
                let isIn = (0..<spans.order).allSatisfy { let p = spans.points[i * spans.order + $0], v = hasWeights ? p[k] / p.w : p[k]; return v >= low[k] && v <= high[k] }
                if !isIn { for u in spans.slope(i, k).roots { let p = spans.seen(i, u); low = low.least(p); high = high.most(p) } }
            }
        }
        return (low, high)
    }
    /// Where it turns around on an axis: 0 is x, 1 is y.
    public func extrema(on axis: Int) -> [Double] { (0..<count).flatMap { i in spans.slope(i, axis).roots.map { parameter(i, $0) } } }

    /// Where it goes over from turning one way to turning the other way, in a plane.
    public var inflections: [Double] {
        if degree < 2 { return [] }
        return (0..<count).flatMap { i -> [Double] in
            let x = spans.slope(i, 0), y = spans.slope(i, 1), c = x * y.slope - y * x.slope
            return c.roots.filter { u in
                let e = 1e-6
                return u > e && u < 1 - e && c(u - e) * c(u + e) < 0
            }.map { parameter(i, $0) }
        }
    }

    /// The area inside of a closed curve in a plane. It is positive if it goes around from x to y. An open one is closed by a line.
    public var area: Double {
        var sum = 0.0
        for i in 0..<count {
            let h = spans.breaks[i + 1] - spans.breaks[i], n = hasWeights ? 4 : 1
            for k in 0..<n { sum += Gauss.integral(Double(k) / Double(n), Double(k + 1) / Double(n)) { u in let d = spans.derivatives(i, u); return d.0.turn(d.1) * h } }
        }
        return (sum + spans.seen(count - 1, 1).turn(spans.seen(0, 0))) / 2
    }
    /// How often it goes around a point in a plane, from x to y. The point is inside if that isn't 0. An open curve is closed by a line.
    public func windings(around point: Point) -> Int {
        let p = point.all
        var n = 0
        /// Counts what crosses the line from the point to the right.
        func cross(_ a: Double, _ b: Double, _ x: () -> Double) { if (a <= p.y) != (b <= p.y), x() > p.x { n += b > a ? 1 : -1 } }
        for i in 0..<count {
            let b = spans.points[i * spans.order..<(i + 1) * spans.order]
            if b.allSatisfy({ $0.y <= p.y * $0.w }) || b.allSatisfy({ $0.y > p.y * $0.w }) || b.allSatisfy({ $0.x <= p.x * $0.w }) { continue }
            let y = Bernstein(b.map { $0.y - p.y * $0.w }), cuts = [0] + y.slope.roots.filter { $0 > 0 && $0 < 1 } + [1]
            for (u, v) in zip(cuts, cuts.dropFirst()) {
                let a = spans.seen(i, u).y, c = spans.seen(i, v).y
                if (a <= p.y) == (c <= p.y) { continue }
                // Between two turns there is one crossing.
                var low = u, high = v
                for _ in 0..<52 { let m = (low + high) / 2; if (spans.seen(i, m).y <= p.y) == (a <= p.y) { low = m } else { high = m } }
                cross(a, c) { spans.seen(i, (low + high) / 2).x }
            }
        }
        let a = spans.seen(count - 1, 1), b = spans.seen(0, 0)
        cross(a.y, b.y) { a.x + (b.x - a.x) * (p.y - a.y) / (b.y - a.y) }
        return n
    }

    // MARK: - Nearest

    /// The place of a curve that is nearest to a point.
    public struct Nearest: Equatable, Sendable {
        public let parameter: Double, point: Point, distance: Double
    }
    /// The nearest place there is, however often the curve comes near.
    public func nearest(to point: Point) -> Nearest {
        let p = point.all
        /// No place of a part is nearer than this: its points are within the greatest distance of its control points from the line between its ends.
        func least(_ q: borrowing Swift.Span<Place>) -> Double {
            func at(_ i: Int) -> Place { hasWeights ? q[i].seen : q[i].xyz }
            let a = at(0), d = at(q.count - 1) - a, l = d.squared, k = l > 0 ? 1 / l : 0
            func far(_ x: Place) -> Double { let o = x - a; return (o - d * min(max(o.dot(d) * k, 0), 1)).squared }
            var most = 0.0
            for i in 1..<max(q.count - 1, 1) { most = max(most, far(at(i))) }
            return max(far(p).squareRoot() - most.squareRoot(), 0)
        }
        var best = (span: 0, u: 0.0, distance: Double.infinity)
        func look(_ i: Int, _ u: Double) { let d = (spans.seen(i, u) - p).length; if d < best.distance { best = (i, u, d) } }
        for i in 0..<count { look(i, 0) }
        look(count - 1, 1)
        var parts: [Part] = []
        let all = spans.points.span
        for i in 0..<count {
            let l = least(all.extracting(i * spans.order..<(i + 1) * spans.order))
            if l < best.distance { parts.append(Part(span: i, a: 0, b: 1, points: Array(spans.points[i * spans.order..<(i + 1) * spans.order]), least: l)) }
        }
        parts.sort { $0.least > $1.least }
        var work = 0
        while let part = parts.popLast() {
            // From the middle of a circle, everything is equally near. After a while, a millionth more or less doesn't matter.
            work += 1
            if part.least >= best.distance * (work > 500 ? 1 - 1e-6 : 1 - 1e-13) { continue }
            // The way to the point is at a right angle there (Newton's method).
            var u = (part.a + part.b) / 2, isDone = false
            let h = spans.breaks[part.span + 1] - spans.breaks[part.span]
            for _ in 0..<12 {
                let d = spans.derivatives(part.span, u), o = d.0 - p, f = o.dot(d.1) * h, s = (d.1.squared + o.dot(d.2)) * h * h
                if s <= 0 { break }
                let next = min(max(u - f / s, part.a), part.b), step = (next - u).magnitude
                u = next
                if step < 1e-15 { isDone = true; break }
            }
            look(part.span, u)
            if part.b - part.a < 1e-9 || isDone && part.least >= best.distance - 1e-12 * max(best.distance, 1e-3) { continue }
            let m = (part.a + part.b) / 2
            for isFirst in [true, false] {
                var q = part.points
                Spans.split(&q, 0.5, keepsFirst: isFirst)
                let l = least(q.span)
                if l < best.distance { parts.append(Part(span: part.span, a: isFirst ? part.a : m, b: isFirst ? m : part.b, points: q, least: l)) }
            }
            if parts.count > 1, parts[parts.count - 1].least > parts[parts.count - 2].least { parts.swapAt(parts.count - 1, parts.count - 2) }
        }
        return Nearest(parameter: parameter(best.span, best.u), point: Point(spans.seen(best.span, best.u)), distance: best.distance)
    }

    // MARK: - Where curves meet

    /// Where two curves meet, as parameters of this one and of the other one. Where they lie on each other, only some places are found.
    public func intersections(with other: Curve, tolerance: Double = 1e-9) -> [(Double, Double)] {
        var found: [(Double, Double)] = []
        for i in 0..<count { for k in 0..<other.count { meet(i, 0, 1, other, k, 0, 1, tolerance, &found) } }
        return Self.once(found, self, other)
    }
    /// Where the curve meets itself, as two parameters, the smaller one first. Ends that lie on each other don't count.
    public func selfIntersections(tolerance: Double = 1e-9) -> [(Double, Double)] {
        // A piece that goes only one way on both axes can't meet itself.
        var pieces: [(Int, Double, Double)] = [], found: [(Double, Double)] = []
        for i in 0..<count {
            let cuts = ([0, 1] + (0..<Point.dimensions).flatMap { spans.slope(i, $0).roots }).sorted()
            for (a, b) in zip(cuts, cuts.dropFirst()) where b - a > 1e-12 { pieces.append((i, a, b)) }
        }
        for a in pieces.indices { for b in pieces.indices where b > a { meet(pieces[a].0, pieces[a].1, pieces[a].2, self, pieces[b].0, pieces[b].1, pieces[b].2, tolerance, &found) } }
        let whole = spans.end - spans.start, near = 1e-6 * whole
        return Self.once(found.filter { let d = ($0.0 - $0.1).magnitude; return d > near && d < whole - near }, self, self)
    }
    private static func once(_ all: [(Double, Double)], _ a: Curve, _ b: Curve) -> [(Double, Double)] {
        let x = 1e-7 * (a.spans.end - a.spans.start), y = 1e-7 * (b.spans.end - b.spans.start)
        var kept: [(Double, Double)] = []
        for p in all.sorted(by: { $0 < $1 }) where !kept.contains(where: { ($0.0 - p.0).magnitude < x && ($0.1 - p.1).magnitude < y }) { kept.append(p) }
        return kept
    }
    private func meet(_ i: Int, _ a: Double, _ b: Double, _ o: Curve, _ k: Int, _ c: Double, _ d: Double, _ tolerance: Double, _ found: inout [(Double, Double)]) {
        func room(_ s: Spans, _ p: [Place]) -> (Place, Place) { let all = s.hasWeights ? p.map { $0.seen } : p.map { $0.xyz }; return all.dropFirst().reduce((all[0], all[0])) { ($0.0.least($1), $0.1.most($1)) } }
        var stack = [(a, b, c, d)], work = 0
        while let (a, b, c, d) = stack.popLast() {
            work += 1
            if work > 20_000 { return }
            let x = room(spans, spans.stretch(i, a, b)), y = room(o.spans, o.spans.stretch(k, c, d))
            if !(0..<Point.dimensions).allSatisfy({ x.0[$0] <= y.1[$0] + tolerance && y.0[$0] <= x.1[$0] + tolerance }) { continue }
            let u = (a + b) / 2, v = (c + d) / 2
            // Newton's method on where both are at the same place, as soon as they are nearly straight.
            if let r = touch(i, u, o, k, v, tolerance), r.0 >= a - 1e-9, r.0 <= b + 1e-9, r.1 >= c - 1e-9, r.1 <= d + 1e-9 {
                let p = (parameter(i, min(max(r.0, 0), 1)), o.parameter(k, min(max(r.1, 0), 1)))
                if !found.contains(where: { ($0.0 - p.0).magnitude < 1e-9 && ($0.1 - p.1).magnitude < 1e-9 }) { found.append(p) }
                if b - a < 1e-3, d - c < 1e-3 { continue }
            }
            if b - a < 1e-7, d - c < 1e-7 { continue }
            stack.append((u, b, v, d)); stack.append((u, b, c, v)); stack.append((a, u, v, d)); stack.append((a, u, c, v))
        }
    }
    private func touch(_ i: Int, _ u: Double, _ o: Curve, _ k: Int, _ v: Double, _ tolerance: Double) -> (Double, Double)? {
        var u = u, v = v
        let g = spans.breaks[i + 1] - spans.breaks[i], h = o.spans.breaks[k + 1] - o.spans.breaks[k]
        for _ in 0..<16 {
            let p = spans.derivatives(i, u), q = o.spans.derivatives(k, v), e = q.0 - p.0
            if e.length <= tolerance * 1e-3 { return (u, v) }
            let a = p.1 * g, b = q.1 * h, aa = a.squared, ab = a.dot(b), bb = b.squared, det = aa * bb - ab * ab
            if det < 1e-18 * aa * bb || det == 0 { return nil }
            let x = (e.dot(a) * bb - e.dot(b) * ab) / det, y = (e.dot(a) * ab - e.dot(b) * aa) / det
            u += x; v += y
            if !(-0.5...1.5 ~= u && -0.5...1.5 ~= v) { return nil }
            if x.magnitude + y.magnitude < 1e-15 { break }
        }
        return (spans.seen(i, min(max(u, 0), 1)) - o.spans.seen(k, min(max(v, 0), 1))).length <= tolerance ? (u, v) : nil
    }
}
