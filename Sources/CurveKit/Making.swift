// CurveKit/Making.swift
// Curves from points, numbers and rules.

import SIMDKit

extension Curve {
    // MARK: - Bézier

    /// A Bézier curve. It begins at the first point, ends at the last one, and is pulled by those in between.
    /// - Parameters:
    ///   - points: Two for a line, three for a quadratic curve, four for a cubic one, and up to 32.
    ///   - weights: How much each point pulls. None of them may be negative.
    public init(bezier points: [Point], weights: [Double]? = nil) { self.init(beziers: [points], weights: weights.map { [$0] }) }

    /// Several Bézier curves, one after another. They may have different degrees. Each goes over a stretch of 1 of the parameter.
    public init(beziers all: [[Point]], weights: [[Double]]? = nil, isClosed: Bool = false) {
        precondition(!all.isEmpty && all.allSatisfy { !$0.isEmpty && $0.count <= 32 }, "A span has 1 to 32 points")
        let order = all.reduce(1) { max($0, $1.count) }
        var p: [Place] = []
        for (i, b) in all.enumerated() {
            p += Spans.raised(b.indices.map { k in var q = b[k].all; q.w = 1; return q * (weights?[i][k] ?? 1) }, to: order)
        }
        self.init(Spans(order: order, points: p, breaks: (0...all.count).map(Double.init), hasWeights: weights != nil, isClosed: isClosed))
    }

    /// Straight from point to point.
    public init(lines points: [Point], isClosed: Bool = false) {
        var all = zip(points, points.dropFirst()).map { [$0, $1] }
        if isClosed, let a = points.first, let b = points.last { all.append([b, a]) }
        self.init(beziers: all.isEmpty ? [points] : all, isClosed: isClosed)
    }

    /// Goes through points with a velocity at each (Hermite).
    /// - Parameter times: When it is at each point. Without them, it takes 1 from one to the next.
    public init(through points: [Point], velocities: [Point], times: [Double]? = nil) {
        precondition(points.count == velocities.count && points.count > 1, "Each point needs a velocity")
        self.init(Self.hermite(points.map { $0.all }, velocities.map { $0.all }, times ?? points.indices.map(Double.init)))
    }
    static func hermite(_ p: [Place], _ v: [Place], _ t: [Double], isClosed: Bool = false) -> Spans {
        var b: [Place] = []; b.reserveCapacity(4 * p.count)
        for i in 0..<p.count - 1 { let h = (t[i + 1] - t[i]) / 3; b += [p[i], p[i] + v[i] * h, p[i + 1] - v[i + 1] * h, p[i + 1]].map { var q = $0; q.w = 1; return q } }
        return Spans(order: 4, points: b, breaks: t, isClosed: isClosed)
    }

    /// `coefficients[0] + coefficients[1] t + coefficients[2] t² + …`
    public init(polynomial coefficients: [Point], over range: ClosedRange<Double> = 0...1) {
        precondition(1...32 ~= coefficients.count, "A polynomial has 1 to 32 coefficients")
        let n = coefficients.count - 1, l = range.upperBound - range.lowerBound
        // As powers of the way through the range, and those as points.
        var c = coefficients.map { $0.all }
        for i in 0..<max(n, 0) { for k in stride(from: n - 1, through: i, by: -1) { c[k] += c[k + 1] * range.lowerBound } }
        var power = 1.0
        for k in 0...n { c[k] *= power; power *= l }
        let points = (0...n).map { i in
            var sum = Place.zero, share = 1.0
            for k in 0...i { sum += c[k] * share; if k < n { share *= Double(i - k) / Double(n - k) } }
            sum.w = 1; return sum
        }
        self.init(Spans(order: n + 1, points: points, breaks: [range.lowerBound, range.upperBound]))
    }

    // MARK: - B-splines

    /// A B-spline, or a NURBS curve if there are weights. Points pull it, and it is smooth everywhere: with a degree of 3, also its curvature is.
    /// - Parameters:
    ///   - knots: As many as points, the degree and one more, none smaller than the one before. Without them it goes evenly from the first point to the last.
    ///   - isClosed: Whether it goes around. Then there is no need of knots.
    public init(pulledBy points: [Point], degree: Int = 3, knots: [Double]? = nil, weights: [Double]? = nil, isClosed: Bool = false) {
        var p = points.indices.map { k in var q = points[k].all; q.w = 1; return q * (weights?[k] ?? 1) }
        let d = min(max(degree, 1), 15, isClosed ? 15 : max(points.count - 1, 1)), u: [Double]
        if p.count == 1 { p.append(p[0]) }
        if isClosed {
            for i in 0..<d { p.append(p[i]) }
            u = (0..<p.count + d + 1).map { Double($0 - d) }
        } else if let knots {
            precondition(knots.count == p.count + d + 1, "A B-spline has as many knots as points, its degree and one more")
            u = knots
        } else { u = (0..<p.count + d + 1).map { Double(min(max($0 - d, 0), p.count - d)) } }
        self.init(Self.bezier(p, u, d, hasWeights: weights != nil, isClosed: isClosed))
    }
    /// Takes a B-spline apart: each control point of a span is the spline's polar form (blossom) at the ends of the span.
    static func bezier(_ p: [Place], _ u: [Double], _ d: Int, hasWeights: Bool, isClosed: Bool) -> Spans {
        var all: [Place] = [], breaks = [u[d]], w = [Place](repeating: .zero, count: d + 1)
        for s in d..<p.count where u[s + 1] > u[s] {
            let a = u[s], b = u[s + 1]
            for k in 0...d {
                for i in 0...d { w[i] = p[s - d + i] }
                for r in 0..<d {
                    let x = r < d - k ? a : b
                    for i in stride(from: d, to: r, by: -1) {
                        let low = u[s - d + i], high = u[s + i - r]
                        w[i] = high > low ? w[i - 1].mixed(w[i], (x - low) / (high - low)) : w[i]
                    }
                }
                all.append(w[d])
            }
            breaks.append(b)
        }
        return Spans(order: d + 1, points: all, breaks: breaks, hasWeights: hasWeights, isClosed: isClosed)
    }

    // MARK: - Rules

    /// Any curve that is known as a function, with spans of degree 5 that are nowhere farther from it than a tolerance.
    /// - Parameter function: Returns a place, and the first and second derivative there.
    public init(over range: ClosedRange<Double>, tolerance: Double = 1e-6, isClosed: Bool = false, _ function: (Double) -> (point: Point, velocity: Point, acceleration: Point)) {
        self.init(Self.fitted(range, tolerance, isClosed: isClosed) { let f = function($0); return (f.point.all, f.velocity.all, f.acceleration.all) })
    }
    static func fitted(_ range: ClosedRange<Double>, _ tolerance: Double, pieces: Int = 1, isClosed: Bool = false, _ f: (Double) -> (Place, Place, Place)) -> Spans {
        typealias End = (t: Double, f: (Place, Place, Place))
        var points: [Place] = [], breaks = [range.lowerBound]
        func add(_ a: End, _ b: End, _ depth: Int) {
            let h = b.t - a.t, m = (a.t + b.t) / 2
            let v = a.f.1 * h / 5, w = b.f.1 * h / 5, x = a.f.2 * h * h / 20, y = b.f.2 * h * h / 20
            var p = [a.f.0, a.f.0 + v, a.f.0 + v * 2 + x, b.f.0 - w * 2 + y, b.f.0 - w, b.f.0]
            for i in 0..<6 { p[i].w = 1 }
            let far = [0.25, 0.5, 0.75].reduce(0) { max($0, (Spans.place(p.span, $1) - f(a.t + h * $1).0).xyz.length) }
            if depth > 0, far > tolerance * 0.7 || !far.isFinite { let c: End = (m, f(m)); add(a, c, depth - 1); add(c, b, depth - 1); return }
            points += p; breaks.append(b.t)
        }
        var last: End = (range.lowerBound, f(range.lowerBound))
        for i in 1...max(pieces, 1) {
            let t = i == pieces ? range.upperBound : range.lowerBound + (range.upperBound - range.lowerBound) * Double(i) / Double(pieces), next: End = (t, f(t))
            add(last, next, 14); last = next
        }
        return Spans(order: 6, points: points, breaks: breaks, isClosed: isClosed)
    }

    // MARK: - Circles

    /// A part of an ellipse, exactly. The parameter is the angle gone since the start, exactly where spans begin and in their middle, and close to it in between.
    /// - Parameters:
    ///   - axes: Where it is at an angle of 0 and at a quarter of a turn, seen from the middle.
    ///   - angles: In radians, from the first axis towards the second.
    public init(around middle: Point, axes: (Point, Point), from start: Double = 0, to end: Double = 2 * .pi) {
        let turn = end - start, n = max(Int((turn.magnitude / (.pi / 2) - 1e-9).rounded(.up)), 1), step = turn / Double(n), w = Maths.sineAndCosine(step / 2).cosine
        func at(_ a: Double, _ r: Double) -> Place { let (s, c) = Maths.sineAndCosine(a); return middle.all + (axes.0.all * c + axes.1.all * s) * r }
        var p: [Place] = []
        for i in 0..<n {
            let a = start + step * Double(i)
            for (x, r, w) in [(a, 1, 1), (a + step / 2, 1 / w, w), (a + step, 1, 1)] { var q = at(x, r); q.w = 1; p.append(q * w) }
        }
        let isClosed = turn.magnitude > 2 * .pi - 1e-9
        if isClosed { p[p.count - 1] = p[0] }
        self.init(Spans(order: 3, points: p, breaks: (0...n).map { step.magnitude * Double($0) }, hasWeights: true, isClosed: isClosed))
    }
}
