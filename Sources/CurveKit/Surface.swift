// CurveKit/Surface.swift
// Surfaces made of curves.

import SIMDKit

/// A smooth surface in space.
///
///     let vase = Surface(turning: outline, around: SIMD3(0, 1, 0))
///     let mesh = vase.mesh(across: 48, along: 32)
///
/// It is a grid of Bézier patches, with weights if it needs them, so a sphere is a sphere.
public struct Surface<Point: CurvePoint>: Equatable, Sendable {
    /// Curves along `v`, one for each control point along `u`: `order.u` of them for each patch.
    private var curves: [Spans]
    private var across: Spans
    /// - Parameters:
    ///   - across: Spans whose shape along `u` is taken; its points aren't.
    private init(_ curves: [Spans], across: Spans) { self.curves = curves; self.across = across }

    public var u: ClosedRange<Double> { across.start...across.end }
    public var v: ClosedRange<Double> { curves[0].start...curves[0].end }
    private var hasWeights: Bool { across.hasWeights || curves[0].hasWeights }

    // MARK: - Making one

    /// A B-spline surface, or a NURBS surface if there are weights: rows of points that pull it.
    /// - Parameter points: One row for each step along `u`, all of the same length along `v`.
    public init(pulledBy points: [[Point]], degree: (u: Int, v: Int) = (3, 3), knots: (u: [Double]?, v: [Double]?) = (nil, nil), weights: [[Double]]? = nil, isClosed: (u: Bool, v: Bool) = (false, false)) {
        precondition(!points.isEmpty && points.allSatisfy { $0.count == points[0].count && !$0.isEmpty }, "Rows are of the same length")
        // First each row becomes a curve along v, and then their control points are taken along u.
        let rows = points.indices.map { i in Curve<Point>(pulledBy: points[i], degree: degree.v, knots: knots.v, weights: weights?[i], isClosed: isClosed.v).spans }
        self.init(crossing: rows) { p in Self.pulled(p, degree.u, knots.u, isClosed.u) }
    }
    /// Smooth through a grid of points.
    public init(through points: [[Point]], isClosed: (u: Bool, v: Bool) = (false, false)) {
        // Times are the same for all rows, so that they fit together.
        let rows = points.map { Curve<Point>(through: $0, .smooth(alpha: 0), isClosed: isClosed.v).spans }
        self.init(crossing: rows) { p in Curve<Point>(through: p.map { Point($0) }, .smooth(alpha: 0), isClosed: isClosed.u).spans }
    }
    /// Through curves, one after another, as the skin of a boat over its ribs.
    public init(over curves: [Curve<Point>]) {
        let rows = Self.matched(curves)
        self.init(crossing: rows) { p in Curve<Point>(through: p.map { Point($0) }, .smooth(alpha: 0)).spans }
    }
    /// Straight lines from one curve to another.
    public init(from a: Curve<Point>, to b: Curve<Point>) {
        let rows = Self.matched([a, b])
        self.init(rows, across: Spans(order: 2, points: [], breaks: [0, 1], hasWeights: false))
        if rows[0].hasWeights || rows[1].hasWeights { across.hasWeights = true }
    }
    /// Turns a curve around an axis.
    /// - Parameter angle: In radians. It is all the way around if nothing else is said.
    public init(turning curve: Curve<Point>, around axis: Point, through origin: Point = Point(SIMD4<Double>.zero), by angle: Double = 2 * .pi) {
        let z = axis.all.unit, o = origin.all, s = curve.spans
        let circle = Curve<SIMD2<Double>>(around: .zero, axes: (SIMD2(1, 0), SIMD2(0, 1)), to: angle).spans
        // Each control point goes around the axis on a circle of its own.
        let rows = circle.points.map { c -> Spans in
            var r = s
            for i in s.points.indices {
                let p = s.points[i], q = p.xyz - o * p.w, up = z * q.dot(z), x = q - up, y = z.cross(x)
                var n = x * c.x; n += y * c.y; n += (up + o * p.w) * c.w; n.w = p.w * c.w
                r.points[i] = n
            }
            r.hasWeights = true
            return r
        }
        self.init(rows, across: circle)
    }
    /// Moves an outline along a path. It turns with the path, and never around it (rotation minimizing frames).
    /// - Parameters:
    ///   - outline: In a plane. Its x goes to the side, and its y up.
    ///   - up: Which way its y is at the beginning.
    ///   - steps: How often it is put onto the path. In between, the surface is smooth.
    public init(moving outline: Curve<some CurvePoint>, along path: Curve<Point>, up: Point = Point(SIMD4(0, 1, 0, 0)), steps: Int = 32) {
        let n = max(steps, 2), frames = path.frames(count: path.isClosed ? n + 1 : n, up: up)
        let rows = (path.isClosed ? Array(frames.dropLast()) : frames).map { f -> Spans in
            var s = outline.spans
            for i in s.points.indices { let p = s.points[i]; var q = f.side.all * p.x; q += f.up.all * p.y; q += f.point.all * p.w; q.w = p.w; s.points[i] = q }
            return s
        }
        self.init(crossing: rows) { p in
            if p.contains(where: { $0.w != 1 }) { return Self.smoothed(p, path.isClosed) }
            return Curve<Point>(through: p.map { Point($0) }, .smooth(alpha: 0), isClosed: path.isClosed).spans
        }
    }

    /// Makes curves along `u` through, or pulled by, each column of control points.
    private init(crossing rows: [Spans], _ make: ([Place]) -> Spans) {
        let columns = rows[0].points.indices.map { k in make(rows.map { $0.points[k] }) }
        let first = columns[0]
        curves = first.points.indices.map { i in
            var s = rows[0]
            for k in s.points.indices { s.points[k] = columns[k].points[i] }
            s.hasWeights = rows.contains { $0.hasWeights }
            return s
        }
        across = first; across.hasWeights = curves[0].hasWeights
    }
    private static func pulled(_ p: [Place], _ degree: Int, _ knots: [Double]?, _ isClosed: Bool) -> Spans {
        // Points with weights go through as they are.
        var p = p
        let d = min(max(degree, 1), 15, isClosed ? 15 : max(p.count - 1, 1)), u: [Double]
        if p.count == 1 { p.append(p[0]) }
        if isClosed { for i in 0..<d { p.append(p[i]) }; u = (0..<p.count + d + 1).map { Double($0 - d) } }
        else if let knots { u = knots } else { u = (0..<p.count + d + 1).map { Double(min(max($0 - d, 0), p.count - d)) } }
        return Curve<Point>.bezier(p, u, d, hasWeights: true, isClosed: isClosed)
    }
    /// Smooth through places with weights: the weights are a curve of their own.
    private static func smoothed(_ p: [Place], _ isClosed: Bool) -> Spans {
        var s = Curve<SIMD3<Double>>(through: p.map { SIMD3($0.x, $0.y, $0.z) }, .smooth(alpha: 0), isClosed: isClosed).spans
        let w = Curve<SIMD2<Double>>(through: p.indices.map { SIMD2(Double($0), p[$0].w) }, .smooth(alpha: 0), isClosed: isClosed).spans
        if w.points.count == s.points.count { for i in s.points.indices { s.points[i].w = w.points[i].y } }
        s.hasWeights = true
        return s
    }
    /// The same curves with the same degree and the same spans.
    private static func matched(_ all: [Curve<Point>]) -> [Spans] {
        precondition(!all.isEmpty, "A surface needs a curve")
        let order = all.reduce(2) { max($0, $1.spans.order) }, unit = all.map { $0.over(0...1).spans.raised(to: order) }
        var breaks: [Double] = []
        for b in unit.flatMap({ $0.breaks }).sorted() where breaks.last.map({ b - $0 > 1e-9 }) ?? true { breaks.append(b) }
        breaks[breaks.count - 1] = 1
        return unit.map { s in
            var points: [Place] = []
            for (a, b) in zip(breaks, breaks.dropFirst()) {
                let i = s.find((a + b) / 2).span, h = s.breaks[i + 1] - s.breaks[i]
                points += s.stretch(i, max((a - s.breaks[i]) / h, 0), min((b - s.breaks[i]) / h, 1))
            }
            return Spans(order: order, points: points, breaks: breaks, hasWeights: s.hasWeights, isClosed: s.isClosed)
        }
    }

    // MARK: - At a place

    /// A place on a surface, the way it goes from there along `u` and along `v`, and which way is out.
    public struct Sample: Equatable, Sendable { public let point: Point, alongU: Point, alongV: Point, normal: Point }

    public subscript(u: Double, v: Double) -> Point { let p = places(u, v).0; return Point(hasWeights ? p.seen : p.xyz) }

    /// The place, and the derivatives along u and v, with weights.
    private func places(_ u: Double, _ v: Double) -> (Place, Place, Place) {
        let (i, x) = across.find(u), (k, y) = curves[0].find(v), n = across.order, m = curves[0].order
        var row = [Place](repeating: .zero, count: n), slope = row
        for r in 0..<n {
            let all = curves[i * n + r].points, whole = all.span, s = whole.extracting(k * m..<(k + 1) * m)
            row[r] = Spans.place(s, y); slope[r] = Self.slope(s, y)
        }
        let h = across.breaks[i + 1] - across.breaks[i], g = curves[0].breaks[k + 1] - curves[0].breaks[k]
        return (Spans.place(row.span, x), Self.slope(row.span, x) / max(h, 1e-300), Spans.place(slope.span, x) / max(g, 1e-300))
    }
    private static func slope(_ b: Span<Place>, _ u: Double) -> Place {
        let n = b.count - 1
        if n < 1 { return .zero }
        var d = InlineArray<32, Place>(repeating: .zero)
        for i in 0..<n { d[i] = (b[i + 1] - b[i]) * Double(n) }
        for r in stride(from: n - 1, to: 0, by: -1) { for i in 0..<r { d[i] = d[i].mixed(d[i + 1], u) } }
        return d[0]
    }
    public func sample(u: Double, v: Double) -> Sample {
        func way(_ u: Double, _ v: Double) -> (Place, Place, Place) {
            let (p, a, b) = places(u, v)
            if !hasWeights { return (p.xyz, a.xyz, b.xyz) }
            let o = p.seen
            return (o, (a - o * a.w).xyz / p.w, (b - o * b.w).xyz / p.w)
        }
        let (p, a, b) = way(u, v)
        var n = a.cross(b)
        if n.squared < 1e-20 * a.squared * b.squared || a.squared * b.squared < 1e-24 {
            // At a pole all lines meet. What is just beside it knows which way is out.
            let e = 1e-5, ul = self.u, vl = self.v
            let near = way(min(max(u, ul.lowerBound + e * (ul.upperBound - ul.lowerBound)), ul.upperBound - e * (ul.upperBound - ul.lowerBound)), min(max(v, vl.lowerBound + e * (vl.upperBound - vl.lowerBound)), vl.upperBound - e * (vl.upperBound - vl.lowerBound)))
            n = near.1.cross(near.2)
        }
        return Sample(point: Point(p), alongU: Point(a), alongV: Point(b), normal: Point(n.unit))
    }

    /// Triangles for a GPU.
    public struct Mesh: Sendable {
        public var points: [SIMD3<Float>] = [], normals: [SIMD3<Float>] = []
        /// Where each point is on the surface, from 0 to 1.
        public var places: [SIMD2<Float>] = []
        /// Three for each triangle. They go around so that the normal comes towards who looks at it.
        public var indices: [UInt32] = []
    }
    /// - Parameters: How many pieces there are along `u` and along `v`.
    public func mesh(across n: Int, along m: Int) -> Mesh {
        var r = Mesh()
        let n = max(n, 1), m = max(m, 1)
        r.points.reserveCapacity((n + 1) * (m + 1)); r.normals.reserveCapacity((n + 1) * (m + 1)); r.places.reserveCapacity((n + 1) * (m + 1)); r.indices.reserveCapacity(n * m * 6)
        for i in 0...n {
            for k in 0...m {
                let x = Double(i) / Double(n), y = Double(k) / Double(m)
                let s = sample(u: u.lowerBound + (u.upperBound - u.lowerBound) * x, v: v.lowerBound + (v.upperBound - v.lowerBound) * y)
                r.points.append(SIMD3<Float>(s.point.all)); r.normals.append(SIMD3<Float>(s.normal.all)); r.places.append(SIMD2(Float(x), Float(y)))
                if i < n, k < m { let a = UInt32(i * (m + 1) + k), b = a + UInt32(m + 1); r.indices += [a, b, b + 1, a, b + 1, a + 1] }
            }
        }
        return r
    }
}

/// Which way things are at a place of a path in space.
public struct CurveFrame<Point: CurvePoint>: Equatable, Sendable {
    public let point: Point
    /// Where the path goes, what is up, and what is to the side: `up × forward`. All are one long, and at right angles.
    public let forward: Point, up: Point, side: Point
}
extension Curve {
    /// Frames at evenly spread parameters that turn as little as they can, for cameras, tubes and roads. In closed curves the last one is like the first one.
    public func frames(count: Int, up: Point) -> [CurveFrame<Point>] {
        let n = max(count, 2), all = (0..<n).map { i -> (Place, Place) in
            let t = i == n - 1 ? range.upperBound : range.lowerBound + (range.upperBound - range.lowerBound) * Double(i) / Double(n - 1)
            let k = spans.find(t); return i == n - 1 && isClosed ? (spans.seen(0, 0), direction(range.lowerBound)) : (spans.seen(k.span, k.u), direction(t))
        }
        let f = all[0].1
        var r = up.all - f * up.all.dot(f)
        if r.length < 1e-6 { let a = f.x.magnitude < 0.9 ? Place(1, 0, 0, 0) : Place(0, 1, 0, 0); r = a - f * a.dot(f) }
        r = r.unit
        var ups = [r]
        for i in 1..<n {
            // Mirrored twice: from here to there, and the direction into the next one (Wang and others, 2008).
            let v = all[i].0 - all[i - 1].0, c = v.squared, t = all[i - 1].1
            let a = c > 0 ? r - v * (2 / c * v.dot(r)) : r, b = c > 0 ? t - v * (2 / c * v.dot(t)) : t, w = all[i].1 - b, d = w.squared
            r = d > 1e-30 ? a - w * (2 / d * w.dot(a)) : a
            ups.append(r)
        }
        // What a closed path turns in one round is spread over all of it.
        var extra = 0.0
        if isClosed { extra = Maths.angle(y: ups[n - 1].cross(ups[0]).dot(f), x: ups[n - 1].dot(ups[0])) }
        return (0..<n).map { i in
            let (p, f) = all[i], (s, c) = Maths.sineAndCosine(extra * Double(i) / Double(n - 1)), u = ups[i] * c + f.cross(ups[i]) * s
            return CurveFrame(point: Point(p), forward: Point(f), up: Point(u), side: Point(u.cross(f)))
        }
    }
    /// Euler's spiral, whose bend changes evenly with its length: how roads and rails go from a straight line into a curve. In a plane; the parameter is the length.
    /// - Parameters:
    ///   - heading: The direction at its beginning, in radians from x to y.
    ///   - curvature: How much it bends at its beginning and at its end.
    public static func spiral(from start: Point, heading: Double, curvature: (from: Double, to: Double), length: Double, tolerance: Double = 1e-6) -> Curve {
        let l = max(length, 1e-300), s = Spiral(at: start.all, heading: heading, bend: curvature.from, more: (curvature.to - curvature.from) / l, length: l)
        return Curve(fitted(0...l, tolerance) { s($0) })
    }
}
