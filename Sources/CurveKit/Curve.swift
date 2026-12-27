// CurveKit/Curve.swift
// A curve, and what it is like at a place.

import SIMDKit

/// A curve in a plane or in space.
///
///     let wave = Curve(through: [SIMD2(0, 0), SIMD2(1, 2), SIMD2(3, 1)], .smooth)
///     wave[0.5]                        // half of the way to the second point
///     wave.length
///     wave.nearest(to: SIMD2(2, 2)).point
///
/// There are many ways to make one, and only one way in which it is kept: as Bézier spans, one after another, with weights if it needs them.
/// So whatever can be done with a curve can be done with all of them, and equally fast. What isn't a polynomial, such as a spiral, is
/// taken apart into spans that are nowhere farther from it than a tolerance.
///
/// Each span goes over a stretch of the parameter `t`. For a curve through points, whole numbers are at the points.
public struct Curve<Point: CurvePoint>: Equatable, Sendable {
    var spans: Spans
    init(_ s: Spans) { spans = s }

    // MARK: - What it is

    /// The parameters at which it begins and ends.
    public var range: ClosedRange<Double> { spans.start...max(spans.start, spans.end) }
    /// Whether it goes on at its beginning after its end. Then parameters may be of any size.
    public var isClosed: Bool { spans.isClosed }
    /// How many spans it has.
    public var count: Int { spans.count }
    /// The highest power in it: 1 for lines, 3 for cubic curves.
    public var degree: Int { spans.degree }
    /// Whether some of its points pull more than others, as in circles.
    public var hasWeights: Bool { spans.hasWeights }
    /// Where the spans begin, and where the last one ends.
    public var breaks: [Double] { spans.breaks }

    /// A piece of a curve, as others know it.
    public struct Span: Equatable, Sendable {
        /// One more than the degree.
        public let points: [Point]
        /// How much each point pulls. They are all 1 in a curve without weights.
        public let weights: [Double]
        public let range: ClosedRange<Double>
    }
    /// A span, to hand to others.
    public func span(_ i: Int) -> Span {
        let p = spans.points[i * spans.order..<(i + 1) * spans.order]
        return Span(points: p.map { Point($0.w == 1 || $0.w == 0 ? $0.xyz : $0.seen) }, weights: p.map { $0.w }, range: spans.breaks[i]...max(spans.breaks[i], spans.breaks[i + 1]))
    }

    // MARK: - At a place

    /// Where it is at a parameter. Before the beginning and after the end, it stays there.
    public subscript(t: Double) -> Point { let (i, u) = spans.find(t); return Point(spans.seen(i, u)) }

    /// A place on a curve, and how the curve goes on from there.
    public struct Sample: Equatable, Sendable {
        public let point: Point
        /// The first three derivatives by the parameter: how it moves, how that changes, and how this changes.
        public let velocity: Point, acceleration: Point, jerk: Point
    }
    /// A place with the derivatives there.
    public func sample(at t: Double) -> Sample {
        let d = derivatives(t)
        return Sample(point: Point(d.0), velocity: Point(d.1), acceleration: Point(d.2), jerk: Point(d.3))
    }
    func derivatives(_ t: Double) -> (Place, Place, Place, Place) { let (i, u) = spans.find(t); return spans.derivatives(i, u) }

    /// Which way it goes, one long.
    public func tangent(at t: Double) -> Point { Point(direction(t)) }
    /// Also where it stands still for a moment, as at the end of a span whose last points are the same.
    func direction(_ t: Double) -> Place {
        let d = derivatives(t), size = max(d.1.length, d.2.length, d.3.length)
        if d.1.length > 1e-9 * size { return d.1.unit }
        let isEnd = t >= spans.end && !isClosed
        return d.2.length > 1e-9 * size ? (isEnd ? -d.2 : d.2).unit : d.3.unit
    }
    /// How much it bends: one through the radius of the circle that fits best. In a plane it is positive where the curve turns from x to y.
    public func curvature(at t: Double) -> Double {
        let d = derivatives(t), l = d.1.length, c = d.1.cross(d.2)
        if l < 1e-150 { return 0 }
        return (Point.dimensions == 2 ? c.z : c.length) / (l * l * l)
    }
    /// The parameter as a place in a span.
    func parameter(_ i: Int, _ u: Double) -> Double { spans.breaks[i] + (spans.breaks[i + 1] - spans.breaks[i]) * u }
    /// A quarter of a turn from x to y away from the direction. In a plane whose y goes up, it is to the left.
    public func normal(at t: Double) -> Point {
        if Point.dimensions == 2 { return Point(direction(t).left) }
        let d = derivatives(t)
        return Point(d.1.cross(d.2).cross(d.1).unit)
    }
    /// How fast it leaves the plane that it turns in.
    public func torsion(at t: Double) -> Double {
        let d = derivatives(t), c = d.1.cross(d.2), s = c.squared
        return s < 1e-300 ? 0 : c.dot(d.3) / s
    }
}
