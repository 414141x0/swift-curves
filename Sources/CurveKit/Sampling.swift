// CurveKit/Sampling.swift
// Many places of a curve at once.

import SIMDKit

/// A curve made ready to give many places in single precision, for drawing. Making it takes a few nanoseconds for each span.
///
///     let fast = CurveSampler(curve)
///     fast.write(into: &points, from: 0, to: 1)     // evenly spread parameters
public struct CurveSampler: Sendable {
    /// Powers of the way through a span: four for each span up to a degree of 3, and else one more than the degree.
    let powers: [SIMD4<Float>], order: Int
    /// Where spans begin, and one through how long they are.
    let starts: [Float], scales: [Float]
    let hasWeights: Bool, isClosed: Bool, range: ClosedRange<Double>, isEven: Bool
    let spans: Spans
    /// For spans of different lengths, the one that is at each of evenly spread places, four for each span.
    private let guide: [Int32]

    /// Up to a degree of 7, places are worked out in single precision, eight at a time. Curves of a higher degree need double precision for that.
    public init<Point>(_ curve: Curve<Point>) {
        let s = curve.spans.raised(to: 4), n = s.degree
        order = s.order; hasWeights = s.hasWeights; isClosed = s.isClosed; range = curve.range; spans = s
        var p: [SIMD4<Float>] = []
        if n <= 7 {
            p.reserveCapacity(s.points.count)
            for i in 0..<s.count {
                // Differences of differences are the powers, but for how many ways there are to choose them.
                var d = Array(s.points[i * s.order..<(i + 1) * s.order])
                for k in 0...n {
                    p.append(SIMD4<Float>(d[0] * Bernstein.choose(n, k)))
                    for r in 0..<n - k { d[r] = d[r + 1] - d[r] }
                }
            }
        }
        powers = p
        starts = s.breaks.map { Float($0) }
        scales = (0..<s.count).map { let l = s.breaks[$0 + 1] - s.breaks[$0]; return l > 0 ? Float(1 / l) : 0 }
        let even = (s.end - s.start) / Double(s.count)
        isEven = s.breaks.indices.allSatisfy { (s.breaks[$0] - s.start - even * Double($0)).magnitude < 1e-9 * even }
        guide = isEven ? [] : (0..<4 * s.count).map { Int32(max(s.find(s.start + even / 4 * Double($0)).span - 1, 0)) }
    }

    /// Writes places at parameters that are evenly spread. The first is at `a` and the last at `b`.
    public func write(into points: inout MutableSpan<SIMD2<Float>>, from a: Double, to b: Double) {
        let n = points.count
        if n == 0 { return }
        let step = n > 1 ? (b - a) / Double(n - 1) : 0
        if powers.isEmpty || isClosed && (a < range.lowerBound || b > range.upperBound) || step < 0 {
            for i in 0..<n { let (k, u) = spans.find(i == n - 1 && n > 1 ? b : a + step * Double(i)); points[i] = SIMD2(spans.seen(k, u)) }
            return
        }
        let all = powers.span
        var at = 0, k = spans.find(a).span
        while at < n {
            // All places in the same span are done together.
            let start = spans.breaks[k], end = spans.breaks[k + 1], isLast = k == spans.count - 1, scale = end > start ? 1 / (end - start) : 0
            let to = isLast || step == 0 ? n : min(max(Int(((end - a) / step).rounded(.up)), at), n)
            let c = all.extracting(k &* order..<(k &+ 1) &* order)
            let from = Float((a + step * Double(at) - start) * scale), by = Float(step * scale)
            run(c, from, by, &points, at, to)
            at = to; k += 1
        }
        if step != 0 { let (k, u) = spans.find(b); points[n - 1] = SIMD2(spans.seen(k, u)) }
    }
    /// Places of one span, eight at a time.
    @inline(__always) private func run(_ c: Span<SIMD4<Float>>, _ from: Float, _ by: Float, _ out: inout MutableSpan<SIMD2<Float>>, _ start: Int, _ end: Int) {
        let n = c.count, steps = SIMD8<Float>(0, 1, 2, 3, 4, 5, 6, 7) * by
        var i = start
        while i < end {
            var u = steps + (from + by * Float(i &- start))
            u = u.lesser(SIMD8(repeating: 1)).greater(SIMD8(repeating: 0))
            var x = SIMD8<Float>(repeating: c[n &- 1].x), y = SIMD8<Float>(repeating: c[n &- 1].y)
            var k = n &- 2
            while k >= 0 { x = x.times(u, plus: c[k].x); y = y.times(u, plus: c[k].y); k &-= 1 }
            if hasWeights {
                var w = SIMD8<Float>(repeating: c[n &- 1].w), k = n &- 2
                while k >= 0 { w = w.times(u, plus: c[k].w); k &-= 1 }
                x /= w; y /= w
            }
            if i &+ 8 <= end {
                let l = SIMD4(x[0], y[0], x[1], y[1]), m = SIMD4(x[2], y[2], x[3], y[3]), o = SIMD4(x[4], y[4], x[5], y[5]), p = SIMD4(x[6], y[6], x[7], y[7])
                out[i] = l.lowHalf; out[i &+ 1] = l.highHalf; out[i &+ 2] = m.lowHalf; out[i &+ 3] = m.highHalf
                out[i &+ 4] = o.lowHalf; out[i &+ 5] = o.highHalf; out[i &+ 6] = p.lowHalf; out[i &+ 7] = p.highHalf
            } else { for j in 0..<end &- i { out[i &+ j] = SIMD2(x[j], y[j]) } }
            i &+= 8
        }
    }

    // MARK: - For a GPU

    /// How many numbers there are for each span in ``table``: where it begins, one through how long it is, and its powers. It is 0 if the degree is above 7.
    public var stride: Int { powers.isEmpty ? 0 : order + 1 }
    /// Everything the function in ``metal`` needs, `stride` for each span.
    public var table: [SIMD4<Float>] {
        if powers.isEmpty { return [] }
        return (0..<scales.count).flatMap { i in [SIMD4(starts[i], scales[i], starts[i + 1], hasWeights ? 1 : 0)] + powers[i * order..<(i + 1) * order] }
    }
    /// A function in Metal's language that gives a place and the direction there: `curve_place(table, spans, stride, t, way)`.
    public static let metal = """
        // Where a curve is at a parameter. `way` is its derivative there.
        inline float3 curve_place(const device float4 *table, uint spans, uint stride, float t, thread float3 &way) {
            uint low = 0, high = spans;
            while (high - low > 1) { uint m = (low + high) / 2; if (table[m * stride].x <= t) low = m; else high = m; }
            const device float4 *s = table + low * stride;
            float u = saturate((t - s[0].x) * s[0].y);
            float4 p = s[stride - 1], d = 0;
            for (uint k = stride - 2; k > 0; k--) { d = fma(d, u, p); p = fma(p, u, s[k]); }
            d *= s[0].y;
            if (s[0].w > 0) { float3 o = p.xyz / p.w; way = (d.xyz - o * d.w) / p.w; return o; }
            way = d.xyz;
            return p.xyz;
        }

        """

    /// Writes places at any parameters. The fourth number of a place is 1.
    public func write(into points: inout MutableSpan<SIMD4<Float>>, at parameters: Span<Float>) {
        let n = min(points.count, parameters.count)
        if powers.isEmpty {
            for i in 0..<n { let (k, u) = spans.find(Double(parameters[i])); var p = spans.seen(k, u); p.w = 1; points[i] = SIMD4<Float>(p) }
            return
        }
        let all = powers.span, starts = starts.span, scales = scales.span, guide = guide.span, m = scales.count, low = starts[0], high = starts[m], whole = high - low, per = Float(m) / max(whole, .leastNormalMagnitude)
        for i in 0..<n {
            var t = parameters[i]
            if isClosed { t -= ((t - low) / whole).rounded(.down) * whole }
            var k = Int(min(max((t - low) * per, 0), Float(m &- 1)))
            if !isEven {
                k = Int(guide[Int(min(max((t - low) * per * 4, 0), Float(4 &* m &- 1)))])
                while k < m &- 1, t >= starts[k &+ 1] { k &+= 1 }
            }
            let u = min(max((t - starts[k]) * scales[k], 0), 1), f = k &* order
            var p = all[f &+ order &- 1], j = order &- 2
            while j >= 0 { p = all[f &+ j].addingProduct(p, SIMD4(repeating: u)); j &-= 1 }
            points[i] = hasWeights ? p / p.w : p
        }
    }
}

extension Curve {
    /// Places at evenly spread parameters, from its beginning to its end.
    public func points(count: Int) -> [Point] {
        let a = range.lowerBound, b = range.upperBound
        return (0..<max(count, 0)).map { self[count < 2 || $0 == count - 1 ? (count < 2 ? a : b) : a + (b - a) * Double($0) / Double(count - 1)] }
    }
    /// Places that are equally far from each other along the curve, about as far as `spacing`. The first and the last are its ends.
    public func points(spacing: Double) -> [Point] {
        let way = measured(), n = max(Int((way.length / max(spacing, 1e-300)).rounded()), 1)
        return (0...n).map { self[way.parameter(at: way.length * Double($0) / Double(n))] }
    }
    /// Lines that are nowhere farther from it than a tolerance: few where it is nearly straight, more where it bends.
    public func flattened(tolerance: Double = 0.1) -> [Point] { flatParameters(tolerance).map { self[$0] } }
    func flatParameters(_ tolerance: Double) -> [Double] {
        var all = [spans.start]
        for i in 0..<count {
            let n: Int
            if degree == 1 && !hasWeights { n = 1 } else {
                // A line of 1/n of a span is off by at most 1/8 of the greatest second derivative times (1/n)² (Wang's formula).
                let q = (0..<spans.order).map { k in let p = spans.points[i * spans.order + k]; return hasWeights ? p.seen : p.xyz }
                var most = 0.0
                if degree > 1 { for k in 0..<degree - 1 { most = max(most, (q[k + 2] - q[k + 1] * 2 + q[k]).length) } }
                n = max(Int((Double(degree * (degree - 1)) * most / (8 * max(tolerance, 1e-12)) * (hasWeights ? 2 : 1)).squareRoot().rounded(.up)), 1)
            }
            for k in 1...min(n, 1 << 16) { all.append(k == n ? spans.breaks[i + 1] : parameter(i, Double(k) / Double(n))) }
        }
        return all
    }
}
