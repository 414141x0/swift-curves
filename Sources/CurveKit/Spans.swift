// CurveKit/Spans.swift
// What all curves are made of: Bézier spans, one after another.

import SIMDKit

/// Bézier spans of the same degree, each over a stretch of the parameter. Whatever a curve was made from, this is what is evaluated.
struct Spans: Equatable, Sendable {
    /// Points in a span: its degree and one.
    var order: Int
    /// The control points of all spans, times their weights, with the weight in `w`. In curves without weights it is 1.
    var points: [Place]
    /// Where the spans begin, and where the last one ends.
    var breaks: [Double]
    /// Whether not all weights are the same.
    var hasWeights = false
    var isClosed = false

    init(order: Int, points: [Place], breaks: [Double], hasWeights: Bool = false, isClosed: Bool = false) {
        self.order = order; self.points = points; self.breaks = breaks; self.hasWeights = hasWeights; self.isClosed = isClosed
    }
    var degree: Int { order - 1 }
    var count: Int { breaks.count - 1 }
    var start: Double { breaks[0] }
    var end: Double { breaks[breaks.count - 1] }

    /// The span a parameter is in, and where in it, from 0 to 1.
    func find(_ t: Double) -> (span: Int, u: Double) {
        let n = count
        var t = t
        if isClosed { let l = end - start; t -= ((t - start) / l).rounded(.down) * l }
        if t <= start { return (0, 0) }
        if t >= end { return (n - 1, 1) }
        // Most often the spans are equally long, and then the first guess is right.
        var i = min(Int((t - start) / (end - start) * Double(n)), n - 1)
        if t < breaks[i] || t >= breaks[i + 1] {
            var low = 0, high = n
            while high - low > 1 { i = (low + high) / 2; if breaks[i] <= t { low = i } else { high = i } }
            i = low
        }
        let w = breaks[i + 1] - breaks[i]
        return (i, w > 0 ? min(max((t - breaks[i]) / w, 0), 1) : 0)
    }

    /// A place with its weight. The ends of a span are exactly its first and its last point.
    func place(_ i: Int, _ u: Double) -> Place { let all = points.span; return Self.place(all.extracting(i &* order..<(i &+ 1) &* order), u) }

    static func place(_ b: Span<Place>, _ u: Double) -> Place {
        let v = 1 - u
        switch b.count {
        case 1: return b[0]
        case 2: return b[0] * v + b[1] * u
        case 3: let a = b[0] * v + b[1] * (2 * u); return a * v + b[2] * (u * u)
        case 4:
            let q = u * u, a = b[0] * v + b[1] * (3 * u), c = a * v + b[2] * (3 * q)
            return c * v + b[3] * (q * u)
        default:
            // Horner's scheme in Bernstein's form: as stable as de Casteljau's, and linear in the degree.
            let n = b.count - 1
            var sum = b[0] * v, power = 1.0, choose = 1.0
            for k in 1..<n {
                power *= u; choose = (choose * Double(n - k + 1) / Double(k)).rounded()
                sum = (sum + b[k] * (power * choose)) * v
            }
            return sum + b[n] * (power * u)
        }
    }

    /// A place and its first three derivatives by the parameter of the curve, all without weights.
    func derivatives(_ i: Int, _ u: Double) -> (Place, Place, Place, Place) {
        let n = degree, v = 1 - u, h = 1 / max(breaks[i + 1] - breaks[i], 1e-300)
        // De Casteljau's scheme until four points are left. What a curve does there is what its last four points do.
        var q = InlineArray<4, Place>(repeating: .zero)
        let all = points.span, own = all.extracting(i &* order..<(i &+ 1) &* order)
        if n <= 3 { for k in 0...n { q[k] = own[k] } } else {
            var w = InlineArray<32, Place>(repeating: .zero)
            for k in 0...n { w[k] = own[k] }
            for r in stride(from: n, to: 3, by: -1) { for k in 0..<r { w[k] = w[k] * v + w[k + 1] * u } }
            for k in 0..<4 { q[k] = w[k] }
        }
        let m = Double(n)
        var p: Place, a: Place, b = Place.zero, c = Place.zero
        switch n {
        case 0: (p, a) = (q[0], .zero)
        case 1: p = q[0] * v + q[1] * u; a = q[1] - q[0]
        case 2:
            let x = q[0] * v + q[1] * u, y = q[1] * v + q[2] * u
            p = x * v + y * u; a = (y - x) * 2; b = (q[2] - q[1] * 2 + q[0]) * 2
        default:
            c = (q[3] - q[0] + (q[1] - q[2]) * 3) * (m * (m - 1) * (m - 2))
            let x = q[0] * v + q[1] * u, y = q[1] * v + q[2] * u, z = q[2] * v + q[3] * u
            b = (z - y * 2 + x) * (m * (m - 1))
            let s = x * v + y * u, t = y * v + z * u
            a = (t - s) * m; p = s * v + t * u
        }
        a *= h; b *= h * h; c *= h * h * h
        if hasWeights {
            // The rule for quotients, solved for one derivative after the other.
            let w = p.w, o = p.seen, d = (a - o * a.w).xyz / w, e = (b - d * (2 * a.w) - o * b.w).xyz / w
            let f = c - e * (3 * a.w) - d * (3 * b.w)
            return (o, d, e, (f - o * c.w).xyz / w)
        }
        return (p.xyz, a.xyz, b.xyz, c.xyz)
    }
    func seen(_ i: Int, _ u: Double) -> Place { let p = place(i, u); return hasWeights ? p.seen : p.xyz }
    func velocity(_ i: Int, _ u: Double) -> Place { derivatives(i, u).1 }

    /// The points of a stretch of one span.
    func stretch(_ i: Int, _ a: Double, _ b: Double) -> [Place] {
        var p = Array(points[i * order..<(i + 1) * order])
        if b < 1 { Self.split(&p, b, keepsFirst: true) }
        if a > 0 { Self.split(&p, b > 0 ? a / b : 0, keepsFirst: false) }
        return p
    }
    /// Leaves only what is before or after a place in a span.
    static func split(_ p: inout [Place], _ u: Double, keepsFirst: Bool) {
        let n = p.count, v = 1 - u
        if keepsFirst { for r in 1..<max(n, 1) { for k in stride(from: n - 1, through: r, by: -1) { p[k] = p[k - 1] * v + p[k] * u } } }
        else { for r in 1..<max(n, 1) { for k in 0..<n - r { p[k] = p[k] * v + p[k + 1] * u } } }
    }
    /// The same span with one more control point each time.
    static func raised(_ p: [Place], to order: Int) -> [Place] {
        var p = p
        while p.count < order {
            let n = Double(p.count)
            p = (0...p.count).map { k in let s = Double(k) / n; return (k > 0 ? p[k - 1] * s : .zero) + (k < p.count ? p[k] * (1 - s) : .zero) }
        }
        return p
    }
    func raised(to order: Int) -> Spans {
        if order <= self.order { return self }
        var s = self
        s.order = order; s.points = (0..<count).flatMap { i in Self.raised(Array(points[i * self.order..<(i + 1) * self.order]), to: order) }
        return s
    }
}
