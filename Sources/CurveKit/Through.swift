// CurveKit/Through.swift
// Curves that go through points.

import SIMDKit

/// How a curve gets from one point to the next.
public struct CurveStyle: Equatable, Sendable {
    enum Kind: Equatable { case straight, monotone, catmullRom(Double), smooth(Double), smoother(Double), local, spiral(Double), hobby(Double, Double), kappa }
    let kind: Kind

    /// Straight on.
    public static let straight = CurveStyle(kind: .straight)
    /// Between two points it never goes higher or lower than they are, so that a chart doesn't claim what nobody has measured. Each axis for itself.
    public static let monotone = CurveStyle(kind: .monotone)
    /// Each direction comes from the points before and after. A point moves only the four spans next to it.
    /// - Parameter alpha: How much time a longer way takes: 0 for none, 0.5 so that there are no loops, 1 as much as it is longer.
    public static func catmullRom(alpha: Double = 0.5) -> CurveStyle { CurveStyle(kind: .catmullRom(alpha)) }
    public static let catmullRom = catmullRom()
    /// A cubic spline: speed and acceleration don't jump, and it bends as little as possible for that. For movements.
    public static let smooth = smooth(alpha: 0.5)
    public static func smooth(alpha: Double) -> CurveStyle { CurveStyle(kind: .smooth(alpha)) }
    /// A spline of degree 5: no derivative jumps up to the fourth. For machines, and for what is derived from the curve.
    public static let smoother = smoother(alpha: 0.5)
    public static func smoother(alpha: Double) -> CurveStyle { CurveStyle(kind: .smoother(alpha)) }
    /// As smooth as ``smooth``, but a point moves only the four spans next to it. It bends a little more for that (Cem Yuksel's idea).
    public static let local = CurveStyle(kind: .local)
    /// Pieces of Euler's spiral, whose bend changes evenly. For drawing in a plane: it has the calmest look of all.
    /// - Parameter curl: How much of its bend an open curve keeps up to its ends. With 0 it runs out straight, and with 1 points of a circle make a circle.
    public static func spiral(curl: Double = 0) -> CurveStyle { CurveStyle(kind: .spiral(min(max(curl, 0), 1))) }
    public static let spiral = spiral()
    /// John Hobby's, as in Metafont: about as calm as ``spiral``, quicker to make, and with few cubic spans. In a plane.
    /// - Parameters:
    ///   - tension: Above 1, it goes straighter.
    ///   - curl: How much it bends at its ends, compared with the points next to them.
    public static func hobby(tension: Double = 1, curl: Double = 1) -> CurveStyle { CurveStyle(kind: .hobby(max(tension, 0.75), max(curl, 0))) }
    public static let hobby = hobby()
    /// It bends most at the points and nowhere else (κ-curves). For pulling at points with the hand: what is pulled is always a tip.
    public static let kappa = CurveStyle(kind: .kappa)
}

extension Curve {
    /// Goes through points. Whole numbers of the parameter are at the points, but for ``CurveStyle/kappa``, where they are between them.
    ///
    /// A point at the same place as the one before is left out, except in straight and monotone curves.
    /// - Parameter tolerance: How far it may be from what its style says. Only the styles that aren't polynomials need that.
    public init(through points: [Point], _ style: CurveStyle = .smooth, isClosed: Bool = false, tolerance: Double = 1e-6) {
        precondition(!points.isEmpty, "A curve needs a point")
        var p = points.map { $0.all }
        if style != .straight, style != .monotone {
            var kept = [p[0]]
            for q in p.dropFirst() where q != kept[kept.count - 1] { kept.append(q) }
            if isClosed, kept.count > 1, kept[0] == kept[kept.count - 1] { kept.removeLast() }
            p = kept
        }
        let isClosed = isClosed && p.count > 2
        if p.count < 3 || style == .straight { self.init(lines: p.map { Point($0) }, isClosed: isClosed); return }
        let s: Spans
        switch style.kind {
        case .straight: preconditionFailure("It was made above")
        case .monotone: s = Self.monotone(p, isClosed)
        case .catmullRom(let a): s = Self.catmullRom(p, a, isClosed)
        case .smooth(let a): s = Self.smooth(p, a, isClosed)
        case .smoother(let a): s = Self.smoother(p, a, isClosed)
        case .local: s = Self.local(p, isClosed, tolerance)
        case .spiral(let c): s = Self.spiral(p, c, isClosed, tolerance)
        case .hobby(let t, let c): s = Self.hobby(p, t, c, isClosed)
        case .kappa: s = Self.kappa(p, isClosed)
        }
        self.init(s)
    }

    /// The way from each point to the next one, and how long that takes. Closed curves have as many as points, open ones have one less.
    private static func ways(_ p: [Place], _ alpha: Double, _ isClosed: Bool) -> (ways: [Place], times: [Double]) {
        let d = (0..<(isClosed ? p.count : p.count - 1)).map { p[($0 + 1) % p.count] - p[$0] }
        return (d, d.map { alpha == 0 ? 1 : alpha == 1 ? $0.length : alpha == 0.5 ? $0.length.squareRoot() : Maths.power($0.length, alpha) })
    }
    /// Cubic spans with the velocities in both directions of time that a way takes.
    private static func cubic(_ p: [Place], _ v: [Place], _ h: [Double], _ isClosed: Bool) -> Spans {
        let n = p.count
        var b: [Place] = []; b.reserveCapacity(h.count * 4)
        for i in h.indices { let j = (i + 1) % n, k = h[i] / 3; b += [p[i], p[i] + v[i] * k, p[j] - v[j] * k, p[j]] }
        for i in b.indices { b[i].w = 1 }
        return Spans(order: 4, points: b, breaks: (0...h.count).map(Double.init), isClosed: isClosed)
    }

    private static func catmullRom(_ p: [Place], _ alpha: Double, _ isClosed: Bool) -> Spans {
        let n = p.count, (d, h) = ways(p, alpha, isClosed)
        func slope(_ i: Int) -> Place { d[i] / h[i] }
        let v = (0..<n).map { i in
            if !isClosed, i == 0 || i == n - 1 {
                // At the ends it leaves as a parabola does.
                let a = i == 0 ? 0 : n - 2, b = i == 0 ? 1 : n - 3
                return slope(a) + (slope(a) - slope(b)) * (h[a] / (h[a] + h[b]))
            }
            let a = (i + h.count - 1) % h.count
            return (slope(a) * h[i] + slope(i) * h[a]) / (h[a] + h[i])
        }
        return cubic(p, v, h, isClosed)
    }

    /// Steffen's rule: the slope of a parabola through three points, but never more than twice of what is on either side, and none at a peak.
    private static func monotone(_ p: [Place], _ isClosed: Bool) -> Spans {
        let n = p.count, (d, _) = ways(p, 0, isClosed)
        // The first axis is what it goes along if it only grows, as in a chart.
        let isChart = d.allSatisfy { $0.x > 0 } && !isClosed, h = isChart ? d.map { $0.x } : d.map { _ in 1 }
        let v = (0..<n).map { i -> Place in
            let m = h.count
            if !isClosed, i == 0 || i == n - 1 {
                let a = i == 0 ? 0 : n - 2, b = i == 0 ? 1 : n - 3, s = d[a] / h[a], r = d[b] / h[b], v = s + (s - r) * (h[a] / (h[a] + h[b]))
                return v.replacing(with: 0, where: v * s .<= 0).replacing(with: s * 2, where: (v * s .> 0) .& (v * v .> s * s * 4))
            }
            let a = (i + m - 1) % m, s = d[a] / h[a], t = d[i] / h[i], v = (s * h[i] + t * h[a]) / (h[a] + h[i])
            let least = (s * s).least(t * t), w = v.replacing(with: 0, where: s * t .<= 0)
            let limit = Place(least.x.squareRoot(), least.y.squareRoot(), least.z.squareRoot(), 0) * 2
            return w.least(limit).most(-limit)
        }
        return cubic(p, v, h, isClosed)
    }

    private static func smooth(_ p: [Place], _ alpha: Double, _ isClosed: Bool) -> Spans {
        let n = p.count, (d, h) = ways(p, alpha, isClosed)
        var a = [Double](repeating: 0, count: n), b = a, c = a, r = [Place](repeating: .zero, count: n)
        for i in 0..<n {
            let k = i > 0 ? i - 1 : isClosed ? n - 1 : -1, hasNext = isClosed || i < n - 1
            // The second derivative is the same from both sides, or nothing at an end.
            if k >= 0 { a[i] = 1 / h[k]; b[i] += 2 / h[k]; r[i] += d[k] * (3 / (h[k] * h[k])) }
            if hasNext { c[i] = 1 / h[i]; b[i] += 2 / h[i]; r[i] += d[i] * (3 / (h[i] * h[i])) }
        }
        return cubic(p, isClosed ? Solver.ring(a, b, c, r) : Solver.threeRows(a, b, c, r), h, isClosed)
    }

    private static func smoother(_ p: [Place], _ alpha: Double, _ isClosed: Bool) -> Spans {
        // Going around is the same as going on for so long that the ends aren't felt any more.
        let extra = isClosed ? 48 : 0, n = p.count, m = n + 2 * extra + (isClosed ? 1 : 0)
        let q = isClosed ? (0..<m).map { p[(($0 - extra) % n + n) % n] } : p, (d, h) = ways(q, alpha, false)
        /// The second and third row of what a velocity and an acceleration (over 2) do to the third and fourth derivative. Two by two.
        typealias Block = SIMD4<Double>
        func times(_ x: Block, _ y: Block) -> Block { Block(x.x * y.x + x.y * y.z, x.x * y.y + x.y * y.w, x.z * y.x + x.w * y.z, x.z * y.y + x.w * y.w) }
        func inverse(_ x: Block) -> Block { Block(x.w, -x.y, -x.z, x.x) / (x.x * x.w - x.y * x.z) }
        var up: [Block] = [], right: [(Place, Place)] = []
        for i in 0..<m {
            var low = Block.zero, mid = Block.zero, high = Block.zero, r = (Place.zero, Place.zero)
            if i > 0 {
                // Third and fourth derivative at the end of the way before.
                let k = 1 / h[i - 1], k2 = k * k, k3 = k2 * k, k4 = k3 * k
                low = Block(-24 * k2, -3 * k, -168 * k3, -24 * k2); mid = Block(-36 * k2, 9 * k, -192 * k3, 36 * k2)
                r.0 += d[i - 1] * (-60 * k3); r.1 += d[i - 1] * (-360 * k4)
            }
            if i < m - 1 {
                // The same at the beginning of the way after, taken away.
                let k = 1 / h[i], k2 = k * k, k3 = k2 * k, k4 = k3 * k
                mid -= Block(-36 * k2, -9 * k, 192 * k3, 36 * k2); high = -Block(-24 * k2, 3 * k, 168 * k3, -24 * k2)
                r.0 += d[i] * (60 * k3); r.1 += d[i] * (-360 * k4)
            }
            if i > 0 {
                mid -= times(low, up[i - 1]); let o = right[i - 1]
                r.0 -= o.0 * low.x + o.1 * low.y; r.1 -= o.0 * low.z + o.1 * low.w
            }
            let s = inverse(mid)
            up.append(times(s, high)); right.append((r.0 * s.x + r.1 * s.y, r.0 * s.z + r.1 * s.w))
        }
        for i in stride(from: m - 2, through: 0, by: -1) {
            let u = up[i], o = right[i + 1]
            right[i].0 -= o.0 * u.x + o.1 * u.y; right[i].1 -= o.0 * u.z + o.1 * u.w
        }
        var b: [Place] = []
        for i in extra..<(isClosed ? extra + n : m - 1) {
            let x = right[i], y = right[i + 1], k = h[i]
            b += [q[i], q[i] + x.0 * (k / 5), q[i] + x.0 * (2 * k / 5) + x.1 * (k * k / 20), q[i + 1] - y.0 * (2 * k / 5) + y.1 * (k * k / 20), q[i + 1] - y.0 * (k / 5), q[i + 1]]
        }
        for i in b.indices { b[i].w = 1 }
        return Spans(order: 6, points: b, breaks: (0...b.count / 6).map(Double.init), isClosed: isClosed)
    }

    private static func local(_ p: [Place], _ isClosed: Bool, _ tolerance: Double) -> Spans {
        let n = p.count, m = isClosed ? n : n - 1
        /// A parabola through a point and those next to it, at a time from -1 over 0, where the point is, to 1.
        func near(_ i: Int, _ x: Double) -> (Place, Place, Place) {
            let j = isClosed ? (i + n) % n : min(max(i, 1), n - 2), a = p[(j + n - 1) % n], b = p[j], c = p[(j + 1) % n], x = x + Double(isClosed ? 0 : i - j)
            let l = (b - a).length.squareRoot(), r = (c - b).length.squareRoot(), at = min(max(l / (l + r), 0.26), 0.74)
            // The point is at `at` of the way. Its time goes evenly enough there that nothing jumps.
            let y = (x + 1) / 2, k = 4 * at - 2, u = y + k * y * (1 - y), u1 = (1 + k * (1 - 2 * y)) / 2, u2 = -k / 2
            let e = (c - a - (b - a) / at) / (1 - at), f = (b - a) / at - e * at
            return (a + (f + e * u) * u, (f + e * (2 * u)) * u1, e * (2 * u1 * u1) + (f + e * (2 * u)) * u2)
        }
        let s = fitted(0...Double(m), tolerance, pieces: m, isClosed: isClosed) { t in
            let i = min(Int(t), m - 1), x = t - Double(i), a = near(i, x), b = near(i + 1, x - 1), (s, c) = Maths.sineAndCosine(.pi * x), q = Double.pi
            // From one parabola to the next, as a wave goes.
            let w = (1 - c) / 2, w1 = q * s / 2, w2 = q * q * c / 2, d = b.0 - a.0, d1 = b.1 - a.1
            return (a.0 + d * w, a.1 + d1 * w + d * w1, a.2 + (b.2 - a.2) * w + d1 * (2 * w1) + d * w2)
        }
        return s
    }

    /// How a line turns at each point, and which way it goes to the next one.
    private static func turns(_ p: [Place], _ isClosed: Bool) -> (lengths: [Double], angles: [Double], turns: [Double]) {
        precondition(Point.dimensions == 2, "This style is for a plane")
        let (d, _) = ways(p, 0, isClosed), m = d.count
        let turns = p.indices.map { i in !isClosed && (i == 0 || i == p.count - 1) ? 0 : Maths.angle(y: d[(i + m - 1) % m].turn(d[i]), x: d[(i + m - 1) % m].dot(d[i])) }
        return (d.map { $0.length }, d.map { Maths.angle(y: $0.y, x: $0.x) }, turns)
    }

    private static func hobby(_ p: [Place], _ tension: Double, _ curl: Double, _ isClosed: Bool) -> Spans {
        let n = p.count, (l, _, g) = turns(p, isClosed), m = l.count, k = 1 / tension
        // The angle from each way to the direction at its beginning. The bend is about the same from both sides.
        var a = [Double](repeating: 0, count: n), b = a, c = a, r = [Place](repeating: .zero, count: n)
        for i in 0..<n {
            if !isClosed, i == 0 || i == n - 1 {
                // At the ends the bend is a share of the one next to it.
                let u = curl * k * k * (3 - k) + k * k * k, w = curl * k * k * k + k * k * (3 - k)
                b[i] = w; if i == 0 { c[i] = u; r[i].x = -u * g[1] } else { a[i] = u }
                continue
            }
            let j = (i + m - 1) % m
            a[i] = k / l[j]; b[i] = (3 - k) / l[j] + (3 - k) / l[i]; c[i] = k / l[i]
            r[i].x = -((3 - k) / l[j] * g[i] + k / l[i] * g[(i + 1) % n])
        }
        let t = isClosed ? Solver.ring(a, b, c, r) : Solver.threeRows(a, b, c, r)
        func velocity(_ a: Double, _ b: Double) -> Double {
            let (sa, ca) = Maths.sineAndCosine(a), (sb, cb) = Maths.sineAndCosine(b)
            let r = (2 + 2.0.squareRoot() * (sa - sb / 16) * (sb - sa / 16) * (ca - cb)) / (1 + (5.0.squareRoot() - 1) / 2 * ca + (3 - 5.0.squareRoot()) / 2 * cb)
            return min(r * k, 4) / 3
        }
        var s: [Place] = []
        for i in 0..<m {
            let j = (i + 1) % n, d = p[j] - p[i], x = t[i].x, y = -g[j] - t[j].x
            let (sx, cx) = Maths.sineAndCosine(x), (sy, cy) = Maths.sineAndCosine(-y)
            s += [p[i], p[i] + d.turned(sx, cx) * velocity(x, y), p[j] - d.turned(sy, cy) * velocity(y, x), p[j]]
        }
        for i in s.indices { s[i].w = 1 }
        return Spans(order: 4, points: s, breaks: (0...m).map(Double.init), isClosed: isClosed)
    }

    private static func spiral(_ p: [Place], _ curl: Double, _ isClosed: Bool, _ tolerance: Double) -> Spans {
        let n = p.count, (l, angles, g) = turns(p, isClosed), m = l.count
        // Unknown is the angle from the direction at each point to the way after it. From the way before to the direction, it is the rest of the turn.
        // Where a spiral turns by little, its bends are 4a - 2b and 4b - 2a. That is a good start.
        var a = [Double](repeating: 0, count: n), b = a, c = a, r = [Place](repeating: .zero, count: n)
        for i in 0..<n {
            if !isClosed, i == 0 || i == n - 1 {
                // The bend at an end is a share of that at the other end of the way.
                b[i] = 4 + 2 * curl
                if i == 0 { c[i] = 2 + 4 * curl; r[i].x = c[i] * g[1] } else { a[i] = 2 + 4 * curl }
                continue
            }
            let j = (i + m - 1) % m
            a[i] = 1 / l[j]; b[i] = 2 / l[j] + 2 / l[i]; c[i] = 1 / l[i]
            r[i].x = 2 / l[j] * g[i] + g[(i + 1) % n] / l[i]
        }
        var x = (isClosed ? Solver.ring(a, b, c, r) : Solver.threeRows(a, b, c, r)).map { $0.x }
        /// The angles at both ends of a way: positive where it turns from x to y.
        func ends(_ x: [Double], _ i: Int) -> (Double, Double) {
            let j = (i + 1) % n
            // `x` turns the other way than the bend: it is what is still to come after the point.
            return (x[i], isClosed || j < n - 1 ? g[j] - x[j] : -x[j])
        }
        func bends(_ x: [Double]) -> [(Double, Double)] { (0..<m).map { let e = ends(x, $0), s = Spiral.between(e.0, e.1); return (s.bend / l[$0], s.end / l[$0]) } }
        func error(_ x: [Double], _ k: [(Double, Double)]) -> [Place] {
            (0..<n).map { i in
                if !isClosed, i == 0 || i == n - 1 { let e = k[i == 0 ? 0 : m - 1]; return Place(i == 0 ? e.0 - curl * e.1 : e.1 - curl * e.0, 0, 0, 0) }
                return Place(k[(i + m - 1) % m].1 - k[i].0, 0, 0, 0)
            }
        }
        var k = bends(x), e = error(x, k), size = e.reduce(0) { max($0, $1.x.magnitude) }
        let enough = 1e-10 / max(l.min() ?? 1, 1e-300)
        for _ in 0..<30 where size > enough {
            // Newton's method. What an angle does to the bends of a way is measured.
            let h = 1e-6
            for i in 0..<n { a[i] = 0; b[i] = 0; c[i] = 0 }
            for i in 0..<m {
                let j = (i + 1) % n, q = ends(x, i), u = Spiral.between(q.0 + h, q.1), v = Spiral.between(q.0, q.1 + h)
                let da = ((u.bend / l[i] - k[i].0) / h, (u.end / l[i] - k[i].1) / h), db = ((v.bend / l[i] - k[i].0) / h, (v.end / l[i] - k[i].1) / h)
                if isClosed || i > 0 { b[i] -= da.0; c[i] += db.0 } else { b[i] = da.0 - curl * da.1; c[i] = curl * db.1 - db.0 }
                if isClosed || j < n - 1 { a[j] += da.1; b[j] -= db.1 } else { a[j] = da.1 - curl * da.0; b[j] = curl * db.0 - db.1 }
            }
            let step = isClosed ? Solver.ring(a, b, c, e) : Solver.threeRows(a, b, c, e)
            var share = min(1, 0.6 / max(step.reduce(0) { max($0, $1.x.magnitude) }, 1e-9)), isBetter = false
            for _ in 0..<8 {
                let y = x.indices.map { x[$0] - step[$0].x * share }, k2 = bends(y), e2 = error(y, k2), size2 = e2.reduce(0) { max($0, $1.x.magnitude) }
                if size2 < size { (x, k, e, size, isBetter) = (y, k2, e2, size2, true); break }
                share /= 2
            }
            if !isBetter { break }
        }
        var s: Spans?
        for i in 0..<m {
            let q = ends(x, i), f = Spiral.between(q.0, q.1), length = f.length * l[i]
            let way = Spiral(at: p[i], heading: angles[i] - q.0, bend: f.bend / l[i], more: (f.end - f.bend) / l[i] / length, length: length)
            var one = fitted(0...1, tolerance) { let r = way($0 * length); return (r.0, r.1 * length, r.2 * length * length) }
            // Rounding is taken out at the end, where the next one begins.
            one.points[one.points.count - 1] = Place(lowHalf: p[(i + 1) % n].lowHalf, highHalf: SIMD2(0, 1))
            if s == nil { s = one } else { s?.points += one.points; s?.breaks += one.breaks.dropFirst().map { $0 + Double(i) } }
        }
        s?.isClosed = isClosed
        return s!
    }

    private static func kappa(_ p: [Place], _ isClosed: Bool) -> Spans {
        let all = p.count, n = isClosed ? all : all - 2, o = isClosed ? 0 : 1
        /// The points that are gone through, the middle points of the parabolas, and where one goes over into the next.
        let through = (0..<n).map { p[$0 + o] }
        var c = through, joint = (0..<n).map { (p[($0 + o) % all] + p[($0 + o + 1) % all]) / 2 }
        if !isClosed { joint[n - 1] = p[all - 1] }
        func before(_ i: Int) -> Place { i > 0 ? joint[i - 1] : isClosed ? joint[n - 1] : p[0] }
        /// Where a parabola bends most, if it goes through a point there.
        func tip(_ a: Place, _ m: Place, _ b: Place) -> Double {
            let d = b - a, e = a - m, k3 = d.dot(d), k2 = 3 * d.dot(e), k1 = (a * 3 - m * 2 - b).dot(e), k0 = -e.dot(e)
            // There is exactly one place from 0 to 1. Newton's method, kept between what is known.
            var low = 0.0, high = 1.0, t = 0.5
            for _ in 0..<60 {
                let f = ((k3 * t + k2) * t + k1) * t + k0, s = (3 * k3 * t + 2 * k2) * t + k1
                if f > 0 { high = t } else { low = t }
                var next = s != 0 ? t - f / s : -1
                if !(next > low && next < high) { next = (low + high) / 2 }
                if (next - t).magnitude < 1e-15 { return next }
                t = next
            }
            return t
        }
        func area(_ a: Place, _ b: Place, _ c: Place) -> Double { (b - a).cross(c - a).length.squareRoot() }
        var share = [Double](repeating: 0.5, count: n), t = share
        for _ in 0..<200 {
            for i in 0..<n {
                t[i] = tip(before(i), through[i], joint[i])
                let j = (i + 1) % n
                if isClosed || i < n - 1 { let x = area(before(i), c[i], c[j]), y = area(c[i], c[j], joint[j]); share[i] = x + y > 0 ? min(max(x / (x + y), 1e-6), 1 - 1e-6) : 0.5 }
            }
            var low = [Double](repeating: 0, count: n), mid = low, high = low, r = through
            for i in 0..<n {
                let u = t[i], v = 1 - u, h = (i + n - 1) % n
                mid[i] = 2 * u * v
                if isClosed || i > 0 { low[i] = (1 - share[h]) * v * v; mid[i] += share[h] * v * v } else { r[i] -= p[0] * (v * v) }
                if isClosed || i < n - 1 { high[i] = share[i] * u * u; mid[i] += (1 - share[i]) * u * u } else { r[i] -= p[all - 1] * (u * u) }
            }
            c = n == 1 ? [r[0] / mid[0]] : isClosed ? Solver.ring(low, mid, high, r) : Solver.threeRows(low, mid, high, r)
            var moved = 0.0
            for i in 0..<(isClosed ? n : n - 1) { let q = c[i].mixed(c[(i + 1) % n], share[i]); moved = max(moved, (q - joint[i]).squared); joint[i] = q }
            if moved < 1e-24 * max(1, joint[0].squared) { break }
        }
        var b: [Place] = []
        for i in 0..<n { b += [before(i), c[i], joint[i]] }
        for i in b.indices { b[i].w = 1 }
        return Spans(order: 3, points: b, breaks: (0...n).map(Double.init), isClosed: isClosed)
    }
}
